/* Louvain community detection (Blondel et al., 2008)

   {EGAnet}'s own implementation of Louvain, used in place of
   `igraph::cluster_louvain()` by `community.detection()` (through
   `louvain()` in R/helpers.R) and `community.consensus()` (through
   src/consensus.c). Its randomness depends only on an explicit `seed`
   (xoshiro256++, see src/xoshiro.c), not R's global RNG state, so results
   are reproducible regardless of call order or parallelization.

   Unsigned (standard) modularity Louvain

   Rather than splitting modularity into separate positive/negative
   components (Gomez et al., 2009; see src/modularity.c), this operates on
   a single non-negative weight matrix and optimizes standard Newman
   modularity. Callers are expected to pass in non-negative weights
   (e.g., `abs()`'d correlations), matching how {EGAnet}'s
   `community.detection()` already treats every other "louvain"-style
   algorithm.

   Uses the standard incremental Louvain bookkeeping (Blondel et al.,
   2008) rather than a naive dense reference: a sparse adjacency list
   is built once per aggregation level, and each candidate move's
   modularity gain is evaluated in O(1) from three things -- a node's
   own weighted degree, its edge weight into each candidate community
   (found via a single O(degree) neighbor scan), and each community's
   running total degree (updated in O(1) as nodes move). This keeps
   per-pass cost at roughly O(cols + edges) instead of O(cols^2). Two
   smaller, unconditionally value-preserving choices ride along:

     - No hypothetical-membership copy: since a candidate move only
       ever differs from the current membership at the one node being
       moved, there's no need for an O(cols) copy per candidate --
       that one index is just treated specially in O(1).
     - No per-node `calloc`/`free` of a size-`cols` scratch vector: an
       "epoch stamp" (`touched_epoch`) marks which communities have
       been seen for the *current* node in O(1), avoiding an O(cols)
       reset (or allocation) on every node visited.

   Move acceptance requires the incremental gain to exceed
   `GAIN_EPSILON`, not just be positive. Structurally symmetric
   networks (e.g., two nodes with identical connectivity to every
   other node) produce *exact* modularity ties between candidate
   moves; the dense pairwise computation happens to round these to
   precisely 0 (the same precomputed terms are summed for both
   directions), but the incremental formula reaches the same value via
   different floating-point operations and can round to a tiny
   nonzero epsilon (observed: ~5e-19) instead of exact 0. A strict
   `> 0` check then accepts that "gain" every time it's evaluated --
   including the reverse move on the next pass, which rounds the same
   way -- so a node can swap back and forth between two communities
   forever without a full pass ever reporting zero moves.

   Contexts (`louvain_ctx`)

   Consensus clustering applies Louvain many times (e.g., 1000) to the
   same network with different seeds. Everything that depends only on the
   network is therefore computed once per network and shared by every
   run: column sums, total weight, the pairwise modularity table, the
   diagonal, the modularity of the all-singletons membership, and the
   original network's adjacency list. Every run also reuses one workspace
   allocated with the context, rather than allocating its own memory.

   Exactness

   Decisions depend on exact floating-point comparisons (each move's gain
   against `GAIN_EPSILON`, `<=` between level modularities, and `==`
   between modularities inside aggregated levels), so every quantity that
   feeds a decision is computed with the same operations in the same
   order however the work is organized:

     - Modularity of a membership on the original network only visits
       pairs in the same community, in the same row-major order as a
       dense scan; pairs in different communities add nothing, so
       skipping them is exact.
     - The modularity of the all-singletons membership (the start of
       every level) only involves the diagonal: O(cols).
     - Aggregating a network (the original or a higher-order one) into
       a higher-order network uses its adjacency list (diagonal first,
       then neighbors j > i in ascending order, as a dense upper-triangle
       scan); skipped entries are exact zeros, and x + 0.0 == x. Since the
       adjacency list and a copy of the diagonal hold everything it reads,
       a higher-order network is aggregated in place (no second n x n
       buffer).

   Updated 18.12.2026 */

#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <R.h>
#include <Rinternals.h>
#include "xoshiro.h"
#include "nanotime.h"
#include "louvain.h"

// Minimum modularity gain for a candidate move to be accepted -- filters
// out floating-point noise around exact ties (see above) while being far
// below any gain that would matter for realistically-scaled networks
#define GAIN_EPSILON 1e-10

/* Functions for the Adjacency List */

// Sparse adjacency list (CSR), built once per aggregation level and reused
// across every local-moving pass at that level -- replaces a repeated
// O(cols) dense-row neighbor scan
struct adjacency_list {
    int* neighbors;    // flattened neighbor indices, size = nnz
    double* weights;   // corresponding edge weights, size = nnz
    int* row_start;    // size cols + 1; node i's neighbors are
                       // neighbors[row_start[i] .. row_start[i+1])
    double* degree;    // size cols; k_i (row sum)
    int capacity_nnz;  // allocated size of `neighbors` and `weights`
    int capacity_cols; // allocated size of `row_start` (- 1) and `degree`
};

// Ensure the adjacency list can hold `cols` nodes and `nnz` edges
static void adjacency_reserve(struct adjacency_list* adj, int cols, int nnz) {

    // Grow node arrays
    if(cols > adj->capacity_cols) {
        adj->row_start = (int*)realloc(adj->row_start, (cols + 1) * sizeof(int));
        adj->degree = (double*)realloc(adj->degree, cols * sizeof(double));
        adj->capacity_cols = cols;
    }

    // Always allocate at least one edge
    if(nnz < 1) {
        nnz = 1;
    }

    // Grow edge arrays
    if(nnz > adj->capacity_nnz) {
        adj->neighbors = (int*)realloc(adj->neighbors, nnz * sizeof(int));
        adj->weights = (double*)realloc(adj->weights, nnz * sizeof(double));
        adj->capacity_nnz = nnz;
    }

}

// Free the adjacency list
static void adjacency_free(struct adjacency_list* adj) {

    // Free memory
    free(adj->neighbors);
    free(adj->weights);
    free(adj->row_start);
    free(adj->degree);

    // Reset pointers and capacities
    memset(adj, 0, sizeof(*adj));

}

// Build the adjacency list of a `cols x cols` network (`counts` is scratch
// of size `cols`). `degree[i]` includes the diagonal (self-loop) term,
// matching the column sums -- but self-loops are deliberately *excluded*
// from the neighbor list: a node's own self-loop contributes identically
// to Q regardless of which community that node is in, so it cancels out of
// every move's gain exactly. Treating it as a normal neighbor edge here
// would double-count it as "evidence" for the node's *current* community --
// this matters because aggregated (level 2+) networks carry self-loops
// representing internal community weight, even when the original input
// network has none
static void build_adjacency_list(
    struct adjacency_list* adj, const double* network, int cols, int* counts
) {

    // Initialize iterators
    int i, j, nnz = 0;

    // Ensure space for the nodes
    adjacency_reserve(adj, cols, 0);

    // First pass: node degrees and neighbor counts (for CSR offsets)
    for(i = 0; i < cols; i++) {

        // Obtain row
        const double* row = network + (size_t) i * cols;

        // Initialize degree and count
        double degree = 0.0;
        int count = 0;

        // Loop over columns
        for(j = 0; j < cols; j++) {

            // Obtain edge
            double edge = row[j];

            // Add to degree (including the diagonal)
            degree += edge;

            // Count off-diagonal neighbors
            if(edge != 0 && j != i) {
                count++;
            }

        }

        // Store degree and count
        adj->degree[i] = degree;
        counts[i] = count;
        nnz += count;

    }

    // Ensure space for the edges
    adjacency_reserve(adj, cols, nnz);

    // Compute row offsets
    adj->row_start[0] = 0;
    for(i = 0; i < cols; i++) {
        adj->row_start[i + 1] = adj->row_start[i] + counts[i];
    }

    // Second pass: fill neighbor/weight arrays in ascending-index order,
    // excluding the diagonal (see above)
    for(i = 0; i < cols; i++) {

        // Obtain row and its starting position
        const double* row = network + (size_t) i * cols;
        int position = adj->row_start[i];

        // Loop over columns
        for(j = 0; j < cols; j++) {

            // Obtain edge
            double edge = row[j];

            // Add off-diagonal neighbor
            if(edge != 0 && j != i) {
                adj->neighbors[position] = j;
                adj->weights[position] = edge;
                position++;
            }

        }

    }

}

/* Functions for Modularity */

// Compute column sums and return the total weight -- an upper-triangle
// scan whose summation order determines the exact floating-point values
static double column_sums(const double* network, int cols, double* sums) {

    // Initialize iterators
    int i, j;

    // Initialize sums
    memset(sums, 0, cols * sizeof(double));

    // Loop over to get sums
    for(i = 0; i < cols; i++) {

        // Obtain row
        const double* row = network + (size_t) i * cols;

        for(j = i; j < cols; j++) {

            // Get edge
            double edge = row[j];

            if(edge != 0) {

                // Add to sums
                sums[i] += edge;

                // Check for off-diagonal edge
                if(i != j) {
                    sums[j] += edge;
                }

            }

        }

    }

    // Compute total sum
    double total = 0.0;
    for(i = 0; i < cols; i++) {
        total += sums[i];
    }

    // Return total sum
    return total;

}

// Modularity of the identity membership (every node in its own community):
// only (i, i) pairs share a community, so only the diagonal contributes
static double identity_modularity(
    const double* network, int cols, const double* sums, double total,
    double resolution
) {

    // Check if total is not zero (guards against divide-by-zero for
    // empty/disconnected networks)
    int nonzero_flag = total != 0;

    // Initialize modularity
    double Q = 0.0;

    // Loop over diagonal
    for(int i = 0; i < cols; i++) {

        // Compute modularity value of (i, i)
        double value = 0;
        if(nonzero_flag) {
            double edge = network[(size_t) i * cols + i];
            value = (edge - (resolution * sums[i] * sums[i] / total)) / total;
        }

        // Update modularity (as a diagonal pair)
        Q += value * 2;
        Q -= value;

    }

    // Return modularity
    return Q;

}

/* Functions for the Louvain Context */

// Structure for `louvain_ctx` (see `louvain.h`)
struct louvain_ctx {

    // Network dimension and resolution
    int n;
    double resolution;

    // Network-only quantities (computed once per context)
    double total0;               // total weight
    int nonzero0;                // `total0 != 0`
    double* values0;             // upper-triangle pairwise modularity values
    double* diag0;               // diagonal (self-loops)
    double start_modularity0;    // modularity of the identity membership
    struct adjacency_list adj0;  // adjacency list

    // Workspace (reused by every run)
    int* membership_copy;        // membership of the original nodes
    int* best_membership;        // last valid level's membership
    int* membership;             // membership within a level
    int* index;                  // node visiting order
    int* scratch;                // reindexing map, counts, cursors
    int* community_start;        // counting sort by community
    int* community_members;      // counting sort by community
    double* sigma_tot;           // running total degree of each community
    double* k_in;                // edge weight into each community
    int* touched_epoch;          // epoch stamp of each community
    int* touched;                // communities seen for the current node
    double* sums;                // column sums of a higher-order network
    double* diag_level;          // diagonal of a higher-order network
    double* higher_order;        // higher-order network (level 2+), grown
                                 // on demand to (communities)^2
    size_t higher_order_size;    // allocated doubles of `higher_order`
    struct adjacency_list adj_level; // adjacency list of a higher-order network

    // Valid levels of the last run (row-major) and their modularity --
    // `levels` is only allocated once a run asks for `keep_levels`
    int* levels;
    double* level_modularity;

};

// Re-index membership by first appearance (0-based labels less than `bound`)
static void reindex_membership(int* membership, int cols, int bound, int* map) {

    // Initialize count
    int count = 0;

    // Initialize index map
    memset(map, 0, bound * sizeof(int));

    // Loop over to determine index correspondence
    for(int i = 0; i < cols; i++) {
        if(map[membership[i]] == 0) {
            map[membership[i]] = ++count;
        }
    }

    // Update membership
    for(int i = 0; i < cols; i++) {
        membership[i] = map[membership[i]] - 1;
    }

}

// Get maximum membership
static int maximum_membership(const int* membership, int cols) {

    // Initialize max membership
    int max_membership = 0;

    // Loop over to get maximum membership
    for(int i = 0; i < cols; i++) {
        if(membership[i] > max_membership) {
            max_membership = membership[i];
        }
    }

    // Return maximum membership
    return max_membership;

}

// Modularity of a membership on the original network: visits only pairs
// (i, j >= i) in the same community, in row-major order
static double original_modularity(struct louvain_ctx* ctx, const int* membership) {

    // Obtain context values
    int n = ctx->n;
    int communities = maximum_membership(membership, n) + 1;
    int* start = ctx->community_start;
    int* members = ctx->community_members;
    int* cursor = ctx->scratch;

    // Counting sort: members of each community in ascending order
    memset(start, 0, (communities + 1) * sizeof(int));
    for(int i = 0; i < n; i++) {
        start[membership[i] + 1]++;
    }
    for(int c = 0; c < communities; c++) {
        start[c + 1] += start[c];
    }
    memcpy(cursor, start, communities * sizeof(int));
    for(int i = 0; i < n; i++) {
        members[cursor[membership[i]]++] = i;
    }

    // Reset cursors to the start of each community
    memcpy(cursor, start, communities * sizeof(int));

    // Initialize modularity
    double Q = 0.0;

    // Loop over nodes
    for(int i = 0; i < n; i++) {

        // Members of node i's community from node i onward
        int community = membership[i];
        int first = cursor[community]++; // `members[first] == i`
        int end = start[community + 1];

        // Index of (i, 0) in the upper-triangle values
        size_t row_offset = (size_t) i * n - ((size_t) i * (i - 1)) / 2 - i;

        // Loop over pairs in the same community
        for(int position = first; position < end; position++) {

            // Obtain pair
            int j = members[position];

            // Obtain value
            double value = ctx->nonzero0 ? ctx->values0[row_offset + j] : 0;

            // Update modularity
            Q += value * 2;

            // Check for diagonal edge
            if(i == j) {
                Q -= value;
            }

        }

    }

    // Return modularity
    return Q;

}

// Higher-order network from an adjacency list and its diagonal: the same
// additions, in the same order, as a dense upper-triangle scan (diagonal
// first, then neighbors j > i in ascending order); the entries it skips are
// exact zeros, and x + 0.0 == x. `adj` and `diag` must not share memory with
// `higher_order`, which may be the (no longer needed) network they came from
static int aggregate_from_adjacency(
    const struct adjacency_list* adj, const double* diag,
    const int* membership, int cols, double* higher_order
) {

    // Get number of communities
    int number = maximum_membership(membership, cols) + 1;

    // Initialize higher-order network
    memset(higher_order, 0, (size_t) number * number * sizeof(double));

    // Populate network
    for(int i = 0; i < cols; i++) {

        // Obtain membership
        int membership_i = membership[i];

        // Diagonal edge first (j == i): a self-loop appears once in the full
        // matrix, whereas an off-diagonal entry stands for both directions
        higher_order[(size_t) membership_i * number + membership_i] += diag[i];

        // Then neighbors j > i in ascending order
        for(int e = adj->row_start[i]; e < adj->row_start[i + 1]; e++) {

            // Obtain neighbor
            int j = adj->neighbors[e];

            // Skip lower triangle
            if(j < i) {
                continue;
            }

            // Add edge to both positions of the memberships
            int membership_j = membership[j];
            double edge = adj->weights[e];
            higher_order[(size_t) membership_i * number + membership_j] += edge;
            higher_order[(size_t) membership_j * number + membership_i] += edge;

        }

    }

    // Return number of communities
    return number;

}

/* Functions for Main Louvain */

// Main Louvain function: local moving on one level (the original network
// when `is_first_level`, otherwise a higher-order network, which is
// aggregated again whenever moves change its modularity). `first_adj` is
// the original network's adjacency list (first level) or NULL
static void main_louvain(
    struct louvain_ctx* ctx,
    double* network, const struct adjacency_list* first_adj,
    double total_sum, double update_modularity,
    int* membership_copy, double previous_modularity,
    int cols, int original_cols,
    double resolution, xoshiro256_state* rng_state,
    int is_first_level
) {

    // Initialize iterator
    int i;

    // Obtain workspace
    int* membership = ctx->membership;
    int* index = ctx->index;
    double* sigma_tot = ctx->sigma_tot;
    double* k_in = ctx->k_in;
    int* touched_epoch = ctx->touched_epoch;
    int* touched = ctx->touched;

    // Populate membership and index
    for(i = 0; i < cols; i++) {
        membership[i] = i;
        index[i] = i;
    }

    // Adjacency list for this level: the original network's (first level)
    // or built for this network
    const struct adjacency_list* adj = first_adj;
    if(adj == NULL) {
        build_adjacency_list(&ctx->adj_level, network, cols, ctx->scratch);
        adj = &ctx->adj_level;
    }

    // Running community-degree totals -- `sigma_tot[c]` is Sigma_tot(c), the
    // running total weighted degree of every node currently assigned to
    // community `c` -- and epoch-cached per-node scratch: `k_in[c]`
    // accumulates the edge weight from the node currently being visited into
    // community `c`; `touched_epoch[c] == epoch` marks `c` as already seen
    // for *this* node, standing in for an O(cols) reset every node visit
    for(i = 0; i < cols; i++) {
        sigma_tot[i] = adj->degree[i];
        touched_epoch[i] = -1;
    }
    int epoch = 0;

    // `while` until there is no gain
    while(1) {

        // Allow user to interrupt long-running optimization
        R_CheckUserInterrupt();

        // Permutate index (Fisher-Yates or Knuth shuffle)
        for(i = cols - 1; i > 0; i--) {

            // Generate a random index between 0 and i (inclusive)
            int j = next(rng_state) % (i + 1);

            // Swap the current element with the randomly selected element
            int temp = index[i];
            index[i] = index[j];
            index[j] = temp;

        }

        // Set gain to zero
        int gain = 0;

        // Loop over nodes
        for(i = 0; i < cols; i++) {

            // Reset best increase
            double best_increase = 0.0;

            // Get index order
            int order = index[i];

            // Obtain membership of target node
            int target_membership = membership[order];

            // Initialize new membership
            int new_membership = target_membership;

            // Obtain degree of target node
            double k_v = adj->degree[order];

            // Scan `order`'s neighbors once, accumulating the edge weight
            // into each distinct community encountered (`k_in`), and
            // recording the order communities are first seen (`touched`)
            int n_touched = 0;
            epoch++;

            for(int e = adj->row_start[order]; e < adj->row_start[order + 1]; e++) {

                // Obtain neighbor's community
                int neighbor_community = membership[adj->neighbors[e]];

                // First time this community is seen for this node
                if(touched_epoch[neighbor_community] != epoch) {
                    touched_epoch[neighbor_community] = epoch;
                    k_in[neighbor_community] = 0.0;
                    touched[n_touched++] = neighbor_community;
                }

                // Accumulate edge weight into the community
                k_in[neighbor_community] += adj->weights[e];

            }

            // `order`'s edge weight into its own (current) community --
            // 0 if none of its neighbors are currently co-members
            double k_in_target = (touched_epoch[target_membership] == epoch) ?
                k_in[target_membership] : 0.0;
            double sigma_target = sigma_tot[target_membership];

            // Evaluate each distinct candidate community exactly once, in
            // the order first encountered -- standard incremental
            // modularity-gain formula (Blondel et al., 2008)
            for(int t = 0; t < n_touched; t++) {

                // Obtain candidate community
                int neighbor_membership = touched[t];

                // Moving to the current community is a no-op
                if(neighbor_membership == target_membership) {
                    continue;
                }

                // Note the `+ k_v`: `sigma_target` (Sigma_tot(C)) still
                // includes `order` itself at this point (it's only
                // removed from the running total once a move is actually
                // accepted, below), so the null-model term needs Sigma_tot(C)
                // *after* removal, i.e. `sigma_target - k_v`; folded into
                // the difference this becomes `+ k_v` on the other side
                double gain_value = (
                    2.0 * (k_in[neighbor_membership] - k_in_target) -
                    (2.0 * resolution * k_v / total_sum) *
                        (sigma_tot[neighbor_membership] - sigma_target + k_v)
                ) / total_sum;

                // Check for best increase
                if(gain_value > best_increase) {
                    best_increase = gain_value;
                    new_membership = neighbor_membership;
                }

            }

            // Check if there was an increase (see `GAIN_EPSILON` above --
            // guards against floating-point noise around exact ties)
            if(best_increase > GAIN_EPSILON) {

                // Update running community degree totals
                sigma_tot[target_membership] -= k_v;
                sigma_tot[new_membership] += k_v;

                // Update membership
                membership[order] = new_membership;

                // Update modularity
                update_modularity += best_increase;

                // Reset gain
                gain = 1;

            }

        }

        // Check for higher-order network
        if(!is_first_level) {

            // Check if modularity has changed
            if(previous_modularity == update_modularity) {

                // Set gain to zero (break)
                gain = 0;

            } else {

                // Reset previous modularity
                previous_modularity = update_modularity;

                // Re-index membership
                reindex_membership(membership, cols, cols, ctx->scratch);

                // Update original nodes' memberships (first-appearance
                // re-indexing guarantees `membership[i] <= i`, so each
                // original node is mapped exactly once)
                for(int j = 0; j < original_cols; j++) {
                    membership_copy[j] = membership[membership_copy[j]];
                }

                // Obtain new higher-order network, in place: the adjacency
                // list (built from `network`) and a copy of the diagonal
                // hold everything the aggregation reads
                for(i = 0; i < cols; i++) {
                    ctx->diag_level[i] = network[(size_t) i * cols + i];
                }
                int number = aggregate_from_adjacency(
                    adj, ctx->diag_level, membership, cols, network
                );

                // Update number of nodes
                cols = number;

                // Populate membership and index
                for(i = 0; i < cols; i++) {
                    membership[i] = i;
                    index[i] = i;
                }

                // Update total weight and modularity
                total_sum = column_sums(network, cols, ctx->sums);
                update_modularity = identity_modularity(
                    network, cols, ctx->sums, total_sum, resolution
                );

                // Rebuild adjacency list / community bookkeeping for the
                // new (aggregated) network
                build_adjacency_list(&ctx->adj_level, network, cols, ctx->scratch);
                adj = &ctx->adj_level;

                for(i = 0; i < cols; i++) {
                    sigma_tot[i] = adj->degree[i];
                    touched_epoch[i] = -1;
                }
                epoch = 0;

            }

        }

        // Check gain for break condition
        if(gain == 0) {
            break;
        }

    }

    // Check for level
    if(is_first_level) {

        // Check for unidimensionality
        if(cols == 1) {

            // Index membership
            for(i = 0; i < original_cols; i++) {
                membership_copy[i] = 0;
            }

        } else {

            // Re-index membership
            reindex_membership(membership, original_cols, original_cols, ctx->scratch);

            // Copy to membership copy
            memcpy(membership_copy, membership, original_cols * sizeof(int));

        }

    } else {

        // Check for unidimensionality
        if(cols == 1) {

            // Index membership
            for(i = 0; i < original_cols; i++) {
                membership_copy[i] = 0;
            }

        } else {

            // Re-index membership
            reindex_membership(membership_copy, original_cols, original_cols, ctx->scratch);

        }

    }

}

/* Functions for Louvain */

// Create a context: network-only quantities and the workspace
struct louvain_ctx* louvain_ctx_create(const double* network, int n, double resolution) {

    // Initialize context
    struct louvain_ctx* ctx = (struct louvain_ctx*)calloc(1, sizeof(struct louvain_ctx));
    ctx->n = n;
    ctx->resolution = resolution;

    // Sizes (at least one element)
    size_t n_size = n > 0 ? (size_t) n : 1;

    // Allocate workspace
    ctx->membership_copy = (int*)calloc(n_size, sizeof(int));
    ctx->best_membership = (int*)calloc(n_size, sizeof(int));
    ctx->membership = (int*)malloc(n_size * sizeof(int));
    ctx->index = (int*)malloc(n_size * sizeof(int));
    ctx->scratch = (int*)malloc((n_size + 1) * sizeof(int));
    ctx->community_start = (int*)malloc((n_size + 1) * sizeof(int));
    ctx->community_members = (int*)malloc(n_size * sizeof(int));
    ctx->sigma_tot = (double*)malloc(n_size * sizeof(double));
    ctx->k_in = (double*)malloc(n_size * sizeof(double));
    ctx->touched_epoch = (int*)malloc(n_size * sizeof(int));
    ctx->touched = (int*)malloc(n_size * sizeof(int));
    ctx->sums = (double*)malloc(n_size * sizeof(double));
    ctx->diag_level = (double*)malloc(n_size * sizeof(double));
    ctx->level_modularity = (double*)malloc(n_size * sizeof(double));

    // Compute column sums and total weight
    ctx->total0 = column_sums(network, n, ctx->sums);

    // Check if total is not zero (guards against divide-by-zero for
    // empty/disconnected networks)
    ctx->nonzero0 = ctx->total0 != 0;

    // Get indices for modularity values
    size_t value_indices = ((size_t) n * (n - 1)) / 2 + n;

    // Initialize modularity values
    ctx->values0 = (double*)calloc(value_indices > 0 ? value_indices : 1, sizeof(double));

    // Loop over to compute modularity values
    if(ctx->nonzero0) {

        // Initialize count
        size_t count = 0;

        for(int i = 0; i < n; i++) {

            // Obtain row
            const double* row = network + (size_t) i * n;

            for(int j = i; j < n; j++) {

                // Update modularity
                ctx->values0[count++] = (
                    row[j] - (resolution * ctx->sums[i] * ctx->sums[j] / ctx->total0)
                ) / ctx->total0;

            }

        }

    }

    // Obtain diagonal
    ctx->diag0 = (double*)malloc(n_size * sizeof(double));
    for(int i = 0; i < n; i++) {
        ctx->diag0[i] = network[(size_t) i * n + i];
    }

    // Compute modularity of the identity membership
    ctx->start_modularity0 = identity_modularity(
        network, n, ctx->sums, ctx->total0, resolution
    );

    // Build adjacency list of the original network
    build_adjacency_list(&ctx->adj0, network, n, ctx->scratch);

    // Return context
    return ctx;

}

// Free a context
void louvain_ctx_free(struct louvain_ctx* ctx) {

    // Check for context
    if(ctx == NULL) {
        return;
    }

    // Free workspace
    free(ctx->membership_copy);
    free(ctx->best_membership);
    free(ctx->membership);
    free(ctx->index);
    free(ctx->scratch);
    free(ctx->community_start);
    free(ctx->community_members);
    free(ctx->sigma_tot);
    free(ctx->k_in);
    free(ctx->touched_epoch);
    free(ctx->touched);
    free(ctx->sums);
    free(ctx->diag_level);
    free(ctx->higher_order);
    free(ctx->levels);
    free(ctx->level_modularity);

    // Free network-only quantities
    free(ctx->values0);
    free(ctx->diag0);
    adjacency_free(&ctx->adj0);
    adjacency_free(&ctx->adj_level);

    // Free context
    free(ctx);

}

// Louvain function: one run on the context's network
int louvain_ctx_run(
    struct louvain_ctx* ctx, double seed, int lower_order, int keep_levels,
    int* out_membership, double* out_modularity
) {

    // Obtain context values
    int n = ctx->n;
    double resolution = ctx->resolution;

    // Seed the random number generator (xoshiro256++, consistent with the
    // rest of {EGAnet}) -- a `seed` of 0 falls back to clock time
    uint64_t seed_value = (uint64_t) seed;
    if(seed_value == 0) {
        seed_value = get_time_ns();
    }
    xoshiro256_state rng_state;
    seed_xoshiro256(&rng_state, seed_value);

    // Allocate level storage on first request (only `r_louvain` keeps levels)
    if(keep_levels && ctx->levels == NULL) {
        ctx->levels = (int*)malloc(((size_t) n * n > 0 ? (size_t) n * n : 1) * sizeof(int));
    }

    // Initialize membership
    int* membership_copy = ctx->membership_copy;
    memset(membership_copy, 0, n * sizeof(int));

    // Compute first level
    main_louvain(
        ctx, NULL, &ctx->adj0, ctx->total0, ctx->start_modularity0,
        membership_copy, 0.0, n, n, resolution, &rng_state, 1 /* is_first_level */
    );

    // Compute modularity
    double modularity = original_modularity(ctx, membership_copy);

    // Level 0 (the finest partition) is always valid to return --
    // `valid_levels` only grows further when a coarser level both
    // improves modularity and isn't a full collapse to one community
    int valid_levels = 1;

    // Store level
    memcpy(ctx->best_membership, membership_copy, n * sizeof(int));
    double best_modularity = modularity;
    if(keep_levels) {
        memcpy(ctx->levels, membership_copy, n * sizeof(int));
        ctx->level_modularity[0] = modularity;
    }

    // Get maximum membership
    int max_communities = maximum_membership(membership_copy, n);

    // `order = "lower"` stops here: level 0 (the first, un-aggregated
    // local-moving pass over the original network) is the entire result,
    // with no coarsening/merging of communities into higher-order nodes.
    // `order = "higher"` (default) continues to repeatedly aggregate and
    // re-optimize until modularity stops improving
    while(!lower_order && max_communities != (n - 1)) {

        // Allow user to interrupt long-running optimization
        R_CheckUserInterrupt();

        // Ensure space for the higher-order network (communities^2; later
        // levels only shrink, so they aggregate in place)
        size_t needed = (size_t) (max_communities + 1) * (max_communities + 1);
        if(needed > ctx->higher_order_size) {
            free(ctx->higher_order);
            ctx->higher_order = (double*)malloc(needed * sizeof(double));
            ctx->higher_order_size = needed;
        }

        // Obtain higher-order network
        int number = aggregate_from_adjacency(
            &ctx->adj0, ctx->diag0, membership_copy, n, ctx->higher_order
        );

        // Compute total weight and modularity of the identity membership
        double total = column_sums(ctx->higher_order, number, ctx->sums);
        double start = identity_modularity(
            ctx->higher_order, number, ctx->sums, total, resolution
        );

        // Compute next level
        main_louvain(
            ctx, ctx->higher_order, NULL, total, start,
            membership_copy, best_modularity, number, n,
            resolution, &rng_state, 0 /* is_first_level */
        );

        // Compute modularity
        modularity = original_modularity(ctx, membership_copy);

        // Check for any change
        if(modularity <= best_modularity) {
            break;
        }

        // Count number of zeros (unidimensionality)
        int all_zero = 0;
        for(int i = 0; i < n; i++) {
            all_zero += membership_copy[i] == 0;
        }

        // If number of zeros is the same as length of memberships, then break
        if(all_zero == n) {
            break;
        }

        // This level improved modularity and isn't a full collapse -- safe
        // to return it (and any level up to it) to the caller
        memcpy(ctx->best_membership, membership_copy, n * sizeof(int));
        best_modularity = modularity;
        if(keep_levels) {
            memcpy(ctx->levels + (size_t) valid_levels * n, membership_copy, n * sizeof(int));
            ctx->level_modularity[valid_levels] = modularity;
        }
        valid_levels++;

        // Update communities
        max_communities = maximum_membership(membership_copy, n);

    }

    // Return the last valid level
    if(out_membership != NULL) {
        memcpy(out_membership, ctx->best_membership, n * sizeof(int));
    }
    if(out_modularity != NULL) {
        *out_modularity = best_modularity;
    }

    // Return number of valid levels
    return valid_levels;

}

// `r_lower_order`: 0 = order = "higher" (default; full multilevel
// aggregation), 1 = order = "lower" (first local-moving pass only,
// no community merging)
SEXP r_louvain(SEXP r_input_network, SEXP r_resolution, SEXP r_seed, SEXP r_lower_order) {

    // Initialize iterators
    int i, j;

    // Obtain columns
    int cols = ncols(r_input_network);

    // Call the C functions
    struct louvain_ctx* ctx = louvain_ctx_create(
        REAL(r_input_network), cols, REAL(r_resolution)[0]
    );
    int valid_levels = louvain_ctx_run(
        ctx, REAL(r_seed)[0], INTEGER(r_lower_order)[0], 1 /* keep_levels */,
        NULL, NULL
    );

    // Create R output list
    SEXP r_output = PROTECT(allocVector(VECSXP, 2));

    // Convert the memberships result to an R matrix
    SEXP r_memberships = PROTECT(allocMatrix(INTSXP, valid_levels, cols));
    for(i = 0; i < cols; i++) {
        for(j = 0; j < valid_levels; j++) {
            INTEGER(r_memberships)[i * valid_levels + j] = ctx->levels[(size_t) j * cols + i] + 1;
        }
    }

    // Convert the modularities result to an R numeric vector
    SEXP r_modularities = PROTECT(allocVector(REALSXP, valid_levels));
    for(j = 0; j < valid_levels; j++) {
        REAL(r_modularities)[j] = ctx->level_modularity[j];
    }

    // Free memory
    louvain_ctx_free(ctx);

    // Set output list elements
    SET_VECTOR_ELT(r_output, 0, r_memberships);
    SET_VECTOR_ELT(r_output, 1, r_modularities);

    // Assign names to the output list
    SEXP names = PROTECT(allocVector(STRSXP, 2));
    SET_STRING_ELT(names, 0, mkChar("memberships"));
    SET_STRING_ELT(names, 1, mkChar("modularity"));
    setAttrib(r_output, R_NamesSymbol, names);

    // Release protected SEXP objects
    UNPROTECT(4);

    // Return the result
    return r_output;

}
