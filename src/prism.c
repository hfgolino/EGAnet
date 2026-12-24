/* Pairwise Resolution Iteration via Subgraph Modularity (`community.prism`)

   C version of the R code kept as `r_community.prism` (see R/R_versions.R)
   for `algorithm = "louvain"`, where every community detection is Louvain
   consensus clustering (`community.consensus`, see src/consensus.c). For
   the same network, arguments, and `seed`, the results are identical to
   the R version, which this code mirrors step by step:

     - every consensus (initial and per subgraph) uses the same `seed`
     - subgraph node order: cluster i's nodes, then cluster j's (ascending)
     - a single-node subgraph, an unconnected subgraph (`NA` memberships),
       or a gain below 1e-08 ends cluster i's comparisons
     - clusters whose comparisons all gained are expanded in ascending
       order: the most frequent stored split of cluster i (first appearance
       on ties), with ties in frequency broken by the highest modularity on
       cluster i's subgraph (first maximum)
     - iteration stops when no cluster expands or memberships are unchanged

   Updated 18.12.2026 */

#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <R.h>
#include <Rinternals.h>
#include "modularity.h"
#include "consensus.h"

// Minimum modularity gain for a pair of clusters
#define PRISM_GAIN_TOLERANCE 1e-08

/* Functions for Subgraphs */

// Copy the `m x m` subgraph of the `n x n` (column-major) network
static void extract_subgraph(
    const double* network, int n, const int* index, int m, double* subgraph
) {

    // Loop over columns
    for(int a = 0; a < m; a++) {

        // Obtain columns
        const double* column = network + (size_t) index[a] * n;
        double* subgraph_column = subgraph + (size_t) a * m;

        // Loop over rows
        for(int b = 0; b < m; b++) {
            subgraph_column[b] = column[index[b]];
        }

    }

}

// Subgraph memberships (as `community.consensus(network, allow.singleton =
// TRUE, seed = seed, ...)`): 1-based labels re-indexed by first appearance;
// returns 0 when every node is unconnected (R returns all `NA`)
static int prism_consensus(
    struct consensus_workspace* ws, const double* network, int m,
    double seed, double resolution, int lower_order, int consensus_method,
    int* memberships
) {

    // Initialize iterations
    int iterations;

    // Apply consensus clustering
    if(!consensus_louvain(
        ws, network, m, seed, resolution, lower_order, consensus_method,
        memberships, NULL /* every application is not needed */, &iterations
    )) {
        return 0;
    }

    // Re-index memberships
    reindex_first_appearance(memberships, m, max_int(memberships, m));

    // Return connected
    return 1;

}

/* Functions for PRISM */

// Memory of one PRISM call, kept together so that it can be freed however
// the call ends (see `r_prism`)
struct prism_memory {
    struct consensus_workspace* ws; // shared by every consensus
    double* subgraph;               // n x n
    int* wc;                        // n: memberships (output)
    int* index;
    int* subgraph_wc;
    int* current_wc;
    int* updated_wc;
    int* cluster_start;
    int* cluster_nodes;
    int* fill;
    int* expand;
    int* store_first;
    int* store_counts;
    int** store;                    // stored memberships of each cluster
    int n_store;                    // number of clusters in `store`
};

// Free the stored memberships
static void prism_store_free(struct prism_memory* memory) {

    // Check for stored memberships
    if(memory->store == NULL) {
        return;
    }

    // Free memory
    for(int i = 0; i < memory->n_store; i++) {
        free(memory->store[i]);
    }
    free(memory->store);

    // Reset
    memory->store = NULL;
    memory->n_store = 0;

}

// Free all memory
static void prism_memory_free(struct prism_memory* memory) {

    // Free memory
    prism_store_free(memory);
    consensus_workspace_free(memory->ws);
    free(memory->subgraph);
    free(memory->wc);
    free(memory->index);
    free(memory->subgraph_wc);
    free(memory->current_wc);
    free(memory->updated_wc);
    free(memory->cluster_start);
    free(memory->cluster_nodes);
    free(memory->fill);
    free(memory->expand);
    free(memory->store_first);
    free(memory->store_counts);

    // Reset pointers
    memset(memory, 0, sizeof(*memory));

}

// Pairwise Resolution Iteration via Subgraph Modularity
static void prism(
    struct prism_memory* memory, // `wc` allocated; the rest is set here
    const double* network, int n,
    double seed, double resolution, int lower_order, int consensus_iter,
    int consensus_method, int allow_singleton
) {

    // Obtain output: 1-based labels, 0 = NA
    int* wc = memory->wc;

    // Initialize workspace (shared by every consensus) and scratch
    struct consensus_workspace* ws = memory->ws = consensus_workspace_create(n, consensus_iter);
    double* subgraph = memory->subgraph = (double*)malloc((size_t) n * n * sizeof(double));
    int* index = memory->index = (int*)malloc(n * sizeof(int));
    int* subgraph_wc = memory->subgraph_wc = (int*)malloc(n * sizeof(int));
    int* current_wc = memory->current_wc = (int*)malloc(n * sizeof(int));
    int* updated_wc = memory->updated_wc = (int*)malloc(n * sizeof(int));
    int* cluster_start = memory->cluster_start = (int*)malloc((n + 1) * sizeof(int));
    int* cluster_nodes = memory->cluster_nodes = (int*)malloc(n * sizeof(int));
    int* fill = memory->fill = (int*)malloc(n * sizeof(int));
    int* expand = memory->expand = (int*)malloc(n * sizeof(int));
    int* store_first = memory->store_first = (int*)malloc(n * sizeof(int));
    int* store_counts = memory->store_counts = (int*)malloc(n * sizeof(int));

    // Estimate initial memberships
    prism_consensus(
        ws, network, n, seed, resolution, lower_order, consensus_method, wc
    );

    // Set while loop
    while(1) {

        // Allow user to interrupt long-running optimization
        R_CheckUserInterrupt();

        // Number of clusters (labels are 1..n_clusters after re-indexing)
        int n_clusters = max_int(wc, n);

        // Set indices: nodes of each cluster in ascending order -- cluster i
        // (0-based) occupies cluster_nodes[cluster_start[i] .. cluster_start[i + 1])
        memset(cluster_start, 0, (n_clusters + 1) * sizeof(int));
        for(int v = 0; v < n; v++) {
            cluster_start[wc[v]]++; // count of label c stored at [c]
        }
        for(int c = 1; c <= n_clusters; c++) {
            cluster_start[c] += cluster_start[c - 1];
        }
        memcpy(fill, cluster_start, n_clusters * sizeof(int));
        for(int v = 0; v < n; v++) {
            cluster_nodes[fill[wc[v] - 1]++] = v;
        }

        // Store results: one block of n_clusters x |C_i| memberships per
        // target cluster i
        int** store = memory->store = (int**)calloc((size_t) (n_clusters > 0 ? n_clusters : 1), sizeof(int*));
        memory->n_store = n_clusters;

        // Initialize clusters to expand
        int n_expand = 0;

        // Loop over target
        for(int i = 0; i < n_clusters; i++) {

            // Obtain target cluster
            int* nodes_i = cluster_nodes + cluster_start[i];
            int size_i = cluster_start[i + 1] - cluster_start[i];

            // Initialize consistent gain
            int complete = 1;

            // Allocate stored memberships
            store[i] = (int*)malloc((size_t) n_clusters * size_i * sizeof(int));

            // Loop over comparator
            for(int j = 0; j < n_clusters; j++) {

                // Allow user to interrupt long-running optimization
                R_CheckUserInterrupt();

                // Set index of pairwise clusters (or the target cluster alone)
                int m = size_i;
                memcpy(index, nodes_i, size_i * sizeof(int));
                if(i != j) {
                    int size_j = cluster_start[j + 1] - cluster_start[j];
                    memcpy(index + size_i, cluster_nodes + cluster_start[j], size_j * sizeof(int));
                    m += size_j;
                }

                // Check for a single node (not a network)
                if(m == 1) {
                    complete = 0;
                    break;
                }

                // Set subgraph
                extract_subgraph(network, n, index, m, subgraph);

                // Estimate subgraph membership (all `NA` = missing gain)
                if(!prism_consensus(
                    ws, subgraph, m, seed, resolution, lower_order,
                    consensus_method, subgraph_wc
                )) {
                    complete = 0;
                    break;
                }

                // Set current memberships of the subgraph
                for(int a = 0; a < m; a++) {
                    current_wc[a] = wc[index[a]];
                }

                // Compute modularity gain (resolution = 1, as `modularity`)
                struct modularity_result Q_values = modularity_values(subgraph, m, 1.0);
                double gain = signed_modularity(Q_values, subgraph_wc, m) -
                    signed_modularity(Q_values, current_wc, m);
                free(Q_values.positive_modularity_values);
                free(Q_values.negative_modularity_values);

                // Check for any gain
                if(ISNAN(gain) || gain < PRISM_GAIN_TOLERANCE) {
                    complete = 0;
                    break;
                }

                // Store memberships of the target cluster's nodes
                int* stored = store[i] + (size_t) j * size_i;
                memcpy(stored, subgraph_wc, size_i * sizeof(int));
                reindex_first_appearance(stored, size_i, max_int(stored, size_i));

            }

            // Check for consistent gains
            if(complete) {
                expand[n_expand++] = i;
            }

        }

        // Check for no expansion
        if(n_expand == 0) {

            // Free memory
            prism_store_free(memory);

            break;

        }

        // Set updated memberships and number of clusters
        memcpy(updated_wc, wc, n * sizeof(int));
        int current_clusters = n_clusters;

        // Loop over to expand
        for(int e = 0; e < n_expand; e++) {

            // Obtain cluster
            int r = expand[e];
            int* nodes_r = cluster_nodes + cluster_start[r];
            int size_r = cluster_start[r + 1] - cluster_start[r];

            // Obtain distinct solutions (in order of first appearance)
            int n_unique = distinct_rows(
                store[r], n_clusters, size_r, store_first, store_counts
            );

            // Maximum counts
            int max_count = 0;
            for(int k = 0; k < n_unique; k++) {
                if(store_counts[k] > max_count) {
                    max_count = store_counts[k];
                }
            }

            // Most common solutions (in order of first appearance, as R's
            // stable ordering keeps them)
            int n_ties = 0, chosen = -1;
            for(int k = 0; k < n_unique; k++) {
                if(store_counts[k] == max_count) {
                    if(chosen < 0) {
                        chosen = k;
                    }
                    n_ties++;
                }
            }

            // Check for ties
            if(n_ties > 1) {

                // Obtain modularity values of the cluster's subgraph
                extract_subgraph(network, n, nodes_r, size_r, subgraph);
                struct modularity_result Q_values = modularity_values(subgraph, size_r, 1.0);

                // Use highest modularity (first maximum)
                double best_Q = R_NegInf;
                int best = -1;
                for(int k = 0; k < n_unique; k++) {

                    // Skip solutions that are not tied
                    if(store_counts[k] != max_count) {
                        continue;
                    }

                    // Compute modularity
                    double Q = signed_modularity(
                        Q_values, store[r] + (size_t) store_first[k] * size_r, size_r
                    );

                    // Check for highest modularity
                    if(!ISNAN(Q) && (best < 0 || Q > best_Q)) {
                        best_Q = Q;
                        best = k;
                    }

                }
                if(best >= 0) {
                    chosen = best;
                }

                // Free memory
                free(Q_values.positive_modularity_values);
                free(Q_values.negative_modularity_values);

            }

            // Update memberships (new clusters are labeled after the current ones)
            const int* new_wc = store[r] + (size_t) store_first[chosen] * size_r;
            for(int a = 0; a < size_r; a++) {
                updated_wc[nodes_r[a]] = current_clusters + new_wc[a];
            }

            // Re-index memberships and update number of clusters
            current_clusters = reindex_first_appearance(
                updated_wc, n, current_clusters + size_r
            );

        }

        // Free memory
        prism_store_free(memory);

        // Check that there was an update
        if(memcmp(updated_wc, wc, n * sizeof(int)) == 0) {
            break;
        }

        // Update memberships
        memcpy(wc, updated_wc, n * sizeof(int));

    }

    // Check singleton behavior
    if(!allow_singleton) {

        // Determine membership frequencies
        int n_clusters = max_int(wc, n);
        int* frequency = (int*)calloc(n_clusters + 1, sizeof(int));
        for(int v = 0; v < n; v++) {
            frequency[wc[v]]++;
        }

        // Set singletons to missing
        for(int v = 0; v < n; v++) {
            if(frequency[wc[v]] == 1) {
                wc[v] = 0;
            }
        }

        // Free memory
        free(frequency);

        // Re-index memberships
        reindex_first_appearance(wc, n, n_clusters);

    }

}

// `r_consensus_method`: 0 = "most_common", 1 = "highest_modularity",
// 2 = "iterative" (see src/consensus.h); `r_seed`: `NA` for `seed = NULL`
//
// `R_ExecWithCleanup()` frees the memory however the call ends: a normal
// return, a user interrupt, or an R error (e.g., a failed allocation)
struct prism_call {
    SEXP r_network, r_seed, r_resolution, r_lower_order; // arguments
    SEXP r_consensus_iter, r_consensus_method, r_allow_singleton;
    struct prism_memory memory; // memory to free
};

// Free the memory of a call
static void prism_call_free(void* data) {
    prism_memory_free(&((struct prism_call*) data)->memory);
}

// Body of `r_prism`
static SEXP prism_call_run(void* data) {

    // Obtain call
    struct prism_call* call = (struct prism_call*) data;

    // Obtain columns
    int n = ncols(call->r_network);

    // Initialize memberships
    int* wc = call->memory.wc = (int*)malloc((n > 0 ? n : 1) * sizeof(int));

    // Call the C function
    prism(
        &call->memory, REAL(call->r_network), n,
        asReal(call->r_seed), asReal(call->r_resolution),
        asInteger(call->r_lower_order), asInteger(call->r_consensus_iter),
        asInteger(call->r_consensus_method), asLogical(call->r_allow_singleton)
    );

    // Convert the memberships to an R numeric vector (0 = missing)
    SEXP r_output = PROTECT(allocVector(REALSXP, n));
    double* output = REAL(r_output);
    for(int v = 0; v < n; v++) {
        output[v] = (wc[v] > 0) ? (double) wc[v] : NA_REAL;
    }

    // Release protected SEXP objects
    UNPROTECT(1);

    // Return the result
    return r_output;

}

SEXP r_prism(
    SEXP r_network, SEXP r_seed, SEXP r_resolution, SEXP r_lower_order,
    SEXP r_consensus_iter, SEXP r_consensus_method, SEXP r_allow_singleton
) {

    // Check for square network (otherwise, reads out of bounds)
    if(nrows(r_network) != ncols(r_network)) {
        error("The network must be a square matrix");
    }

    // Set up call (memory starts as `NULL`)
    struct prism_call call = {
        r_network, r_seed, r_resolution, r_lower_order,
        r_consensus_iter, r_consensus_method, r_allow_singleton, {0}
    };

    // Return the result (always frees memory)
    return R_ExecWithCleanup(prism_call_run, &call, prism_call_free, &call);

}
