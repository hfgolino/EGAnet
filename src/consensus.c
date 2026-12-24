/* Louvain consensus clustering (`community.consensus`)

   C version of the R code kept as `r_community.consensus` and its helpers
   (see R/R_versions.R). For the same network, arguments, and `seed`, the
   results are identical to the R version:

     - sub-seeds: `reproducible_seeds()` -- xoshiro256++ seeded by
       `seed_from_double()`, each sub-seed `(double) next()`
     - each application: `louvain()` (see src/louvain.c); the network-only
       work is shared by every application through one `louvain_ctx`

   Memory: applications are not kept. Each one is written to a single row
   and folded into what the method needs -- the distinct applications
   ("most_common"), the best one ("highest_modularity"), or co-assignment
   counts ("iterative") -- and, only when R asks for them, straight into
   the R matrix of every application
     - "most_common": `count_table()` + `which.max()` -- the first of the
       most frequent distinct solutions, in order of first appearance
     - "highest_modularity": `which.max()` of each application's modularity
     - "iterative": consensus matrix of co-assignment proportions,
       thresholded at 0.30, re-clustered until it is binary (each pass
       seeded with `seed + iterations - 1`)

   Updated 18.12.2026 */

#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <R.h>
#include <Rinternals.h>
#include "xoshiro.h"
#include "louvain.h"
#include "consensus.h"

// Threshold for the "iterative" consensus matrix
#define ITERATIVE_THRESHOLD 0.30

/* Functions for Memberships */

// Get maximum value
int max_int(const int* x, int n) {

    // Initialize maximum
    int maximum = 0;

    // Loop over to get maximum
    for(int i = 0; i < n; i++) {
        if(x[i] > maximum) {
            maximum = x[i];
        }
    }

    // Return maximum
    return maximum;

}

// Re-index memberships by first appearance (as `reindex_memberships`)
int reindex_first_appearance(int* x, int n, int max_label) {

    // Initialize index map and count
    int* map = (int*)calloc(max_label + 1, sizeof(int));
    int count = 0;

    // Loop over memberships (skipping missing)
    for(int i = 0; i < n; i++) {

        if(x[i] > 0) {

            // Check if index already exists
            if(map[x[i]] == 0) {
                map[x[i]] = ++count;
            }

            // Update membership
            x[i] = map[x[i]];

        }

    }

    // Free memory
    free(map);

    // Return number of distinct memberships
    return count;

}

/* Functions for Distinct Rows */

// FNV-1a hash of one row
static uint64_t hash_row(const int* row, int ncol) {

    // Initialize hash
    uint64_t hash = 1469598103934665603ULL;

    // Loop over values
    for(int i = 0; i < ncol; i++) {
        hash ^= (uint64_t)(uint32_t) row[i];
        hash *= 1099511628211ULL;
    }

    // Return hash
    return hash;

}

// Empty a row set for rows of length `ncol`, with room for `max_rows`
// insertions (memory is kept, and only grows, across resets)
static void row_set_reset(struct row_set* set, int ncol, int max_rows) {

    // Grow the table and the per-row arrays
    if(max_rows > set->max_rows || set->table == NULL) {

        // Open-addressing hash table (power of two, load <= 0.5)
        int table_size = 2;
        while(table_size < 2 * max_rows) {
            table_size <<= 1;
        }

        // At least one row
        size_t row_size = max_rows > 0 ? (size_t) max_rows : 1;

        // Allocate memory
        free(set->table);
        free(set->hashes);
        free(set->first_row);
        free(set->counts);
        set->table = (int*)malloc(table_size * sizeof(int));
        set->hashes = (uint64_t*)malloc(row_size * sizeof(uint64_t));
        set->first_row = (int*)malloc(row_size * sizeof(int));
        set->counts = (int*)malloc(row_size * sizeof(int));
        set->mask = table_size - 1;
        set->max_rows = max_rows;

    }

    // Empty the table (-1 = empty)
    for(int i = 0; i <= set->mask; i++) {
        set->table[i] = -1;
    }

    // Set row length and number of distinct rows
    set->ncol = ncol;
    set->n_unique = 0;

}

// Free a row set
static void row_set_free(struct row_set* set) {

    // Free memory
    free(set->table);
    free(set->hashes);
    free(set->first_row);
    free(set->counts);
    free(set->rows);

    // Reset pointers and sizes
    memset(set, 0, sizeof(*set));

}

// Insert row `r` (copied when distinct); returns its distinct index
static int row_set_insert(struct row_set* set, const int* row, int r) {

    // Obtain row length, hash, and slot
    int ncol = set->ncol;
    uint64_t hash = hash_row(row, ncol);
    int slot = (int)(hash & set->mask);

    // Probe the table
    while(1) {

        // Obtain distinct row in slot
        int k = set->table[slot];

        // New distinct row
        if(k < 0) {

            // Register distinct row
            k = set->n_unique++;
            set->table[slot] = k;
            set->hashes[k] = hash;
            set->first_row[k] = r;
            set->counts[k] = 1;

            // Grow the store of distinct rows (doubling)
            size_t needed = (size_t) set->n_unique * ncol;
            if(needed > set->rows_size) {
                size_t size = set->rows_size > 0 ? 2 * set->rows_size : (size_t) ncol * 8;
                if(size < needed) {
                    size = needed;
                }
                set->rows = (int*)realloc(set->rows, (size > 0 ? size : 1) * sizeof(int));
                set->rows_size = size;
            }

            // Store distinct row
            memcpy(set->rows + (size_t) k * ncol, row, ncol * sizeof(int));

            return k;

        }

        // Existing distinct row
        if(
            set->hashes[k] == hash &&
            memcmp(set->rows + (size_t) k * ncol, row, ncol * sizeof(int)) == 0
        ) {
            set->counts[k]++;
            return k;
        }

        // Next slot
        slot = (slot + 1) & set->mask;

    }

}

// Distinct rows in order of first appearance (as `count_table`)
int distinct_rows(const int* rows, int nrow, int ncol, int* first_row, int* counts) {

    // Initialize row set
    struct row_set set;
    memset(&set, 0, sizeof(set));
    row_set_reset(&set, ncol, nrow);

    // Insert rows
    for(int r = 0; r < nrow; r++) {
        row_set_insert(&set, rows + (size_t) r * ncol, r);
    }

    // Copy first appearances and frequencies
    int n_unique = set.n_unique;
    memcpy(first_row, set.first_row, n_unique * sizeof(int));
    memcpy(counts, set.counts, n_unique * sizeof(int));

    // Free memory
    row_set_free(&set);

    // Return number of distinct rows
    return n_unique;

}

/* Functions for the Consensus Workspace */

// Create a workspace (memory that only one method needs is allocated on its
// first use, see `consensus_louvain`)
struct consensus_workspace* consensus_workspace_create(int max_n, int consensus_iter) {

    // Initialize workspace
    struct consensus_workspace* ws = (struct consensus_workspace*)calloc(1, sizeof(struct consensus_workspace));
    ws->max_n = max_n;
    ws->consensus_iter = consensus_iter;

    // Sizes (at least one element)
    size_t n_size = max_n > 0 ? (size_t) max_n : 1;
    size_t iter_size = consensus_iter > 0 ? (size_t) consensus_iter : 1;

    // Allocate memory
    ws->row = (int*)malloc(n_size * sizeof(int));
    ws->selected_row = (int*)malloc(n_size * sizeof(int));
    ws->modularities = (double*)malloc(iter_size * sizeof(double));

    // Return workspace
    return ws;

}

// Free a workspace
void consensus_workspace_free(struct consensus_workspace* ws) {

    // Check for workspace
    if(ws == NULL) {
        return;
    }

    // Free memory
    free(ws->row);
    free(ws->selected_row);
    free(ws->modularities);
    free(ws->community_start);
    free(ws->community_members);
    free(ws->community_cursor);
    free(ws->consensus_matrix);
    row_set_free(&ws->distinct);
    louvain_ctx_free(ws->ctx);
    free(ws);

}

// Allocate the "iterative" consensus matrix and counting-sort scratch
static void ensure_iterative(struct consensus_workspace* ws) {

    // Check for existing memory
    if(ws->consensus_matrix != NULL) {
        return;
    }

    // Sizes (at least one element)
    size_t n_size = ws->max_n > 0 ? (size_t) ws->max_n : 1;

    // Allocate memory
    ws->consensus_matrix = (double*)malloc(n_size * n_size * sizeof(double));
    ws->community_start = (int*)malloc((n_size + 1) * sizeof(int));
    ws->community_members = (int*)malloc(n_size * sizeof(int));
    ws->community_cursor = (int*)malloc(n_size * sizeof(int));

}

/* Functions for Consensus Clustering */

// Add one application's co-assignments to the upper triangle of the
// consensus matrix: every pair (i, j >= i) in the same community adds 1
// (integer counts are exact in a double)
static void accumulate_coassignment(struct consensus_workspace* ws, const int* row, int m) {

    // Obtain workspace
    double* counts = ws->consensus_matrix;
    int* start = ws->community_start;
    int* members = ws->community_members;
    int* cursor = ws->community_cursor;

    // Get number of communities (0-based labels)
    int communities = max_int(row, m) + 1;

    // Counting sort: members of each community in ascending order
    memset(start, 0, (communities + 1) * sizeof(int));
    for(int i = 0; i < m; i++) {
        start[row[i] + 1]++;
    }
    for(int c = 0; c < communities; c++) {
        start[c + 1] += start[c];
    }
    memcpy(cursor, start, communities * sizeof(int));
    for(int i = 0; i < m; i++) {
        members[cursor[row[i]]++] = i;
    }

    // Loop over communities
    for(int c = 0; c < communities; c++) {

        // Obtain end of community
        int end = start[c + 1];

        // Loop over pairs in the same community (i <= j)
        for(int a = start[c]; a < end; a++) {

            // Obtain row of the consensus matrix
            double* counts_row = counts + (size_t) members[a] * m;

            for(int b = a; b < end; b++) {
                counts_row[members[b]] += 1.0;
            }

        }

    }

}

// Standard application method (as `consensus_application`): apply Louvain
// once per sub-seed. Each application is written to `ws->row` and folded
// into what `method` needs (rather than keeping every application):
//
//   - "most_common": the distinct applications (`ws->distinct`)
//   - "highest_modularity": the first maximum (`ws->selected_row`)
//   - "iterative": co-assignment counts (`ws->consensus_matrix`) and the
//     first application (`ws->selected_row`)
//   - otherwise: the first application (`ws->selected_row`)
//
// `out_memberships` (may be NULL) receives every application
static void consensus_application(
    struct consensus_workspace* ws, const double* network, int m,
    double seed, double resolution, int lower_order, int method,
    double* out_memberships
) {

    // Obtain number of applications
    int iter = ws->consensus_iter;

    // Reproducible sub-seeds (as `reproducible_seeds()`): one draw of their
    // own generator per application
    xoshiro256_state seed_state;
    seed_xoshiro256(&seed_state, seed_from_double(seed));

    // Network-only work is done once and shared by every application;
    // the context does not read `network` again (see `louvain.h`), so
    // `network` may be the consensus matrix that is reset below
    struct louvain_ctx* ctx = ws->ctx = louvain_ctx_create(network, m, resolution);

    // Initialize what the method needs
    if(method == CONSENSUS_ITERATIVE) {
        memset(ws->consensus_matrix, 0, (size_t) m * m * sizeof(double));
    } else if(method == CONSENSUS_MOST_COMMON) {
        row_set_reset(&ws->distinct, m, iter);
    }

    // Initialize highest modularity
    int best = -1;

    // Apply algorithm
    for(int k = 0; k < iter; k++) {

        // Obtain sub-seed
        double sub_seed = (double) next(&seed_state);

        // Apply Louvain
        louvain_ctx_run(
            ctx, sub_seed, lower_order, 0 /* keep_levels */,
            ws->row, ws->modularities + k
        );

        // Write application (as `t(nvapply(...))`, labels + 1)
        if(out_memberships != NULL) {
            for(int i = 0; i < m; i++) {
                out_memberships[k + (size_t) i * iter] = (double) (ws->row[i] + 1);
            }
        }

        // First application (the selection unless the method picks another)
        if(k == 0) {
            memcpy(ws->selected_row, ws->row, m * sizeof(int));
        }

        // Update the method's summary
        if(method == CONSENSUS_MOST_COMMON) {

            // Distinct applications
            row_set_insert(&ws->distinct, ws->row, k);

        } else if(method == CONSENSUS_HIGHEST_MODULARITY) {

            // Highest modularity (first maximum, ignoring missing)
            double Q = ws->modularities[k];
            if(!ISNAN(Q) && (best < 0 || Q > ws->modularities[best])) {
                best = k;
                memcpy(ws->selected_row, ws->row, m * sizeof(int));
            }

        } else if(method == CONSENSUS_ITERATIVE) {

            // Co-assignment counts
            accumulate_coassignment(ws, ws->row, m);

        }

    }

    // Free memory
    louvain_ctx_free(ctx);
    ws->ctx = NULL;

}

// Determine whether any node is connected (`node_strength != 0`)
static int any_connected(const double* network, int m) {

    // Loop over nodes
    for(int i = 0; i < m; i++) {

        // Compute node strength
        double strength = 0.0;
        const double* column = network + (size_t) i * m;
        for(int j = 0; j < m; j++) {
            strength += column[j];
        }

        // Check for connection
        if(strength != 0) {
            return 1;
        }

    }

    // All nodes are unconnected
    return 0;

}

// Consensus clustering
int consensus_louvain(
    struct consensus_workspace* ws, const double* network, int m,
    double seed, double resolution, int lower_order, int method,
    int* selected, double* out_memberships, int* iterations
) {

    // Initialize iterators
    int i, j;

    // Obtain number of applications
    int iter = ws->consensus_iter;

    // Initialize iterations
    *iterations = 1;

    // Return for unconnected network
    if(!any_connected(network, m)) {
        return 0;
    }

    // Iterative method
    if(method == CONSENSUS_ITERATIVE) {

        // Allocate consensus matrix
        ensure_iterative(ws);

        // Initialize network
        const double* current = network;

        // Loop over for consensus
        while(1) {

            // Each pass needs its own reproducible seed (`NULL` stays random)
            double pass_seed = ISNAN(seed) ? seed : seed + *iterations - 1;

            // Apply algorithm (counts co-assignments in the consensus matrix)
            consensus_application(
                ws, current, m, pass_seed, resolution, lower_order, method,
                out_memberships
            );

            // Initialize consensus matrix and binary check
            double* consensus_matrix = ws->consensus_matrix;
            int binary = 1;

            // Loop over to get proportions
            for(i = 0; i < m; i++) {
                for(j = i; j < m; j++) {

                    // Divide co-assignments by iterations
                    double proportion = consensus_matrix[(size_t) i * m + j] / (double) iter;

                    // Threshold values
                    if(proportion < ITERATIVE_THRESHOLD) {
                        proportion = 0;
                    }

                    // Fill consensus matrix
                    consensus_matrix[(size_t) i * m + j] = consensus_matrix[(size_t) j * m + i] = proportion;

                    // Check for binary
                    binary &= (proportion == 0 || proportion == 1);

                }
            }

            // Check for break
            if(binary) {
                break;
            }

            // Remove self-loops (every node is always co-assigned with itself)
            for(i = 0; i < m; i++) {
                consensus_matrix[(size_t) i * m + i] = 0;
            }

            // Increase iterations
            (*iterations)++;

            // Update network (the consensus matrix is only reset once the
            // next pass's Louvain context has been created from it)
            current = consensus_matrix;

            // Allow user to interrupt long-running consensus
            R_CheckUserInterrupt();

        }

        // First application of the final pass (`ws->selected_row`)

    } else {

        // Apply algorithm
        consensus_application(
            ws, network, m, seed, resolution, lower_order, method,
            out_memberships
        );

        // Most common method
        if(method == CONSENSUS_MOST_COMMON) {

            // Most frequent solution (first maximum, in order of first
            // appearance, as `count_table()` + `which.max()`)
            const struct row_set* distinct = &ws->distinct;
            int best = 0;
            for(int k = 1; k < distinct->n_unique; k++) {
                if(distinct->counts[k] > distinct->counts[best]) {
                    best = k;
                }
            }

            // Set selected application
            memcpy(ws->selected_row, distinct->rows + (size_t) best * m, m * sizeof(int));

        }

        // "highest_modularity" was selected during the applications;
        // otherwise the first application is selected

    }

    // Set selected solution (1-based Louvain labels, as R receives them)
    for(i = 0; i < m; i++) {
        selected[i] = ws->selected_row[i] + 1;
    }

    // Return connected
    return 1;

}

// `r_method`: 0 = "most_common", 1 = "highest_modularity",
// 2 = "iterative", 3 = memberships only ("lowest_tefi")
// `r_seed`: `NA` for `seed = NULL`
// `r_return_memberships`: whether to return every application (skipped
// when R only needs the selected solution)
//
// `R_ExecWithCleanup()` frees the memory however the call ends: a normal
// return, a user interrupt, or an R error (e.g., a failed allocation)
struct consensus_call {
    SEXP r_network, r_resolution, r_seed, r_lower_order; // arguments
    SEXP r_consensus_iter, r_method, r_return_memberships;
    struct consensus_workspace* ws; // memory to free
    int* selected;
};

// Free the memory of a call
static void consensus_call_free(void* data) {
    struct consensus_call* call = (struct consensus_call*) data;
    consensus_workspace_free(call->ws);
    free(call->selected);
    call->ws = NULL;
    call->selected = NULL;
}

// Body of `r_louvain_consensus`
static SEXP consensus_call_run(void* data) {

    // Obtain call
    struct consensus_call* call = (struct consensus_call*) data;

    // Obtain columns and arguments
    int m = ncols(call->r_network);
    int iter = asInteger(call->r_consensus_iter);
    int method = asInteger(call->r_method);
    const double* network = REAL(call->r_network);

    // Every application is returned for every method but "iterative"
    int return_memberships = asLogical(call->r_return_memberships) == TRUE &&
        method != CONSENSUS_ITERATIVE && any_connected(network, m);

    // Initialize iterations
    int iterations = 1;

    // Create R output list
    int n_protect = 0;
    SEXP r_output = PROTECT(allocVector(VECSXP, 4)); n_protect++;

    // Allocate every application as an R matrix (written in place)
    double* out_memberships = NULL;
    if(return_memberships) {
        SEXP r_memberships = PROTECT(allocMatrix(REALSXP, iter, m)); n_protect++;
        SET_VECTOR_ELT(r_output, 1, r_memberships);
        out_memberships = REAL(r_memberships);
    }

    // Initialize workspace and selected solution
    struct consensus_workspace* ws = call->ws = consensus_workspace_create(m, iter);
    int* selected = call->selected = (int*)malloc((m > 0 ? m : 1) * sizeof(int));

    // Call the C function
    int connected = consensus_louvain(
        ws, network, m, asReal(call->r_seed), asReal(call->r_resolution),
        asInteger(call->r_lower_order), method, selected, out_memberships,
        &iterations
    );

    // Convert the selected solution to an R numeric vector
    SEXP r_selected = PROTECT(allocVector(REALSXP, m)); n_protect++;
    for(int i = 0; i < m; i++) {
        REAL(r_selected)[i] = connected ? (double) selected[i] : NA_REAL;
    }
    SET_VECTOR_ELT(r_output, 0, r_selected);

    // Convert the modularities to an R numeric vector ("highest_modularity")
    if(connected && method == CONSENSUS_HIGHEST_MODULARITY) {
        SEXP r_modularities = PROTECT(allocVector(REALSXP, iter)); n_protect++;
        memcpy(REAL(r_modularities), ws->modularities, iter * sizeof(double));
        SET_VECTOR_ELT(r_output, 2, r_modularities);
    }

    // Set iterations ("iterative")
    SET_VECTOR_ELT(r_output, 3, ScalarReal((double) iterations));

    // Assign names to the output list
    SEXP names = PROTECT(allocVector(STRSXP, 4)); n_protect++;
    SET_STRING_ELT(names, 0, mkChar("selected"));
    SET_STRING_ELT(names, 1, mkChar("memberships"));
    SET_STRING_ELT(names, 2, mkChar("modularities"));
    SET_STRING_ELT(names, 3, mkChar("iterations"));
    setAttrib(r_output, R_NamesSymbol, names);

    // Release protected SEXP objects
    UNPROTECT(n_protect);

    // Return the result
    return r_output;

}

SEXP r_louvain_consensus(
    SEXP r_network, SEXP r_resolution, SEXP r_seed, SEXP r_lower_order,
    SEXP r_consensus_iter, SEXP r_method, SEXP r_return_memberships
) {

    // Check for square network (otherwise, reads out of bounds)
    if(nrows(r_network) != ncols(r_network)) {
        error("The network must be a square matrix");
    }

    // Set up call
    struct consensus_call call = {
        r_network, r_resolution, r_seed, r_lower_order,
        r_consensus_iter, r_method, r_return_memberships, NULL, NULL
    };

    // Return the result (always frees memory)
    return R_ExecWithCleanup(consensus_call_run, &call, consensus_call_free, &call);

}
