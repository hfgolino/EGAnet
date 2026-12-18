/* Louvain consensus clustering (`community.consensus`)

   C version of the R code kept as `r_community.consensus` and its helpers
   (see R/R_versions.R). For the same network, arguments, and `seed`, the
   results are identical to the R version:

     - sub-seeds: `reproducible_seeds()` -- xoshiro256++ seeded by
       `seed_from_double()`, each sub-seed `(double) next()`
     - each application: `louvain()` (see src/louvain.c); the network-only
       work is shared by every application through one `louvain_ctx`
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

// Generate sub-seeds (as `reproducible_seeds(n, seed)`)
static void consensus_seeds(double* seeds, int n, double seed) {

    // Seed the random number generator
    xoshiro256_state state;
    seed_xoshiro256(&state, seed_from_double(seed));

    // Generate sub-seeds
    for(int i = 0; i < n; i++) {
        seeds[i] = (double) next(&state);
    }

}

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

// Distinct rows in order of first appearance (as `count_table`)
int distinct_rows(const int* rows, int nrow, int ncol, int* first_row, int* counts) {

    // Open-addressing hash table (power of two, load <= 0.5)
    int table_size = 2;
    while(table_size < 2 * nrow) {
        table_size <<= 1;
    }
    int mask = table_size - 1;

    // Initialize table (-1 = empty) and hashes of distinct rows
    int* table = (int*)malloc(table_size * sizeof(int));
    uint64_t* hashes = (uint64_t*)malloc((nrow > 0 ? nrow : 1) * sizeof(uint64_t));
    for(int i = 0; i < table_size; i++) {
        table[i] = -1;
    }

    // Initialize number of distinct rows
    int n_unique = 0;

    // Loop over rows
    for(int r = 0; r < nrow; r++) {

        // Obtain row and its hash
        const int* row = rows + (size_t) r * ncol;
        uint64_t hash = hash_row(row, ncol);
        int slot = (int)(hash & mask);

        // Probe the table
        while(1) {

            // Obtain distinct row in slot
            int k = table[slot];

            // New distinct row
            if(k < 0) {
                table[slot] = n_unique;
                hashes[n_unique] = hash;
                first_row[n_unique] = r;
                counts[n_unique] = 1;
                n_unique++;
                break;
            }

            // Existing distinct row
            if(
                hashes[k] == hash &&
                memcmp(rows + (size_t) first_row[k] * ncol, row, ncol * sizeof(int)) == 0
            ) {
                counts[k]++;
                break;
            }

            // Next slot
            slot = (slot + 1) & mask;

        }

    }

    // Free memory
    free(table);
    free(hashes);

    // Return number of distinct rows
    return n_unique;

}

/* Functions for the Consensus Workspace */

// Create a workspace
struct consensus_workspace* consensus_workspace_create(int max_n, int consensus_iter) {

    // Initialize workspace
    struct consensus_workspace* ws = (struct consensus_workspace*)calloc(1, sizeof(struct consensus_workspace));
    ws->consensus_iter = consensus_iter;

    // Sizes (at least one element)
    size_t memberships_size = (size_t) consensus_iter * max_n > 0 ? (size_t) consensus_iter * max_n : 1;
    size_t network_size = (size_t) max_n * max_n > 0 ? (size_t) max_n * max_n : 1;

    // Allocate memory
    ws->seeds = (double*)malloc(consensus_iter * sizeof(double));
    ws->memberships = (int*)malloc(memberships_size * sizeof(int));
    ws->modularities = (double*)malloc(consensus_iter * sizeof(double));
    ws->first_row = (int*)malloc(consensus_iter * sizeof(int));
    ws->counts = (int*)malloc(consensus_iter * sizeof(int));
    ws->network_buffer = (double*)malloc(network_size * sizeof(double));
    ws->consensus_matrix = (double*)malloc(network_size * sizeof(double));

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
    free(ws->seeds);
    free(ws->memberships);
    free(ws->modularities);
    free(ws->first_row);
    free(ws->counts);
    free(ws->network_buffer);
    free(ws->consensus_matrix);
    free(ws);

}

/* Functions for Consensus Clustering */

// Standard application method (as `consensus_application`): apply Louvain
// once per sub-seed
static void consensus_application(
    struct consensus_workspace* ws, const double* network, int m,
    double seed, double resolution, int lower_order
) {

    // Generate a reproducible sub-seed for each application
    consensus_seeds(ws->seeds, ws->consensus_iter, seed);

    // Network-only work is done once and shared by every application
    struct louvain_ctx* ctx = louvain_ctx_create(network, m, resolution);

    // Apply algorithm
    for(int k = 0; k < ws->consensus_iter; k++) {
        louvain_ctx_run(
            ctx, ws->seeds[k], lower_order, 0 /* keep_levels */,
            ws->memberships + (size_t) k * m, ws->modularities + k
        );
    }

    // Free memory
    louvain_ctx_free(ctx);

}

// Consensus clustering
int consensus_louvain(
    struct consensus_workspace* ws, const double* network, int m,
    double seed, double resolution, int lower_order, int method,
    int* selected, int* iterations
) {

    // Initialize iterators
    int i, j, k;

    // Obtain number of applications
    int iter = ws->consensus_iter;

    // Initialize iterations
    *iterations = 1;

    // Determine whether all nodes are unconnected (`node_strength == 0`)
    int any_connected = 0;
    for(i = 0; i < m && !any_connected; i++) {

        // Compute node strength
        double strength = 0.0;
        const double* column = network + (size_t) i * m;
        for(j = 0; j < m; j++) {
            strength += column[j];
        }

        // Check for connection
        any_connected = strength != 0;

    }

    // Return for unconnected network
    if(!any_connected) {
        return 0;
    }

    // Initialize selected application
    int chosen = 0;

    // Iterative method
    if(method == CONSENSUS_ITERATIVE) {

        // Initialize network
        const double* current = network;

        // Loop over for consensus
        while(1) {

            // Each pass needs its own reproducible seed (`NULL` stays random)
            double pass_seed = ISNAN(seed) ? seed : seed + *iterations - 1;

            // Apply algorithm
            consensus_application(ws, current, m, pass_seed, resolution, lower_order);

            // Initialize consensus matrix and binary check
            double* consensus_matrix = ws->consensus_matrix;
            int binary = 1;

            // Loop over to get proportions
            for(i = 0; i < m; i++) {
                for(j = i; j < m; j++) {

                    // Count co-assignments
                    int count = 0;
                    for(k = 0; k < iter; k++) {
                        const int* row = ws->memberships + (size_t) k * m;
                        count += row[i] == row[j];
                    }

                    // Divide by iterations
                    double proportion = (double) count / (double) iter;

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

            // Increase iterations
            (*iterations)++;

            // Update network (if continuing)
            memcpy(ws->network_buffer, consensus_matrix, (size_t) m * m * sizeof(double));
            current = ws->network_buffer;

            // Allow user to interrupt long-running consensus
            R_CheckUserInterrupt();

        }

        // First application of the final pass
        chosen = 0;

    } else {

        // Apply algorithm
        consensus_application(ws, network, m, seed, resolution, lower_order);

        // Most common method
        if(method == CONSENSUS_MOST_COMMON) {

            // Obtain distinct solutions
            int n_unique = distinct_rows(ws->memberships, iter, m, ws->first_row, ws->counts);

            // Most frequent solution (first maximum)
            int best = 0;
            for(k = 1; k < n_unique; k++) {
                if(ws->counts[k] > ws->counts[best]) {
                    best = k;
                }
            }

            // Set selected application
            chosen = ws->first_row[best];

        } else if(method == CONSENSUS_HIGHEST_MODULARITY) { // Highest modularity method

            // Highest modularity (first maximum, ignoring missing)
            int best = -1;
            for(k = 0; k < iter; k++) {
                double Q = ws->modularities[k];
                if(!ISNAN(Q) && (best < 0 || Q > ws->modularities[best])) {
                    best = k;
                }
            }

            // Set selected application
            chosen = best < 0 ? 0 : best;

        }

    }

    // Set selected solution (1-based Louvain labels, as R receives them)
    const int* row = ws->memberships + (size_t) chosen * m;
    for(i = 0; i < m; i++) {
        selected[i] = row[i] + 1;
    }

    // Return connected
    return 1;

}

// `r_method`: 0 = "most_common", 1 = "highest_modularity",
// 2 = "iterative", 3 = memberships only ("lowest_tefi")
// `r_seed`: `NA` for `seed = NULL`
SEXP r_louvain_consensus(
    SEXP r_network, SEXP r_resolution, SEXP r_seed, SEXP r_lower_order,
    SEXP r_consensus_iter, SEXP r_method
) {

    // Obtain columns and arguments
    int m = ncols(r_network);
    int iter = asInteger(r_consensus_iter);
    int method = asInteger(r_method);

    // Initialize iterations
    int iterations = 1;

    // Initialize workspace and selected solution
    struct consensus_workspace* ws = consensus_workspace_create(m, iter);
    int* selected = (int*)malloc((m > 0 ? m : 1) * sizeof(int));

    // Call the C function
    int connected = consensus_louvain(
        ws, REAL(r_network), m, asReal(r_seed), asReal(r_resolution),
        asInteger(r_lower_order), method, selected, &iterations
    );

    // Create R output list
    int n_protect = 0;
    SEXP r_output = PROTECT(allocVector(VECSXP, 4)); n_protect++;

    // Convert the selected solution to an R numeric vector
    SEXP r_selected = PROTECT(allocVector(REALSXP, m)); n_protect++;
    for(int i = 0; i < m; i++) {
        REAL(r_selected)[i] = connected ? (double) selected[i] : NA_REAL;
    }
    SET_VECTOR_ELT(r_output, 0, r_selected);

    // Convert every application to an R matrix (as `t(nvapply(...))`)
    if(connected && method != CONSENSUS_ITERATIVE) {

        SEXP r_memberships = PROTECT(allocMatrix(REALSXP, iter, m)); n_protect++;
        double* output = REAL(r_memberships);

        for(int k = 0; k < iter; k++) {
            const int* row = ws->memberships + (size_t) k * m;
            for(int i = 0; i < m; i++) {
                output[k + (size_t) i * iter] = (double) (row[i] + 1);
            }
        }

        SET_VECTOR_ELT(r_output, 1, r_memberships);

    }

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

    // Free memory
    free(selected);
    consensus_workspace_free(ws);

    // Release protected SEXP objects
    UNPROTECT(n_protect);

    // Return the result
    return r_output;

}
