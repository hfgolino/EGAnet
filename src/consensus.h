#ifndef CONSENSUS_H
#define CONSENSUS_H

#include <stdint.h>

// Consensus methods (`consensus.method` in `community.consensus`)
#define CONSENSUS_MOST_COMMON 0
#define CONSENSUS_HIGHEST_MODULARITY 1
#define CONSENSUS_ITERATIVE 2
#define CONSENSUS_NONE 3 // memberships only (selection done in R, e.g., "lowest_tefi")

// Scratch memory for `consensus_louvain`, sized for networks up to `max_n`
// nodes and `consensus_iter` applications (reusable across calls)
struct consensus_workspace {
    int consensus_iter;
    double* seeds;            // consensus_iter
    int* memberships;         // consensus_iter x max_n, row-major, 0-based labels
    double* modularities;     // consensus_iter
    int* first_row;           // consensus_iter
    int* counts;              // consensus_iter
    double* network_buffer;   // max_n x max_n (iterative)
    double* consensus_matrix; // max_n x max_n (iterative)
};

// Create a workspace
struct consensus_workspace* consensus_workspace_create(int max_n, int consensus_iter);

// Free a workspace
void consensus_workspace_free(struct consensus_workspace* ws);

/* Louvain consensus clustering on a `m x m` network (`m <= max_n`).

   `seed` follows `community.consensus`: NaN = `NULL` (random), otherwise
   the value passed to `reproducible_seeds()` (0 = random)

   Writes the selected solution (Louvain labels + 1, *not* reindexed) to
   `selected`; after the call, `ws->memberships` and `ws->modularities`
   hold every application (of the final pass for "iterative") and
   `*iterations` the number of passes ("iterative"; 1 otherwise)

   Returns 0 when every node is unconnected (R returns all `NA`), 1 otherwise */
int consensus_louvain(
    struct consensus_workspace* ws, const double* network, int m,
    double seed, double resolution, int lower_order, int method,
    int* selected, int* iterations
);

// Relabel 1-based labels by order of first appearance (labels <= 0 are
// treated as missing and kept); `max_label` bounds the labels. Returns
// the number of distinct labels
int reindex_first_appearance(int* x, int n, int max_label);

// Distinct rows of a row-major `nrow x ncol` int matrix, in order of first
// appearance (`first_row`: where each first appears, `counts`: frequency).
// Returns the number of distinct rows
int distinct_rows(const int* rows, int nrow, int ncol, int* first_row, int* counts);

// Largest value in an integer vector (0 if all are smaller)
int max_int(const int* x, int n);

#endif /* CONSENSUS_H */
