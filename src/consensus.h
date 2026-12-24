#ifndef CONSENSUS_H
#define CONSENSUS_H

#include <stddef.h>
#include <stdint.h>

// Consensus methods (`consensus.method` in `community.consensus`)
#define CONSENSUS_MOST_COMMON 0
#define CONSENSUS_HIGHEST_MODULARITY 1
#define CONSENSUS_ITERATIVE 2
#define CONSENSUS_NONE 3 // memberships only (selection done in R, e.g., "lowest_tefi")

// Distinct rows of length `ncol`, in order of first appearance, inserted one
// at a time (open-addressing hash table; each distinct row is copied, so the
// inserted rows may be overwritten afterward)
struct row_set {
    int ncol;
    int max_rows;           // most rows that can be inserted (table sizing)
    int mask;               // table size - 1 (power of two, load <= 0.5)
    int* table;             // table size: distinct index, -1 = empty
    uint64_t* hashes;       // max_rows: hash of each distinct row
    int* first_row;         // max_rows: insertion index of first appearance
    int* counts;            // max_rows: frequency of each distinct row
    int* rows;              // n_unique x ncol: each distinct row
    size_t rows_size;       // allocated ints of `rows` (grows by doubling)
    int n_unique;           // number of distinct rows
};

// Scratch memory for `consensus_louvain`, sized for networks up to `max_n`
// nodes and `consensus_iter` applications (reusable across calls). Memory
// that only one method needs is allocated on its first use
struct consensus_workspace {
    int max_n;
    int consensus_iter;
    int* row;                 // max_n: membership of one application
    int* selected_row;        // max_n: selected application
    double* modularities;     // consensus_iter
    int* community_start;     // max_n + 1: counting sort ("iterative")
    int* community_members;   // max_n: counting sort ("iterative")
    int* community_cursor;    // max_n: counting sort ("iterative")
    double* consensus_matrix; // max_n x max_n ("iterative")
    struct row_set distinct;  // distinct applications ("most_common")
    struct louvain_ctx* ctx;  // Louvain context in use (kept here so that an
                              // interrupted run can free it)
};

// Create a workspace
struct consensus_workspace* consensus_workspace_create(int max_n, int consensus_iter);

// Free a workspace
void consensus_workspace_free(struct consensus_workspace* ws);

/* Louvain consensus clustering on a `m x m` network (`m <= max_n`).

   `seed` follows `community.consensus`: NaN = `NULL` (random), otherwise
   the value passed to `reproducible_seeds()` (0 = random)

   Writes the selected solution (Louvain labels + 1, *not* reindexed) to
   `selected`; when `out_memberships` is not NULL, also writes every
   application (of the final pass for "iterative") to it as a
   `consensus_iter x m` column-major matrix of Louvain labels + 1 (as R's
   `t(nvapply(...))`). After the call, `ws->modularities` holds each
   application's modularity and `*iterations` the number of passes
   ("iterative"; 1 otherwise)

   Returns 0 when every node is unconnected (R returns all `NA`), 1 otherwise */
int consensus_louvain(
    struct consensus_workspace* ws, const double* network, int m,
    double seed, double resolution, int lower_order, int method,
    int* selected, double* out_memberships, int* iterations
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
