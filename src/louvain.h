#ifndef LOUVAIN_H
#define LOUVAIN_H

// Louvain context: network-only quantities (pairwise modularity values,
// adjacency list, ...) computed once and shared by every run on the same
// network, plus a workspace so that runs do not allocate memory
struct louvain_ctx;

// Create a context for a `n x n` (column-major, non-negative) network
struct louvain_ctx* louvain_ctx_create(const double* network, int n, double resolution);

// One Louvain run (`seed` as in `louvain()`; 0 = clock time). Writes the last
// valid level's membership (0-based) and modularity (either may be NULL),
// keeps every valid level in the context when `keep_levels`, and returns
// the number of valid levels
int louvain_ctx_run(
    struct louvain_ctx* ctx, double seed, int lower_order, int keep_levels,
    int* out_membership, double* out_modularity
);

// Free a context
void louvain_ctx_free(struct louvain_ctx* ctx);

#endif /* LOUVAIN_H */
