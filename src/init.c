#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

// Declare the C functions you want to make available to R here
extern SEXP r_signed_modularity(SEXP r_input_network, SEXP r_input_memberships, SEXP r_resolution);
extern SEXP r_louvain(SEXP r_input_network, SEXP r_resolution, SEXP r_seed, SEXP r_lower_order);
extern SEXP r_polychoric_correlation_matrix(SEXP r_input_matrix, SEXP r_empty_method, SEXP r_empty_value, SEXP r_rows, SEXP r_cols);
extern SEXP r_ziggurat(SEXP n, SEXP r_seed);
extern SEXP r_xoshiro_seeds(SEXP n, SEXP r_seed);
extern SEXP r_xoshiro_uniform(SEXP n, SEXP r_seed);
extern SEXP r_xoshiro_shuffle(SEXP r_vector, SEXP r_seed);
extern SEXP r_xoshiro_shuffle_replace(SEXP r_vector, SEXP r_size, SEXP r_seed);
extern SEXP r_exact_signs(SEXP r_ordered_network, SEXP r_max_visited);
extern SEXP r_louvain_consensus(SEXP r_network, SEXP r_resolution, SEXP r_seed, SEXP r_lower_order, SEXP r_consensus_iter, SEXP r_method, SEXP r_return_memberships);
extern SEXP r_prism(SEXP r_network, SEXP r_seed, SEXP r_resolution, SEXP r_lower_order, SEXP r_consensus_iter, SEXP r_consensus_method, SEXP r_allow_singleton);
extern SEXP r_available_memory(void);

// Register native routine
static const R_CallMethodDef CallEntries[] = {

    {
        "r_signed_modularity", // Name of function call in R
        (DL_FUNC)&r_signed_modularity, // Name of C function
         3 // Number of arguments
    },
    {
        "r_louvain", // Name of function call in R
        (DL_FUNC)&r_louvain, // Name of C function
         4 // Number of arguments
    },
    {
        "r_polychoric_correlation_matrix", // Name of function call in R
        (DL_FUNC)&r_polychoric_correlation_matrix, // Name of C function
         5 // Number of arguments
    },
    {
        "r_ziggurat", // Name of function call in R
        (DL_FUNC)&r_ziggurat, // Name of C function
         2 // Number of arguments
    },
    {
        "r_xoshiro_uniform", // Name of function call in R
        (DL_FUNC)&r_xoshiro_uniform, // Name of C function
         2 // Number of arguments
    },
    {
        "r_xoshiro_seeds", // Name of function call in R
        (DL_FUNC)&r_xoshiro_seeds, // Name of C function
         2 // Number of arguments
    },
    {
        "r_xoshiro_shuffle", // Name of function call in R
        (DL_FUNC)&r_xoshiro_shuffle, // Name of C function
         2 // Number of arguments
    },
    {
        "r_xoshiro_shuffle_replace", // Name of function call in R
        (DL_FUNC)&r_xoshiro_shuffle_replace, // Name of C function
         3 // Number of arguments
    },
    {
        "r_exact_signs", // Name of function call in R
        (DL_FUNC)&r_exact_signs, // Name of C function
         2 // Number of arguments
    },
    {
        "r_louvain_consensus", // Name of function call in R
        (DL_FUNC)&r_louvain_consensus, // Name of C function
         7 // Number of arguments
    },
    {
        "r_prism", // Name of function call in R
        (DL_FUNC)&r_prism, // Name of C function
         7 // Number of arguments
    },
    {
        "r_available_memory", // Name of function call in R
        (DL_FUNC)&r_available_memory, // Name of C function
         0 // Number of arguments
    },
    {NULL, NULL, 0}

};

// Set up call in package
void R_init_EGAnet(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
