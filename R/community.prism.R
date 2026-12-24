#' @title Pairwise Resolution Iteration via Subgraph Modularity (PRISM)
#'
#' @description Iteratively tests pairwise unions of communities for a
#' modularity gain at the subgraph level and merges communities whenever
#' the union increases modularity relative to the communities' separate
#' memberships. Iteration continues until no pair of communities yields a
#' consistent, positive gain, at which point the partition is returned.
#' The approach operates on single subgraphs rather than the full network
#' at each comparison, which is intended to overcome the modularity
#' resolution limit described by Fortunato and Barthelemy (2007)
#'
#' @param network Matrix or \code{igraph} network object
#'
#' @param algorithm Character or \code{igraph} \code{cluster_*} function
#' (length = 1).
#' Available options:
#'
#' \itemize{
#'
#' \item \code{"edge_betweenness"} --- See \code{\link[igraph]{cluster_edge_betweenness}} for more details
#'
#' \item \code{"fast_greedy"} --- See \code{\link[igraph]{cluster_fast_greedy}} for more details
#'
#' \item \code{"fluid"} --- See \code{\link[igraph]{cluster_fluid_communities}} for more details
#'
#' \item \code{"infomap"} --- See \code{\link[igraph]{cluster_infomap}} for more details
#'
#' \item \code{"label_prop"} --- See \code{\link[igraph]{cluster_label_prop}} for more details
#'
#' \item \code{"leading_eigen"} --- See \code{\link[igraph]{cluster_leading_eigen}} for more details
#'
#' \item \code{"leiden"} --- See \code{\link[igraph]{cluster_leiden}} for more details.
#' \emph{Note}: The Leiden algorithm will default to the
#' modularity objective function (\code{objective_function = "modularity"}).
#' Set \code{objective_function = "CPM"} to use the
#' Constant Potts Model instead (see examples)
#'
#' \item \code{"louvain"} --- Applies \code{EGAnet}'s own C implementation of the
#' Louvain algorithm (Blondel et al., 2008), which replaces
#' \code{\link[igraph]{cluster_louvain}}. Accepts \code{resolution} (defaults
#' to \code{1}), \code{seed} (defaults to \code{NULL}, i.e., not reproducible),
#' and \code{order} (\code{"higher"} or \code{"lower"}; defaults to
#' \code{"higher"}). Unlike \code{igraph::cluster_louvain}, which draws on R's
#' global random number generator, this implementation's randomness depends
#' only on \code{seed} -- making it reproducible regardless of R's RNG state,
#' call order, or parallelization
#'
#' \item \code{"optimal"} --- See \code{\link[igraph]{cluster_optimal}} for more details
#'
#' \item \code{"spinglass"} --- See \code{\link[igraph]{cluster_spinglass}} for more details
#'
#' \item \code{"walktrap"} --- See \code{\link[igraph]{cluster_walktrap}} for more details
#'
#' }
#'
#' @param allow.singleton Boolean (length = 1).
#' Whether singleton or single node communities should be allowed.
#' Passed on to the function selected via \code{algorithm}.
#' When \code{FALSE}, singleton communities will be set to
#' missing (\code{NA}); otherwise, when \code{TRUE}, singleton
#' communities will be allowed
#'
#' @param seed Numeric (length = 1).
#' Sets seed for reproducible results.
#' Defaults to \code{NULL} or random results.
#' Passed on to the function selected via \code{algorithm} (relevant for
#' \code{algorithm = "louvain"}) for \emph{every} pairwise subgraph
#' comparison performed during the iterative procedure, making the
#' entire PRISM procedure reproducible
#'
#' @param ... Additional arguments to be passed on to the community
#' detection function selected via \code{algorithm}
#' (see \code{\link{community.consensus}} or \code{\link{community.detection}}
#' for their respective arguments)
#'
#' @return Returns a named vector of final community memberships obtained
#' by iterating pairwise resolution over subgraph modularity until
#' convergence (i.e., until no further consistent modularity gain is found)
#'
#' @author Alexander P. Christensen <alexpaulchristensen@gmail.com>
#'
#' @examples
#' # Load data
#' wmt <- wmt2[,7:24]
#'
#' # Estimate network
#' network <- EBICglasso.qgraph(data = wmt)
#'
#' # Compute PRISM memberships (Louvain-based consensus)
#' community.prism(network)
#'
#' # Compute PRISM memberships (single-algorithm community detection)
#' community.prism(network, algorithm = "walktrap")
#'
#' @references
#' Granell, C., Gomez, S., & Arenas, A. (2012).
#' Hierarchical multiresolution method to overcome the resolution limit in complex networks.
#' \emph{International Journal of Bifurcation and Chaos}, \emph{22}(07), 1250171.
#'
#' Fortunato, S., & Barthelemy, M. (2007).
#' Resolution limit in community detection.
#' \emph{Proceedings of the National Academy of Sciences}, \emph{104}(1), 36-41.
#'
#' @export
#'
# Pairwise Resolution Iteration via Subgraph Modularity ----
# Updated 18.12.2026
community.prism <- function(
    network, algorithm = c(
      "edge_betweenness", "fast_greedy",
      "fluid", "infomap", "label_prop",
      "leading_eigen", "leiden", "louvain", "optimal",
      "spinglass", "walktrap"
    ),
    allow.singleton = FALSE, seed = NULL, ...
)
{

  # Obtain ellipse
  ellipse <- list(...)

  # Check for missing arguments (argument, default, function)
  algorithm <- set_default(algorithm, "louvain", community.detection)

  # Louvain consensus method (as in `community.consensus`)
  consensus.method <- swiftelse(
    is.null(ellipse[["consensus.method"]]), "most_common", ellipse[["consensus.method"]]
  )
  consensus.method <- set_default(consensus.method, "most_common", community.consensus)

  # Only Louvain consensus is implemented in C (see `src/prism.c`);
  # every other algorithm (and "lowest_tefi", which needs a correlation
  # matrix for each subgraph) uses the R version in `R_versions.R`
  if(
    !is.character(algorithm) || algorithm != "louvain" ||
    consensus.method == "lowest_tefi"
  ){
    return(
      r_community.prism(
        network = network, algorithm = algorithm,
        allow.singleton = allow.singleton, seed = seed, ...
      )
    )
  }

  # 'seed' errors
  if(!is.null(seed)){
    length_error(seed, 1, "community.prism")
    typeof_error(seed, "numeric", "community.prism")
    range_error(seed, c(0, Inf), "community.prism")
  }

  # Consensus arguments (defaults of `community.consensus`)
  order <- swiftelse(is.null(ellipse[["order"]]), "higher", ellipse[["order"]])
  order <- set_default(order, "higher", community.consensus)
  resolution <- swiftelse(is.null(ellipse[["resolution"]]), 1, ellipse[["resolution"]])
  consensus.iter <- swiftelse(is.null(ellipse[["consensus.iter"]]), 1000, ellipse[["consensus.iter"]])

  # 'resolution' errors
  length_error(resolution, 1, "community.prism")
  typeof_error(resolution, "numeric", "community.prism")
  range_error(resolution, c(0, Inf), "community.prism")

  # 'consensus.iter' errors
  length_error(consensus.iter, 1, "community.prism")
  typeof_error(consensus.iter, "numeric", "community.prism")
  range_error(consensus.iter, c(1, Inf), "community.prism")

  # Check for {igraph} network
  if(is(network, "igraph")){
    network <- igraph2matrix(network)
  }

  # Use network matrix
  network <- abs(as.matrix(network))

  # Check for square network
  if(dim(network)[1] != dim(network)[2]){
    stop("The network must be a square matrix", call. = FALSE)
  }

  # Remove self-loops (e.g., ones on the diagonal of a correlation matrix)
  diag(network) <- 0

  # Check for names
  network <- ensure_dimension_names(network)

  # Set original node names
  original_node_names <- dimnames(network)[[2]]

  # Check for disconnected nodes
  include <- colSums(network) != 0

  # Create final memberships
  final_wc <- structure(
    rep(NA, length(include)),
    names = original_node_names
  )

  # Check for at least one connected node
  if(any(include)){

    # Compute PRISM memberships in C (see `src/prism.c`); the original
    # R implementation is kept as `r_community.prism` (see `R_versions.R`)
    # and gives identical results for the same `seed`
    final_wc[include] <- .Call(
      "r_prism",
      network[include, include, drop = FALSE] * 1, # ensure double storage
      as.double(swiftelse(is.null(seed), NA, seed)), # `NA` = `NULL`
      as.double(resolution),
      as.integer(order == "lower"),
      as.integer(consensus.iter),
      switch(
        consensus.method,
        "most_common" = 0L,
        "highest_modularity" = 1L,
        "iterative" = 2L
      ),
      as.logical(allow.singleton),
      PACKAGE = "EGAnet"
    )

  }

  # Add methods to membership attributes
  attr(final_wc, "methods") <- list(
    algorithm = obtain_algorithm_name(algorithm),
    objective_function = ellipse$objective_function
    # `objective_function` will be NULL unless it's there!
  )

  # Make memberships have S3 class
  class(final_wc) <- "EGA.community"

  # Return memberships
  return(final_wc)

}
