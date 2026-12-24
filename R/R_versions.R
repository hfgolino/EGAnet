#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# R VERSIONS OF FUNCTIONS CONVERTED TO C (LEGACY) ----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#
# These are the original R implementations of code that has since
# been converted to C. They are kept as internal, legacy references:
# they are not used by the documented functions (except where noted
# as a fallback) but they reproduce the C versions' results exactly
# for the same inputs and `seed` (useful for bug checking,
# benchmarking, and as readable documentation of the algorithms).
#
# Naming: `r_FUNCTION.NAME` is the R version of `FUNCTION.NAME`
#
# - `r_community.consensus` (and its `r_*` helpers) -- superseded by
#   `src/consensus.c` in `community.consensus`
#
# - `r_community.prism` -- superseded by `src/prism.c` in
#   `community.prism` for `algorithm = "louvain"`; still used by
#   `community.prism` for every other algorithm (and for
#   `consensus.method = "lowest_tefi"`)
#
# Updated 18.12.2026

#' @noRd
# Consensus clustering (legacy R) ----
# Formerly `community.consensus` (R/community.consensus.R); superseded by `r_louvain_consensus` (src/consensus.c)
# Updated 18.12.2026
r_community.consensus <- function(
    network,
    order = c("lower", "higher"), resolution = 1,
    consensus.method = c(
      "highest_modularity", "iterative",
      "most_common", "lowest_tefi"
    ), consensus.iter = 1000,
    seed = NULL,
    correlation.matrix = NULL,
    allow.singleton = FALSE,
    membership.only = TRUE,
    ...
)
{

  # Check for higher or lower order solution
  order <- set_default(order, "higher", r_community.consensus)
  consensus.method <- set_default(consensus.method, "most_common", r_community.consensus)

  # Arguments errors
  community.consensus_errors(
    network, resolution, consensus.iter, seed,
    correlation.matrix, allow.singleton, membership.only
  )

  # Check for {igraph} network
  if(is(network, "igraph")){
    network <- igraph2matrix(network)
  }

  # Use network matrix for now
  network <- abs(as.matrix(network))

  # Remove self-loops (e.g., ones on the diagonal of a correlation matrix)
  diag(network) <- 0

  # Make sure there are variable names
  network <- ensure_dimension_names(network)

  # Obtain network dimensions
  dimensions <- dim(network)

  # Check for lowest TEFI method
  if(consensus.method == "lowest_tefi"){

    # Check for NULL correlation matrix
    if(is.null(correlation.matrix)){
      stop("A correlation matrix is required to compute TEFI. Please supply network's corresponding correlation matrix using the 'correlation.matrix' argument.", call. = FALSE)
    }else if(!is_symmetric(correlation.matrix)){ # Check for symmetric correlation matrix
      stop("Correlation matrix is not symmetric.", call. = FALSE)
    }else if(dim(correlation.matrix)[2] != dimensions[2]){ # Check for same number of variables
      stop("Number of variables in 'correlation.matrix' does not match number of variables in 'network'. Double check that the correlation matrix matches the dimensions of the network.", call. = FALSE)
    }

  }

  # Obtain strength
  node_strength <- colSums(network, na.rm = TRUE)

  # Get number of nodes
  nodes <- length(node_strength)

  # Initialize memberships as missing
  membership <- rep(NA, dimensions[2])

  # Determine unconnected nodes
  unconnected <- node_strength == 0

  # Determine whether all nodes are disconnected
  if(all(unconnected)){

    # Send warning about empty network
    warning("The network input is empty. All community memberships are missing.", call. = FALSE)

    # Set up results
    result <- list(selected_solution = rep(NA, nodes))

  }else{ # Carry on if at least one node is connected

    # Check if any nodes are disconnected
    if(any(unconnected)){
      warning(
        "The network input contains unconnected nodes:\n",
        paste(names(node_strength)[unconnected], collapse = ", "),
        call. = FALSE
      )
    }

    # Algorithm function -- {EGAnet}'s own C implementation (see `src/louvain.c`)
    algorithm.FUN <- louvain

    # Algorithm arguments -- `order` is passed straight through to `louvain`,
    # which computes *only* the requested order at the C level ("lower"
    # stops after the first local-moving pass; "higher" runs full multilevel
    # aggregation), rather than always computing "higher" and slicing out
    # a level after the fact
    algorithm.ARGS <- obtain_arguments(
      FUN = algorithm.FUN,
      FUN.args = list(resolution = resolution, order = order)
    )

    # Set network directly (no need to convert to {igraph} and back --
    # `algorithm.FUN` is always our own `louvain`, which accepts a matrix)
    algorithm.ARGS[[1]] <- network

    # Get consensus method function
    consensus.FUN <- switch(
      consensus.method,
      "highest_modularity" = r_highest_modularity,
      "iterative" = r_iterative,
      "most_common" = r_most_common,
      "lowest_tefi" = r_lowest_tefi
    )

    # Set arguments
    consensus.ARGS <- list(
      FUN = algorithm.FUN,
      FUN.ARGS = as.list(algorithm.ARGS),
      consensus.iter = consensus.iter,
      seed = seed,
      correlation.matrix = correlation.matrix,
      dimensions = dimensions
    )

    # Get result
    result <- do.call(consensus.FUN, as.list(consensus.ARGS))

  }

  # Force into vector
  result$selected_solution <- force_vector(result$selected_solution)

  # Obtain network names
  network_names <- dimnames(network)[[2]]

  # Ensure names
  names(result$selected_solution) <- network_names

  # Check singleton behavior
  if(!allow.singleton){

    # Determine whether there are any singleton communities
    membership_frequency <- fast_table(result$selected_solution)

    # Singletons
    singletons <- membership_frequency == 1

    # Check for frequencies equal to one
    if(any(singletons)){

      # Identify communities
      singleton_communities <- as.numeric(
        names(membership_frequency)[singletons]
      )

      # Set values to NA
      result$selected_solution[
        result$selected_solution %in% singleton_communities
      ] <- NA

    }

  }

  # `reindex_memberships` internal is in `community.detection`
  result$selected_solution <- reindex_memberships(result$selected_solution)

  # Set methods attribute
  attr(result$selected_solution, "methods") <- list(
    algorithm = "Louvain", order = order,
    consensus.method = consensus.method,
    consensus.iter = consensus.iter
  )

  # Check for membership only
  if(membership.only){

    # Set class
    class(result$selected_solution) <- "EGA.consensus"

    # Return only membership
    return(result$selected_solution)

  }else{

    # Add names for returning full results
    ## Memberships
    if("memberships" %in% names(result)){
      dimnames(result$memberships)[[2]] <- network_names
    }

    ## Proportion Table
    if("proportion_table" %in% names(result)){
      dimnames(result$proportion_table)[[2]] <- c(network_names, "Proportion")
    }

    # Set class
    class(result) <- "EGA.consensus"

    # Return full results
    return(result)

  }

}

#' @noRd
# Standard application method (legacy R) ----
# Formerly `consensus_application`
# Updated 18.12.2026
r_consensus_application <- function(
    FUN, FUN.ARGS, consensus.iter, seed = NULL
)
{

  # Generate a reproducible sub-seed for each application -- without this,
  # every application would receive the same `seed` and therefore return
  # an identical (non-consensus) result
  seeds <- reproducible_seeds(consensus.iter, seed)

  # Apply algorithm
  return(
    lapply(
      seq_len(consensus.iter), function(i){
        FUN.ARGS$seed <- seeds[i]
        do.call(what = FUN, args = FUN.ARGS)
      }
    )
  )

}

#' @noRd
# Highest modularity method (legacy R) ----
# Formerly `highest_modularity`
# Updated 18.12.2026
r_highest_modularity <- function(
    FUN, FUN.ARGS,
    consensus.iter, seed = NULL,
    correlation.matrix, # not used
    dimensions
)
{

  # Apply algorithm
  communities <- r_consensus_application(
    FUN = FUN, FUN.ARGS = FUN.ARGS,
    consensus.iter = consensus.iter, seed = seed
  )

  # Obtain modularities -- `x$modularity` already corresponds to whichever
  # `order` was requested at the algorithm level (see `community.consensus`)
  modularities <- nvapply(
    communities, function(x){
      x$modularity[length(x$modularity)]
    }
  )

  # Obtain memberships
  memberships <- t(nvapply(
    communities, function(x){x$membership}, LENGTH = dimensions[2]
  ))

  # Set up return list
  return(
    list(
      selected_solution = memberships[which.max(modularities),],
      memberships = memberships,
      modularities = modularities
    )
  )

}

#' @noRd
# Function to check for binary matrix (legacy R) ----
# Formerly `binary_check`
# Updated 18.12.2026
r_binary_check <- function(b_matrix)
{
  return(all(b_matrix == 0 | b_matrix == 1))
}

#' @noRd
# Iterative method (legacy R) ----
# Formerly `iterative`
# Updated 18.12.2026
r_iterative <- function(
    FUN, FUN.ARGS,
    consensus.iter, seed = NULL,
    correlation.matrix, # not used
    dimensions
)
{

  # Initialize iterations
  iterations <- 1

  # Loop over for consensus
  while(TRUE){

    # Each pass needs its own reproducible seed -- otherwise every pass
    # after the first would repeat the first pass's sub-seeds
    pass_seed <- swiftelse(is.null(seed), NULL, seed + iterations - 1)

    # Apply algorithm
    communities <- r_consensus_application(
      FUN = FUN, FUN.ARGS = FUN.ARGS,
      consensus.iter = consensus.iter, seed = pass_seed
    )

    # Obtain memberships
    memberships <- t(nvapply(
      communities, function(x){x$membership}, LENGTH = dimensions[2]
    ))

    # Initialize consensus matrix
    consensus_matrix <- matrix(
      nrow = dimensions[2], ncol = dimensions[2]
    )

    # Loop over to get proportions
    for(i in seq_len(dimensions[2])){
      for(j in i:dimensions[2]){

        # Fill consensus matrix
        consensus_matrix[i,j] <- consensus_matrix[j,i] <- sum(
          memberships[,i] == memberships[,j],
          na.rm = TRUE
        )

      }
    }

    # Divide by iterations
    consensus_matrix <- consensus_matrix / consensus.iter

    # Threshold values
    consensus_matrix[consensus_matrix < 0.30] <- 0

    # Check for break
    if(r_binary_check(consensus_matrix)){
      break
    }

    # Remove self-loops (every node is always co-assigned with itself)
    diag(consensus_matrix) <- 0

    # Increase iterations
    iterations <- iterations + 1

    # Update network (if continuing) -- `FUN.ARGS[[1]]` is always a plain
    # matrix now, since `FUN` is always our own `louvain`
    FUN.ARGS[[1]] <- consensus_matrix

  }

  # Set up return list
  return(
    list(
      selected_solution = memberships[1,],
      iterations = iterations
    )
  )

}

#' @noRd
# Lowest TEFI method (legacy R) ----
# Formerly `lowest_tefi`
# Updated 18.12.2026
r_lowest_tefi <- function(
    FUN, FUN.ARGS,
    consensus.iter, seed = NULL,
    correlation.matrix, # used in function
    dimensions
)
{

  # Apply algorithm
  communities <- r_consensus_application(
    FUN = FUN, FUN.ARGS = FUN.ARGS,
    consensus.iter = consensus.iter, seed = seed
  )

  # Obtain memberships
  memberships <- t(nvapply(
    communities, function(x){x$membership}, LENGTH = dimensions[2]
  ))

  # Prepare a data frame
  unique_table <- unique(memberships, MARGIN = 1)

  # Get dimensions
  dimensions <- dim(unique_table)

  # Apply TEFI over non-duplicated memberships
  tefis <- nvapply(
    seq_len(dimensions[1]), function(i){
      tefi(
        correlation.matrix,
        unique_table[i,,drop = TRUE] # drop to vector
      )$VN.Entropy.Fit
    }
  )

  # Set up return list
  return(
    list(
      selected_solution = unique_table[which.min(tefis),],
      memberships = memberships,
      tefis = tefis,
      # Unique memberships alongside their frequencies (same rows, in the
      # same order, as `unique_table`, so `tefis` corresponds to each row)
      proportion_table = count_table(memberships, proportion = TRUE)
    )
  )

}

#' @noRd
# Most Common method (legacy R) ----
# Formerly `most_common`
# Updated 18.12.2026
r_most_common <- function(
    FUN, FUN.ARGS,
    consensus.iter, seed = NULL,
    correlation.matrix, # not used
    dimensions
)
{

  # Apply algorithm
  communities <- r_consensus_application(
    FUN = FUN, FUN.ARGS = FUN.ARGS,
    consensus.iter = consensus.iter, seed = seed
  )

  # Obtain memberships
  memberships <- t(nvapply(
    communities, function(x){x$membership}, LENGTH = dimensions[2]
  ))

  # Prepare a data frame
  proportion_table <- count_table(memberships, proportion = TRUE)

  # Set up return list
  return(
    list(
      selected_solution = proportion_table[
        which.max(proportion_table$Value), seq_len(dimensions[2])
      ],
      memberships = memberships,
      proportion_table = proportion_table
    )
  )

}

#' @noRd
# Pairwise Resolution Iteration via Subgraph Modularity (legacy R) ----
# Formerly `community.prism` (R/community.prism.R); superseded by `r_prism` (src/prism.c)
# Updated 18.12.2026
r_community.prism <- function(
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

  # 'seed' errors
  if(!is.null(seed)){
    length_error(seed, 1, "community.prism")
    typeof_error(seed, "numeric", "community.prism")
    range_error(seed, c(0, Inf), "community.prism")
  }

  # Check for {igraph} network
  if(is(network, "igraph")){
    network <- igraph2matrix(network)
  }

  # Use network matrix
  network <- abs(as.matrix(network))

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

  # Check for empty network
  if(all(!include)){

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

  # Update network
  network <- network[include, include]

  # Set algorithm
  algorithm_FUN <- switch(
    algorithm,
    "louvain" = r_community.consensus,
    community.detection
  )

  # Estimate initial memberships
  wc <- algorithm_FUN(network, allow.singleton = TRUE, seed = seed, ...)

  # Set node names
  node_names <- names(wc)

  # Set while loop
  while(TRUE){

    # Set updated and previous memberships
    updated_wc <- previous_wc <- wc

    # Number of clusters
    n_clusters <- unique_length(wc)
    seq_clusters <- seq_len(n_clusters)

    # Initialize gain
    gain <- -Inf

    # Store results
    gain_matrix <- matrix(0, nrow = n_clusters, ncol = n_clusters)

    # Store results
    store <- lapply(seq_clusters, function(x){
      vector("list", n_clusters)
    })

    # Set indices
    indices <- lapply(seq_clusters, function(i){
      which(wc == seq_clusters[i])
    })

    # Loop over target
    for(i in seq_clusters){

      # Loop over comparator
      for(j in seq_clusters){

        # Set index of pairwise clusters
        index <- swiftelse(i != j, c(indices[[i]], indices[[j]]), indices[[i]])

        # Set subgraph and membership
        subgraph <- network[index, index]

        # Check for whether the network is a matrix
        if(!is.matrix(subgraph)){
          break
        }

        # Estimate subgraph membership
        subgraph_wc <- algorithm_FUN(
          subgraph, allow.singleton = TRUE, seed = seed, ...
        )

        # Compute modularity gain
        gain <- modularity(subgraph, subgraph_wc) - modularity(subgraph, wc[index])

        # Check for any gain
        if(is.na(gain) || (gain < 1e-08)){
          break
        }

        # Update gain matrix
        gain_matrix[i,j] <- gain

        # Store memberships
        store[[i]][[j]] <- reindex_memberships(subgraph_wc[node_names[indices[[i]]]])

      }

    }

    # Check for consistent gains
    expand_index <- which(rowSums(gain_matrix > 0) == n_clusters)

    # Check for no expansion
    if(length(expand_index) == 0){
      break
    }

    # Loop over to expand
    for(index in expand_index){

      # Obtain clusters
      expansion <- count_table(do.call(rbind, store[[index]]))
      ordered <- expansion[order(expansion$Value, decreasing = TRUE),]

      # Maximum counts
      max_counts <- ordered$Value == max(ordered$Value)

      # Check for ties
      if(sum(max_counts) > 1){

        # Obtain solutions
        solutions <- ordered[max_counts, -dim(ordered)[2]]

        # Obtain modularity from solutions
        wc_index <- na.omit(wc == index)
        Qs <- apply(solutions, 1, modularity, network = network[wc_index, wc_index])

        # Use highest modularity gain
        new_wc <- solutions[which.max(Qs),]

      }else{

        # Use most common
        new_wc <- ordered[1, -dim(expansion)[2]]

      }

      # Update memberships
      updated_wc[names(new_wc)] <- as.numeric(n_clusters + new_wc)
      updated_wc <- reindex_memberships(updated_wc)
      n_clusters <- unique_length(updated_wc)

    }

    # Check that there was an update
    if(all(updated_wc == previous_wc)){
      break
    }

    # Update memberships
    wc <- updated_wc

  }

  # Check singleton behavior
  if(!allow.singleton){

    # Determine whether there are any singleton communities
    membership_frequency <- fast_table(wc)

    # Singletons
    singletons <- membership_frequency == 1

    # Check for frequencies equal to one
    if(any(singletons)){

      # Identify communities
      singleton_communities <- as.numeric(
        names(membership_frequency)[singletons]
      )

      # Set values to NA
      wc[wc %in% singleton_communities] <- NA

    }

    # Reindex memberships
    wc <- reindex_memberships(wc)

  }

  # Set memberships
  final_wc[include] <- wc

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

