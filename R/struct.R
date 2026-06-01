#' Dependency order in a data set
#'
#' @description
#' `dep_order` returns the dependency order of variables determined by hierarchical clustering.
#'
#' @param df A dataframe.
#' @param blocks A numeric vector containing indices of independent variable blocks.
#' @param score_func A custom scoring function, taking exactly two parameters: `x` (a dataframe, or `NULL`) and `y` (a vector of the same size as `x`), and returning a numeric value.
#' If `x` is null, the function must return a marginal score, else a conditional score (of `y` given `x`).
#' @param bf_first A boolean. If `TRUE`, the algorithm will try each variable as the first variable in the order and keeps the best-scoring result (in each block).
#' @param n_bf An integer, the number of clusters left unmerged by the hierarchical clustering procedure, and reordered by exhaustive search (in each block of `blocks`).
#' @param n_cores An integer, the number of CPU cores to use.
#'
#' @return A numeric vector representing the order of dependency.
#'
#' @examples
#' data(iris)
#'
#' iris <- iris[sapply(iris, is.numeric)]
#'
#' score_lin <- function(x, y) {
#'   if(is.null(x)) resids <- y-mean(y)
#'   else {
#'     df <- cbind.data.frame(y, x)
#'     fit <- lm(y ~ ., data = df)
#'     resids <- fit$residuals
#'   }
#'   sd_hat <- sd(resids)
#'   return(sum(dnorm(resids, sd = sd_hat, log = TRUE)))
#' }
#'
#' dep_order(iris, score_func = score_lin)
#'
#' @export
dep_order <- function(df, blocks = rep(1, ncol(df)), score_func, bf_first = TRUE, n_bf = 1, n_cores = 1) {
  res <- rep(NA, length(blocks))
  shift <- 0

  for(cl in 1:max(blocks)) {
    blocks_indices <- which(blocks == cl)
    if(length(blocks_indices) == 1) res[(shift + 1):(shift + length(blocks_indices))] <- blocks_indices
    else {
      reduced_df <- df[, blocks_indices, drop = FALSE]

      if(!bf_first) best <- hclust_fit_order(reduced_df, score_func = score_func, n_bf = n_bf, n_cores = n_cores)$order
      else {
        scores <- numeric(ncol(reduced_df))
        orders <- list()
        for(j in 1:ncol(reduced_df)) {
          ord <- hclust_fit_order(reduced_df, score_func = score_func, priority = c(j), n_bf = n_bf, n_cores = n_cores)$order
          orders[[length(orders) + 1]] <- ord
          scores[j] <- get_fit_score(reduced_df, ord, score_func)
        }
        best <- orders[[which.max(scores)]]
      }

      res[(shift+1):(shift+length(best))] <- blocks_indices[best]

    }
    shift <- shift + length(blocks_indices)
  }


  return(res)
}



get_fit_score <- function(df, order, score_func, base_score = NULL, base_l = 0) {
  df <- df[, order, drop = FALSE]
  colnames(df) <- paste0("x", seq_len(ncol(df)))

  scores <- if(base_l == 0) numeric(ncol(df) - 1) else numeric(ncol(df) - base_l)

  if(length(scores) > 0) {
    start <- ifelse(base_l == 0, 2, base_l + 1)
    curr <- 1

    for(i in start:ncol(df)) {
      dep <- df[, i]
      scores[curr] <- score_func(df[, 1:(i-1), drop = FALSE], dep)
      curr <- curr + 1
    }
  }

  x_mean <- function(x) {
    sum(x) / ncol(df)
  }

  if(is.null(base_score)) {
    first_score <- score_func(NULL, df[, 1])
    return(x_mean(c(first_score, scores)))
  }
  else return(x_mean(c(base_score * base_l, scores)))
}



hc <- function(start_func, per_func, score_func, n_per = 100, n_starts = 1, n_cores = 1) {
  process <- function(n) {
    glob_val <- NULL
    for(i in 1:n) {
      val <- start_func()
      score <- score_func(val)
      for(j in 1:n_per) {
        new_val <- per_func(val)
        new_score <- score_func(new_val)
        if(new_score > score) {
          val <- new_val
          score <- new_score
        }
      }
      if(is.null(glob_val) || score_func(val) > score_func(glob_val)) glob_val <- val
    }
    return(list(val = glob_val, score = score_func(glob_val)))
  }

  if(n_cores > 1) {
    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    parallel::clusterSetRNGStream(cl)

    parallel::clusterExport(
      cl,
      varlist = c("process", "start_func", "per_func", "score_func", "n_per"),
      envir = environment()
    )

    lists <- parallel::parLapply(cl, get_chunks(n_starts, n_cores), process)

    return(lists[[which.max(vapply(lists, function(x) x$score, numeric(1)))]])
  }
  else return(process(n_starts))
}



hclust_base <- function(df, sim_func, n_bf = 1, sym = FALSE, n_cores = 1) {
  colnames(df) <-seq_len(ncol(df))

  merge_history <- matrix(0, ncol = 2, nrow = 0)
  clust_ids <- -seq_len(ncol(df))
  current_clust <- 0

  cl_set <- list()
  for(i in 1:ncol(df)) {
    cl_set[[i]] <- df[, i, drop = FALSE]
  }

  cl <- NULL
  if(n_cores > 1) {
    compute_sim <- function(k) {
      i <- ids[k, 1]
      j <- ids[k, 2]
      if(!sym || i < j) sim_func(cl_set[[i]], cl_set[[j]]) else -Inf
    }

    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
  }

  while(length(cl_set) > n_bf) {
    sim_mat <- matrix(-Inf, nrow = length(cl_set), ncol = length(cl_set))

    ids <- expand.grid(1:length(cl_set), 1:length(cl_set))
    ids <- ids[ids$Var1 != ids$Var2, ]

    if(n_cores > 1) {
      parallel::clusterExport(
        cl,
        varlist = c("compute_sim", "ids", "cl_set", "sym", "sim_func"),
        envir = environment()
      )

      sims <- parallel::parLapply(cl, seq_len(nrow(ids)), function(k) {
        i <- ids[k, 1]
        j <- ids[k, 2]
        if(!sym || i < j) sim_func(cl_set[[i]], cl_set[[j]])
        else -Inf
      })
    }
    else {
      sims <- lapply(seq_len(nrow(ids)), function(k) {
        i <- ids[k, 1]
        j <- ids[k, 2]
        if(!sym || i < j) sim_func(cl_set[[i]], cl_set[[j]])
        else -Inf
      })
    }

    for(k in 1:nrow(ids)) {
      i <- ids[k, 1]
      j <- ids[k, 2]
      sim_mat[i, j] <- sims[[k]]
    }

    if(all(sim_mat == -Inf)) break

    idx <- which(sim_mat == max(sim_mat), arr.ind = TRUE)[1, ]

    current_clust <- current_clust + 1
    merge_history <- rbind(merge_history, clust_ids[idx])

    new_cl <- cbind(cl_set[[idx[1]]], cl_set[[idx[2]]])
    cl_set <- cl_set[-c(idx[1], idx[2])]
    cl_set[[length(cl_set) + 1]] <- new_cl

    clust_ids <- c(clust_ids[-c(idx[1], idx[2])], current_clust)
  }

  hc_obj <- list(merge = merge_history, order = as.numeric(colnames(cl_set[[1]])), height = seq_len(nrow(merge_history)))
  class(hc_obj) <- "hclust"

  return(list(merge_history = merge_history, clusters = cl_set, clusters_ids = clust_ids, hc_obj = hc_obj))
}



hclust_fit_order <- function(df, score_func, priority = NULL, n_bf = 1, n_cores = 1) {
  force(df)
  force(score_func)

  fs_cache <- fastmap::fastmap()
  colnames(df) <- seq_len(ncol(df))

  get_sim <- function(cl1, cl2) {
    cl_all <- c(colnames(cl1), colnames(cl2))
    key <- paste(cl_all, collapse = "_")

    if(fs_cache$has(key)) return(fs_cache$get(key))
    else {
      largest <- NULL
      largest_l <- 0

      for(i in (length(cl_all)-1):1) {
        ckey <- paste(cl_all[1:i], collapse = "_")
        if(fs_cache$has(ckey)) {
          largest_l <- i
          largest <- fs_cache$get(ckey)
          break
        }
      }

      fs <- get_fit_score(cbind(cl1, cl2), 1:(ncol(cl1) + ncol(cl2)), score_func, base_score = largest, base_l = largest_l)

      fs_cache$set(key, fs)
      return(fs)
    }
  }

  order_hc_result <- function(res_hc, sim_func) {
    if(length(res_hc$clusters) == 1) {
      order <- as.numeric(colnames(res_hc$clusters[[1]]))
      res_hc$hc_obj$order <- order
      return(list(hc_obj = res_hc$hc_obj, order = order))
    }

    all_perms <- permutations(n = length(res_hc$clusters), r = length(res_hc$clusters))
    all_perms <- split(all_perms, seq(nrow(all_perms)))

    get_sim_perm <- function(cls, perm) {
      curr_cl <- cls[[perm[1]]]

      for(i in 2:length(perm)) {
        score <- sim_func(curr_cl, cls[[perm[i]]])
        curr_cl <- cbind(curr_cl, cls[[perm[i]]])
      }

      score
    }

    if(n_cores > 1) {
      cl <- parallel::makeCluster(n_cores)
      on.exit(parallel::stopCluster(cl), add = TRUE)

      parallel::clusterExport(
        cl,
        varlist = c("get_sim_perm"),
        envir = environment()
      )

      res_bf <- unlist(parallel::parLapply(cl, all_perms, function(perm) {
        get_sim_perm(res_hc$clusters, perm)
      }), use.names = FALSE)
    }
    else {
      res_bf <- sapply(all_perms, function(perm) {
        get_sim_perm(res_hc$clusters, perm)
      })
    }

    best_perm <- all_perms[[which.max(res_bf)]]
    order <- numeric(sum(sapply(res_hc$clusters, ncol)))
    thr <- 0

    for(id in best_perm) {
      len <- ncol(res_hc$clusters[[id]])
      order[(1:len) + thr] <- as.numeric(colnames(res_hc$clusters[[id]]))
      thr <- thr + len
    }

    old_merge <- res_hc$hc_obj$merge
    m0 <- nrow(old_merge)
    clust_ids <- res_hc$clusters_ids
    new_merge <- matrix(0, ncol = 2, nrow = length(best_perm) - 1)

    for(i in seq_len(nrow(new_merge))) {
      m0 <- m0 + 1
      new_merge[i, ] <- c(clust_ids[best_perm[i]], clust_ids[best_perm[i + 1]])
      clust_ids[best_perm[i + 1]] <- m0
    }

    res_hc$hc_obj$merge <- rbind(old_merge, new_merge)
    res_hc$hc_obj$height <- seq_len(nrow(res_hc$hc_obj$merge))
    res_hc$hc_obj$order <- order

    list(hc_obj = res_hc$hc_obj, order = order)
  }

  if(is.null(priority) || length(priority) == 0) res_hc <- hclust_base(df, get_sim, n_bf = n_bf, sym = FALSE, n_cores = n_cores)
  else {
    priority <- unique(priority)
    first_hc <- hclust_base(df[, priority, drop = FALSE], get_sim, n_bf = 1, sym = FALSE, n_cores = n_cores)
    first_part <- priority[as.numeric(colnames(first_hc$clusters[[1]]))]
    remaining <- setdiff(seq_len(ncol(df)), priority)

    if(length(remaining) == 0) return(list(hc_obj = NULL, order = first_part))

    get_sim_priority <- function(cl1, cl2) {
      colnames(cl1) <- remaining[as.numeric(colnames(cl1))]
      colnames(cl2) <- remaining[as.numeric(colnames(cl2))]
      get_sim(cbind(df[, first_part, drop = FALSE], cl1), cl2)
    }

    rest_hc <- hclust_base(df[, remaining, drop = FALSE], get_sim_priority, n_bf = min(n_bf, length(remaining)), sym = FALSE, n_cores = n_cores)
    rest_order <- order_hc_result(rest_hc, get_sim_priority)$order
    second_part <- remaining[rest_order]

    return(list(hc_obj = NULL, order = c(first_part, second_part)))
  }

  return(order_hc_result(res_hc, get_sim))
}



#' Independent blocks of variables
#'
#' @description
#' `ind_blocks` finds approximately independent blocks of variables in a dataset by hierarchical clustering.
#'
#' @param df A dataframe.
#' @param crit One of `"dim"` or `"n.int"`. This specifies the interpretation of the parameter `max_size`.
#' @param max_size The maximum size of the blocks returned. If `crit = "dim"`, the size is in terms of the number of variables in each block. If `crit = "n.int"`, the size
#' takes into account the number of modalities of categorical variables.
#' @param n_cores An integer, the number of CPU cores to use.
#'
#' @return An integer vector representing membership of each variable to the found blocks.
#'
#' @examples
#' data(iris)
#'
#' iris <- iris[sapply(iris, is.numeric)]
#'
#' blocks <- ind_blocks(iris, max_size = 2)
#'
#' score_lin <- function(x, y) {
#'   if(is.null(x)) resids <- y-mean(y)
#'   else {
#'     df <- cbind.data.frame(y, x)
#'     fit <- lm(y ~ ., data = df)
#'     resids <- fit$residuals
#'   }
#'   sd_hat <- sd(resids)
#'   return(sum(dnorm(resids, sd = sd_hat, log = TRUE)))
#' }
#'
#' dep_order(iris, score_func = score_lin, blocks = blocks)
#'
#' @export
ind_blocks <- function(df, crit = c("dim", "n.int"), max_size = ncol(df)/2, n_cores = 1) {
  crit <- match.arg(crit)
  if(!crit %in% c("dim", "n.int")) stop("crit must be either \"dim\" or \"n.int\" ")

  const_cols <- which(sapply(df, function(x) length(unique(x)) == 1))
  df_init <- df
  if(length(const_cols) > 0) df <- df[, -const_cols, drop = FALSE]

  h_cache <- fastmap::fastmap()

  get_h <- function(cl) {
    key <- paste(colnames(cl), collapse = "_")
    if (h_cache$has(key)) return(h_cache$get(key))
    num_mat <- as.matrix(cl[, sapply(cl, is.numeric), drop = FALSE])
    qual_mat <- as.matrix(cl[, sapply(cl, function(x) is.factor(x) || is.character(x)), drop = FALSE])

    if(ncol(qual_mat) == 0) Z <- PCAmixdata::recod(num_mat, NULL, rename.level = TRUE)$Z
    else if(ncol(num_mat) == 0) Z <- PCAmixdata::recod(NULL, qual_mat, rename.level = TRUE)$Z
    else Z <- PCAmixdata::recod(num_mat, qual_mat, rename.level = TRUE)$Z

    e <- svd(Z/sqrt(nrow(Z)))
    h_cache$set(key, e$d[1])
    return(e$d[1])
  }

  get_sim <- function(cl1, cl2) {
    if(crit == "dim" && ncol(cl1) + ncol(cl2) > max_size) return(-Inf)
    else if(crit == "n.int") {
      bound <- cbind(cl1, cl2)
      if(sum(sapply(bound, is.factor)) == 0) n.int <- 0
      else {
        n_lvls <- sapply(bound[sapply(bound, is.factor)], nlevels)
        n.int <- sum(n_lvls)^2 - sum(sapply(n_lvls, function(x) x^2))
      }
      if(n.int > max_size) return(-Inf)
    }
    return(get_h(cbind(cl1, cl2)) - get_h(cl1) - get_h(cl2))
  }

  res_hc <- hclust_base(df, get_sim, sym = TRUE, n_cores = n_cores)

  cvec <- numeric(ncol(df))

  for (i in seq_along(res_hc$clusters)) {
    cvec[as.numeric(colnames(res_hc$clusters[[i]]))] <- i
  }

  cvec_init <- numeric(ncol(df_init))
  cvec_init[const_cols] <- (1:length(const_cols))+max(cvec)
  cvec_init[cvec_init == 0] <- cvec

  return(cvec_init)
}
