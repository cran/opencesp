#' Univariate correct attribution probability
#'
#' @description
#' `univ_att_prob` computes the univariate correct attribution probability from given parameters, as described in \doi{10.48550/arXiv.2310.06571}.
#'
#' @details
#' When the input dataframe contains only categorical variables, the value returned is the proportion of rows in the dataframe having the same combination of values
#' as the input row. When the input dataframe also contains numeric variables, this value is weighted according to the proximity between these variables in the
#' input row vs. each other row of the dataframe. The weights are given by radii passed as parameters.
#'
#' @param row The target row of the dataframe.
#' @param data A dataframe.
#' @param rad A vector containing radii, one for each numeric variable of the dataframe. The order of the radii must match the order of the variables in the dataframe.
#'
#' @return The computed probability.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' target_row <- orig[1, ]
#'
#' radii <- sapply(Filter(is.numeric, orig), function(x) {
#'   d <- diff(sort(x))
#'   mean(pmin(c(Inf, d), c(d, Inf)))
#' })
#'
#' univ_att_prob(target_row, synth, radii)
#'
#' @export
univ_att_prob <- function(row, data, rad) {
  cat_vars <- sapply(row, function(col) !is.numeric(col))
  cat_vars <- names(row)[cat_vars]
  num_vars <- setdiff(names(row), cat_vars)
  correctness <- numeric(0)
  for(i in 1:nrow(data)) {
    row_2 <- data[i,, drop = FALSE]
    if(any(!mapply(identical, row[cat_vars], row_2[cat_vars]))) {
      correctness[i] <- 0
    }
    else {
      if(length(num_vars) == 0) {
        correctness[i] <- 1
      }
      else {
        num_row_1 <- row[num_vars]
        num_row_2 <- row_2[num_vars]

        na_1 <- is.na(num_row_1)
        na_2 <- is.na(num_row_2)
        num_row_1[na_1 & !na_2] <- num_row_2[na_1 & !na_2]
        num_row_2[!na_1 & na_2] <- num_row_1[!na_1 & na_2]
        num_row_1[na_1 & na_2] <- 0
        num_row_2[na_1 & na_2] <- 0

        result <- sum(pmax(0, -abs(num_row_1 - num_row_2)/rad + 1)/length(num_row_1))
        correctness[i] <- result
      }
    }
  }
  return(mean(correctness))
}



#' Proximity coefficient between rows of a dataframe
#'
#' @description
#' `prox_coef` returns a proximity coefficient between two rows of a given dataframe, according to specified radii.
#'
#' @details
#' When the input dataframe contains only categorical variables, this returns either 0 or 1 depending on the value of these variables in the rows.
#' When the input dataframe also contains numeric variables, this value is weighted according to the proximity between these variables in the
#' input rows. The weights are defined by radii passed as parameters.
#'
#' @param row_1 A row of a dataframe.
#' @param row_2 Another row of the same dataframe.
#' @param rad A vector containing radii, one for each numeric variable of the dataframe. The order of the radii must match the order of the variables in the dataframe.
#'
#' @return The computed probability.
#'
#' @noRd
prox_coef <- function(row_1, row_2, rad) {
  cat_vars <- sapply(row_1, function(col) !is.numeric(col))
  cat_vars <- names(row_1)[cat_vars]
  if(any(!mapply(identical, row_1[cat_vars], row_2[cat_vars]))) {
    return(0)
  }
  num_vars <- setdiff(names(row_1), cat_vars)
  if(length(num_vars) == 0) {
    return(1)
  }
  num_row_1 <- as.numeric(unlist(row_1[num_vars], use.names = FALSE))
  num_row_2 <- as.numeric(unlist(row_2[num_vars], use.names = FALSE))
  na_1 <- is.na(num_row_1)
  na_2 <- is.na(num_row_2)
  num_row_1[na_1 & !na_2] <- num_row_2[na_1 & !na_2]
  num_row_2[!na_1 & na_2] <- num_row_1[!na_1 & na_2]
  num_row_1[na_1 & na_2] <- 0
  num_row_2[na_1 & na_2] <- 0

  result <- mean(pmax(0, 1 - abs(num_row_1 - num_row_2) / rad))
  return(result)
}



#' Generalized Correct Attribution Probability (GCAP)
#'
#' @description
#' `GCAP` returns the GCAP for a given row of a dataframe, as described in \doi{10.48550/arXiv.2310.06571}.
#'
#' @param row A row of a dataframe.
#' @param data The dataframe.
#' @param keys A vector containing the names of the variables of the dataframe to take as keys.
#' @param rad_keys A vector containing radii, one for each numeric key. The order of the radii must match the order of the variables in the dataframe.
#' @param targets A vector containing the names of the variables of the dataframe to take as targets.
#' @param rad_targets A vector containing radii, one for each numeric target. The order of the radii must match the order of the variables in the dataframe.
#'
#' @return The computed probability.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' target_row <- orig[1, ]
#'
#' keys <- colnames(orig)[1:3]
#' targets <- colnames(orig)[4:5]
#'
#' radii_k <- sapply(Filter(is.numeric, orig[, keys]), function(x) {
#'   d <- diff(sort(x))
#'   mean(pmin(c(Inf, d), c(d, Inf)))
#' })
#'
#' radii_t <- sapply(Filter(is.numeric, orig[, targets]), function(x) {
#'   d <- diff(sort(x))
#'   mean(pmin(c(Inf, d), c(d, Inf)))
#' })
#'
#' GCAP(target_row, synth, keys, radii_k, targets, radii_t)
#'
#' @export
GCAP <- function(row, data, keys, rad_keys, targets, rad_targets) {
  cat_vars <- sapply(data, function(col) !is.numeric(col))
  cat_vars <- names(data)[cat_vars]
  cat_keys <- subset(keys, keys %in% cat_vars)

  if(length(cat_keys) == 0) n_corr <- 1
  else {
    n_corr <- sum(apply(data[, cat_keys, drop = FALSE], 1, function(x) {
      all(x == unlist(row[cat_keys]), na.rm = FALSE)
    }), na.rm = TRUE)
  }

  if(n_corr == 0) return(0)

  key_row <- row[keys]
  key_data <- data[, keys, drop = FALSE]
  coefs_keys <- sapply(1:nrow(key_data), function(i) {
    prox_coef(key_data[i, , drop = FALSE], key_row, unlist(rad_keys))
  })
  if(sum(coefs_keys) == 0) return(0)

  target_row <- row[targets]
  target_data <- data[, targets, drop = FALSE]

  coefs_targets <- sapply(1:nrow(target_data), function(i) {
    prox_coef(target_data[i, , drop = FALSE], target_row, unlist(rad_targets))
  })

  return (sum(coefs_keys*coefs_targets)/sum(coefs_keys))
}



#' Statistically unique rows of a dataframe
#'
#' @description
#' `unique_rows` returns the unique rows of dataframe, according to specified keys and radii.
#'
#' @param data The dataframe.
#' @param keys A vector containing the names of the variables of the dataframe to take as keys.
#' @param rad_keys A vector containing radii, one for each numeric key. The order of the radii must match the order of the variables in the dataframe.
#'
#' @return A dataframe composed of unique rows only.
#'
#' @noRd
unique_rows <- function(data, keys, rad_keys) {
  cat_vars <- sapply(data, function(col) !is.numeric(col))
  cat_vars <- names(data)[cat_vars]
  cat_keys <- subset(keys, keys %in% cat_vars)
  num_vars <- setdiff(names(data), cat_vars)
  num_keys <- subset(keys, keys %in% num_vars)

  unique_rows_cat <- data[!duplicated(data[, cat_keys]) & !duplicated(data[, cat_keys], fromLast = TRUE), ]
  dup_rows_cat <- data[(duplicated(data[, cat_keys, drop = FALSE]) | duplicated(data[, cat_keys, drop = FALSE], fromLast = TRUE)), , drop = FALSE]

  unique_rows_all <- data[FALSE, ]

  if(length(num_keys)>0) {
    for(i in 1:nrow(dup_rows_cat)) {
      current_row <- dup_rows_cat[i, , drop = FALSE]
      is_unique <- TRUE
      for(j in 1:nrow(dup_rows_cat)) {
        if(i==j) next
        comp_row <- dup_rows_cat[j, , drop = FALSE]
        if(length(cat_keys) > 0) {
          same_cat_group <- all(vapply(cat_keys, function(k) identical(current_row[[k]], comp_row[[k]]), logical(1)))
          if(!same_cat_group) next
        }
        same_num_group <- all(vapply(seq_along(num_keys), function(id_key) {
          key <- num_keys[id_key]
          radius <- rad_keys[id_key]

          if(is.na(current_row[[key]]) && is.na(comp_row[[key]])) return(TRUE)
          if(is.na(current_row[[key]]) || is.na(comp_row[[key]])) return(TRUE)

          abs(current_row[[key]] - comp_row[[key]]) < radius
        }, logical(1)))

        if(same_num_group) {
          is_unique <- FALSE
          break
        }
      }

      if(is_unique) unique_rows_all <- rbind(unique_rows_all, current_row)
    }
  }
  unique_rows_all <- rbind(unique_rows_all, unique_rows_cat)
  return(unique_rows_all)
}



#' Generalized Targeted Correct Attribution Probability (GTCAP)
#'
#' @description
#' `GTCAP` computes the GTCAP for a synthetic version of a dataframe, as described in \doi{10.48550/arXiv.2310.06571}.
#'
#' @param orig The original dataframe.
#' @param synth The synthetic dataframe.
#' @param keys A vector containing names of variables of the dataframe to take as keys.
#' @param rad_keys A vector containing radii, one for each numeric key. The order of the radii must match the order of the variables in the dataframe.
#' @param targets A vector containing names of variables of the dataframe to take as targets.
#' @param rad_targets A vector containing radii, one for each numeric target. The order of the radii must match the order of the variables in the dataframe.
#' @param n_cores The number of logical processes to use for the computation.
#'
#' @return A list with the following elements:
#'  \describe{
#'    \item{mean}{The standardized mean GCAP for target synthetic rows.}
#'    \item{ind}{A vector containing standardized GCAP values, one for each target synthetic row.}
#'  }
#'
#' @examples
#' data(iris)
#'
#' orig <- iris[1:25, ] # we use only a sample of the data because GTCAP is computationally demanding
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' target_row <- orig[1, ]
#'
#' keys <- colnames(orig)[1:3]
#' targets <- colnames(orig)[4:5]
#'
#' radii_k <- sapply(Filter(is.numeric, orig[, keys]), function(x) {
#'   d <- diff(sort(x))
#'   mean(pmin(c(Inf, d), c(d, Inf)))
#' })
#'
#' radii_t <- sapply(Filter(is.numeric, orig[, targets]), function(x) {
#'   d <- diff(sort(x))
#'   mean(pmin(c(Inf, d), c(d, Inf)))
#' })
#'
#' GTCAP(orig, synth, keys, radii_k, targets, radii_t)$mean
#'
#' @export
GTCAP <- function(orig, synth, keys, rad_keys, targets, rad_targets, n_cores = 1) {
  target_rows <- unique_rows(orig, c(keys, targets), c(rad_keys, rad_targets)) # on considère les uniques à la fois selon les clés et les cibles

  process_rows <- function(id_list) {
    ind_baseline <- numeric(length(id_list))
    ind_CAP_orig <- numeric(length(id_list))
    ind_CAP_synth <- numeric(length(id_list))
    ind_GCAP <- rep(NaN, length(id_list))

    for(pos in seq_along(id_list)) {
      i <- id_list[pos]
      row <- target_rows[i, , drop = FALSE]

      ind_baseline[pos] <- univ_att_prob(row[, targets, drop = FALSE], orig[, targets, drop = FALSE], unlist(rad_targets))
      ind_CAP_synth[pos] <- GCAP(row, synth, keys, unlist(rad_keys), targets, unlist(rad_targets))
      ind_CAP_orig[pos] <- GCAP(row, orig, keys, unlist(rad_keys), targets, unlist(rad_targets))

      if(ind_CAP_orig[pos] - ind_baseline[pos] != 0) {
        if(ind_baseline[pos] > ind_CAP_synth[pos]) ind_GCAP[pos] <- 0
        else if(ind_baseline[pos] > ind_CAP_orig[pos]) ind_GCAP[pos] <- 0
        else if(ind_CAP_synth[pos] > ind_CAP_orig[pos]) ind_GCAP[pos] <- 1
        else ind_GCAP[pos] <- (ind_CAP_synth[pos] - ind_baseline[pos]) / (ind_CAP_orig[pos] - ind_baseline[pos])
      }
    }
    return(list(baseline = ind_baseline, CAP_orig = ind_CAP_orig, CAP_synth = ind_CAP_synth, GCAP = ind_GCAP))
  }

  ids <- seq_len(nrow(target_rows))
  split_id <- split(ids, rep(seq_len(min(n_cores, length(ids))), length.out = length(ids)))

  if(n_cores > 1) {
    force(orig)
    force(synth)
    force(keys)
    force(rad_keys)
    force(targets)
    force(rad_targets)
    force(target_rows)

    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    parallel::clusterExport(
      cl,
      varlist = c(
        "process_rows",
        "orig",
        "synth",
        "keys",
        "rad_keys",
        "targets",
        "rad_targets",
        "target_rows"
      ),
      envir = environment()
    )

    lists <- parallel::parLapply(cl, split_id, process_rows)
  }
  else lists <- lapply(split_id, process_rows)

  ind_baseline <- unlist(lapply(lists, function(lst) lst$baseline))
  ind_CAP_orig <- unlist(lapply(lists, function(lst) lst$CAP_orig))
  ind_CAP_synth <- unlist(lapply(lists, function(lst) lst$CAP_synth))
  ind_GCAP <- unlist(lapply(lists, function(lst) lst$GCAP))

  mean_baseline <- mean(ind_baseline, na.rm=TRUE)
  mean_orig <- mean(ind_CAP_orig, na.rm=TRUE)
  mean_synth <- mean(ind_CAP_synth, na.rm=TRUE)

  res <- list(mean=(mean_synth-mean_baseline)/(mean_orig-mean_baseline), ind=ind_GCAP)
  return(res)
}



#' Adaptive proportion of matches
#'
#' @description
#' `adaptive_matches_prop` returns the proportion of rows in an original dataframe that can be found in a synthetic dataframe.
#'
#' @details
#' Matching is based on Gower's distance and is adaptive: an original row is counted
#' as matched when its nearest synthetic row is closer than its nearest other original row.
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#'
#' @return The proportion.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' synth <- iris[sample(1:nrow(orig), nrow(orig), replace = TRUE), ]
#'
#' adaptive_matches_prop(orig, synth)
#'
#' @export
adaptive_matches_prop <- function(orig, synth) {
  do_orig <- dist_mat(orig, method = "gower")
  diag(do_orig) <- Inf
  min_orig_dists <- apply(do_orig, 1, min)

  do <- dist_mat(orig, synth, method = "gower")
  min_synth_dists <- apply(do, 1, min)

  return(sum(min_synth_dists < min_orig_dists) / length(min_synth_dists))
}



#' Outlier coverage
#'
#' @description
#' `outlier_coverage` returns the outlier coverage, which is originally a privacy metric that compares two marginal distributions. Here its average value
#' across all variables in the original data is returned .
#'
#' @seealso [SDMetrics documentation: OutlierCoverage](https://docs.sdv.dev/sdmetrics/metrics/metrics-in-beta/outliercoverage)
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#'
#' @return The value of the metric.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' outlier_coverage(orig, synth)
#'
#' @export
outlier_coverage <- function(orig, synth) {
  num_cols <- sapply(orig, is.numeric)
  orig <- orig[, num_cols]
  synth <- synth[, num_cols]

  calc_score <- function(orig_vec, synth_vec) {
    Q1 <- stats::quantile(orig_vec, 0.25, na.rm = TRUE)
    Q3 <- stats::quantile(orig_vec, 0.75, na.rm = TRUE)

    lb <- Q1 - 1.5 * (Q3 - Q1)
    rb <- Q3 + 1.5 * (Q3 - Q1)

    real_out <- sum(orig_vec < lb | orig_vec > rb, na.rm = TRUE)
    synth_out <- sum(synth_vec < lb | synth_vec > rb, na.rm = TRUE)

    p_real <- real_out / sum(!is.na(orig_vec))
    p_synth <- synth_out / sum(!is.na(synth_vec))

    return(min(p_synth / p_real, 1))
  }

  scores <- mapply(calc_score, orig, synth, SIMPLIFY = TRUE)
  return(mean(scores, na.rm = TRUE))
}


#' Outlier learning factor
#'
#' @description
#' `outlier_learning_factor` returns the outlier learning factor, a privacy metric which aims at quantifying the tendency of a synthesizer
#' to produce observations that lie in low-density regions of the original data. The metric is defined as the average distance between outliers
#' (as defined by the user) and their nearest synthetic neighbor.
#'
#' @details
#' The distance used is Gower's distance.
#'
#' @param orig A dataframe containing original data.
#' @param outlier_ids A numeric vector containing the indices of the outliers in `orig`.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#'
#' @return The value of the metric.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris[sapply(iris, is.numeric)]
#'
#' # find the 5% most atypical observations by a nearest-neighbor rule
#' D <- as.matrix(dist(orig, method = "euclidean"))
#' score <- apply(D, 1, function(x) sort(x)[2])
#' idx_outliers <- order(score, decreasing = TRUE)[seq_len(ceiling(0.05 * nrow(orig)))]
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' outlier_learning_factor(orig, idx_outliers, synth)
#'
#' @export
outlier_learning_factor <- function(orig, outlier_ids, synth) {
  do_synth <- dist_mat(orig, synth, method = "gower")
  mean(apply(do_synth[outlier_ids, , drop = FALSE], 1, min))
}
