#' Proportion of matches
#'
#' @description
#' `matches_prop` returns the proportion of rows in an original dataframe that can be found in a synthetic dataframe.
#'
#' @details
#' Duplicates within each dataframe are treated as a single record when `method = "exact"`.
#' If `thr = NULL`, the threshold is chosen automatically as the average
#' nearest-neighbour distance between rows of `orig`. It represents the typical
#' spacing between observations in the original data.
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#' @param method One of `"exact"` or `"gower"`.
#' @param thr A numeric threshold used to decide whether two rows match when `method = "gower"`. If `NULL`,
#' the threshold is chosen automatically (see Details).
#'
#' @return The proportion.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling with replacement
#' synth <- iris[sample(1:nrow(orig), nrow(orig), replace = TRUE), ]
#'
#' matches_prop(orig, synth)
#'
#' @export
matches_prop <- function(orig, synth, method = c("exact", "gower"), thr = NULL) {
  method <- match.arg(method)
  if(method == "exact") {
    orig <- unique(orig)
    synth <- unique(synth)
    common <- merge(orig, synth, by = names(orig))
    return(nrow(common) / nrow(orig))
  }
  else {
    if(is.null(thr)) {
      do_orig <- dist_mat(orig, method = method)
      diag(do_orig) <- Inf
      min_orig_dists <- apply(do_orig, 1, min)
      thr <- mean(min_orig_dists)
    }
    do <- dist_mat(orig, synth, method = method)
    min_dists <- apply(do, 1, min)
    return(sum(min_dists < thr) / length(min_dists))
  }
}



#' Distance to the closest record
#'
#' @description
#' `dcr` returns the median distance between each synthetic unit and its nearest original neighbor. This type of metric was notably suggested
#' in \doi{10.14778/3231751.3231757}. Here, Gower's distance is used to account for mixed data types; see, for example, \doi{10.48550/arXiv.2101.02481}.
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#' @param method One of `"auto"`, `"euclidean"` or `"gower"`.
#'
#' @return The median distance.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' dcr(orig, synth)
#'
#' @export
dcr <- function(orig, synth, method = c("auto", "euclidean", "gower")) {
    method <- match.arg(method)
    if(method == "auto") method <- ifelse(all(sapply(orig, is.numeric)), "euclidean", "gower")

    do <- dist_mat(orig, synth, method = method)
    min_dists <- apply(do, 2, min)
    return(stats::median(min_dists))
}



#' Membership F1 metric
#'
#' @description
#' `cor_F1` returns a corrected F1 membership disclosure metric, as described in
#' \doi{10.1093/jamiaopen/ooac083}.
#'
#' @param orig_train A subset of the original dataframe to use for training.
#' @param orig_ho The hold-out subset of the original dataframe, with the same variables as `orig_train`.
#' @param synth A dataframe containing data synthesized from `orig_train`, with the same variables as `orig_train` and `orig_ho`.
#' @param m The desired number of records in the attack dataset.
#' @param t_prop The desired proportion of records in the attack dataset originating from `orig_train`.
#' @param h The Hamming distance threshold to use.
#' @param N The size of the source population from which original data originate.
#'
#' @return The membership disclosure metric, or `NA` if the F1 score is undefined.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#' ids_train <- sample(1:nrow(orig), round(nrow(orig) * 0.8))
#' orig_train <- orig[ids_train, ]
#' orig_ho <- orig[-ids_train, ]
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig_train, function(x) {
#'                           x[sample(length(x), nrow(orig_train), replace = TRUE)]
#'                        }))
#'
#' cor_F1(orig_train, orig_ho, synth, m = 20, h = 2, N = 1000)
#'
#' @export
cor_F1 <- function(orig_train, orig_ho, synth, m, h, N, t_prop = nrow(orig_train) / N) {
  D <- rbind(
    orig_train[sample.int(nrow(orig_train), as.integer(m * t_prop)), , drop = FALSE],
    orig_ho[sample.int(nrow(orig_ho), as.integer(m * (1 - t_prop))), , drop = FALSE]
  )
  normalise <- function(data) {
    as.data.frame(lapply(data, function(x) {
      x <- as.character(x)
      x[!is.na(x) & x == "NA"] <- "\\NA"
      x[is.na(x)] <- "NA"
      x
    }), stringsAsFactors = FALSE)
  }
  synth_mat <- as.matrix(normalise(synth))
  D_mat <- as.matrix(normalise(D))

  get_min <- function(y) {
    y <- as.character(y)
    dists <- rowSums(synth_mat != matrix(y, nrow = nrow(synth_mat), ncol = length(y), byrow = TRUE))
    min(dists)
  }
  min_ham <- apply(D_mat, 1, get_min)
  match_list <- ifelse(min_ham <= h, 1, 0)
  n_matched <- sum(match_list)
  vp <- sum(match_list[1:as.integer(m * t_prop)])
  precision <- vp/n_matched
  recall <- vp/as.integer(m * t_prop)
  F_val <- 2*precision*recall/(precision+recall)
  n <- nrow(orig_train)
  F_max <- 2 * (n / N) / (1 + n / N)
  if(F_max == 1) return(NA_real_)
  (F_val-F_max)/(1-F_max)
}
