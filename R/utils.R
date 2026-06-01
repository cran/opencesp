#' Random-forest imputation
#'
#' @description
#' `impute_rf` imputes missing values in a dataframe using the random-forest method from `mice`.
#'
#' @param df A dataframe.
#' @param ... Additional arguments passed to [mice::mice()].
#'
#' @return A dataframe with imputed values.
#'
#' @examples
#' data(airquality)
#'
#' colSums(is.na(airquality))
#'
#' airquality <- impute_rf(airquality)
#'
#' colSums(is.na(airquality))
#'
#' @export
impute_rf <- function(df, ...) {
  if(anyNA(df)) {
    orig_names <- colnames(df) # Allows using numbers as column names
    colnames(df) <- paste0("Var.", colnames(df))
    args <- list(...)
    args <- utils::modifyList(
      list(method = "rf", rfPackage = "randomForest", printFlag = FALSE),
      args
    )
    imputed <- do.call(mice::mice, c(list(data = df), args))
    res <- mice::complete(imputed)
    colnames(res) <- orig_names
    return(res)
  }
  else {
    message("Nothing to impute.")
    return(df)
  }
}



#' Partition an integer into nearly equal parts
#'
#' @description
#' `get_chunks` partitions an integer `n` into `m` nearly equal parts such that
#' the sum of these parts is exactly `n`.
#'
#' @param n An integer, the total quantity to be divided.
#' @param m An integer, the number of parts to divide `n` into.
#'
#' @return A numeric vector of length `m` containing the resulting parts.
#'
#' @noRd
get_chunks <- function(n, m) {
  base_part <- n %/% m
  remainder <- n %% m
  parts <- rep(base_part, m)
  if(remainder > 0) {
    for (i in 1:remainder) {
      parts[i] <- parts[i] + 1
    }
  }
  return(parts)
}



#' Precision of numeric variables
#'
#' @description
#' `get_prec` returns the number of decimal places found in a numeric vector.
#'
#' @param vec A numeric vector.
#' @param max A boolean. If `TRUE`, only the maximum precision is returned.
#'
#' @return Either a single integer or an integer vector.
#'
#' @examples
#' data(iris)
#'
#' sapply(iris, get_prec)
#'
#' @export
get_prec <- function(vec, max = TRUE) {
  prec_vec <- sapply(vec, function(x) {
    if (is.na(x)) NA
    else {
      s <- as.character(x)
      if (grepl("\\.", s)) nchar(sub(".*\\.", "", s))
      else 0
    }
  })
  if(max) return(max(prec_vec, na.rm = TRUE))
  else return(prec_vec)
}



#' Round synthetic numeric variables to the precision observed in the original data
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#'
#' @return A dataframe whose numeric columns are rounded with the precision observed in `orig`.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris[sapply(iris, is.numeric)]
#'
#' # synthesis by sampling from a multivariate Gaussian distribution
#' # with parameters estimated from the data
#' synth <- setNames(
#'   as.data.frame(
#'     sweep(
#'       matrix(rnorm(150 * ncol(orig)), 150) %*%
#'       chol(cov(orig) * (nrow(orig) - 1) / nrow(orig)),
#'       2,
#'       colMeans(orig),
#'       "+"
#'     )
#'   ),
#'   names(orig)
#' )
#'
#' sapply(synth, get_prec)
#'
#' synth <- round_synth(orig, synth)
#'
#' sapply(synth, get_prec)
#'
#' @export
round_synth <- function(orig, synth) {
  num_vars <- which(sapply(orig, is.numeric))
  for(j in num_vars) {
    synth[ ,j] <- round(synth[, j], digits = get_prec(orig[, j]))
  }
  return(synth)
}



#' Proportion of integer values
#'
#' @description
#' `get_int_prop` returns the proportion of non-missing values in a numeric vector that are integers.
#'
#' @param vec A numeric vector.
#'
#' @return The proportion of integer values, or `NA` if `vec` contains no non-missing values.
#'
#' @noRd
get_int_prop <- function(vec) {
  vec <- vec[!is.na(vec)]
  if(length(vec) == 0)  return(NA)
  n_int <- sum(vec%%1==0)
  return(n_int / length(vec))
}



#' Sample conditionally on vector length
#'
#' @description
#' `resample` samples from a vector if it contains more than one element, and otherwise returns its only element.
#'
#' @seealso [base::sample()]
#'
#' @param vec A vector.
#' @param ... Additional arguments passed to [base::sample()].
#'
#' @return A sampled value or vector, depending on `...`.
#'
#' @examples
#' vec <- 1:5 # sample and resample coincide when given a vector of length > 1
#'
#' set.seed(1234)
#' sample(vec, 1)
#'
#' set.seed(1234)
#' resample(vec, 1)
#'
#' vec <- c(5) # with vectors of length 1, sample can return values that are not in the vector
#'
#' set.seed(1234)
#' sample(vec, 1) # sample(c(5), 1) is equivalent to sample(1:5, 1)
#'
#' set.seed(1234)
#' resample(vec, 1) # no problem with resample
#'
#' @export
resample <- function(vec, ...) {
  vec[sample.int(length(vec), ...)]
}



#' Discretize numeric variables with histogram breaks
#'
#' @description
#' `disc_hist` discretizes the numeric variables of a dataframe using histogram-like breakpoints obtained with [pretty()].
#'
#' @param df A dataframe.
#'
#' @return A list with the following elements:
#' \describe{
#'   \item{df}{The discretized dataframe.}
#'   \item{cutp}{A list of cut points, one element per numeric variable.}
#' }
#'
#' @noRd
disc_hist <- function(df) {
  ids_cat <- which(sapply(df, is.factor))
  ids_num <- which(sapply(df, is.numeric))
  if(length(ids_num) == 0) {
    warning("The dataframe has no numeric column. No discretization was performed.")
    return(list(df = df, cutp = NULL))
  }

  df_num <- df[, ids_num, drop = FALSE]

  cutp_l <- lapply(1:ncol(df_num), function(j) {
    x <- stats::na.omit(df_num[[j]])
    if(length(x) <= 1 || min(x) == max(x)) return("All")
    brks <- pretty(x, n = grDevices::nclass.Sturges(x))
    brks <- unique(brks[brks > min(x) & brks < max(x)])
    if(length(brks) == 0) "All" else brks
  })

  df_bin <- disc_cutp(df, cutp_l)

  return(list(df = df_bin, cutp = cutp_l))
}



#' Discretize numeric variables with equal-frequency bins
#'
#' @description
#' `disc_eqfreq` discretizes the numeric variables of a dataframe into approximately equal-frequency bins.
#'
#' @param df A dataframe.
#' @param n An integer, the desired number of bins.
#'
#' @return A list with the following elements:
#' \describe{
#'   \item{df}{The discretized dataframe.}
#'   \item{cutp}{A list of cut points, one element per numeric variable.}
#' }
#'
#' @noRd
disc_eqfreq <- function(df, n) {
  ids_cat <- which(sapply(df, is.factor))
  ids_num <- which(sapply(df, is.numeric))
  if(length(ids_num) == 0) {
    warning("The dataframe has no numeric column. No discretization was performed.")
    return(list(df = df, cutp = NULL))
  }

  df_num <- df[, ids_num, drop = FALSE]

  cutp_l <- lapply(1:ncol(df_num), function(j) {
    x <- df_num[, j]
    x2 <- x[is.finite(x)]
    if(n > length(unique(x2))) n <- length(unique(x2))
    if(n == length(unique(x2))) {
      s <- sort(unique(x2))
      d <- diff(s)
      cutp <- unique(c(
          s[1] - mean(d) / 2,
          s[-length(s)] + d / 2,
          s[length(s)] + mean(d) / 2
        ))
      }
    else cutp <- unique(unname(stats::quantile(x2, probs = seq(0, 1, 1 / n))))
    cutp[2:(length(cutp)-1)]
  })

  df_bin <- disc_cutp(df, cutp_l)

  return(list(df = df_bin, cutp = cutp_l))
}



#' Extended cut function
#'
#' @description
#' `cut_extended` cuts a numeric vector into intervals defined by cut points, while also handling the special value `"All"`.
#'
#' @param x A numeric vector.
#' @param cutp Either a numeric vector of cut points or the character value `"All"`.
#'
#' @return A factor representing the discretized version of `x`.
#'
#' @noRd
cut_extended <- function(x, cutp) {
  if(is.character(cutp) && length(cutp) == 1 && cutp == "All") return(rep(1, length(x)))
  factor_x <- sapply(x, function(num_val) {
    if(is.na(num_val)) return(NA)
    if(num_val <= cutp[1]) return(1)
    else if(num_val > cutp[length(cutp)]) return(length(cutp)+1)
    else if(length(cutp) >= 2) {
      for(j in 1:(length(cutp)-1)) {
        if(num_val > cutp[j] && num_val <= cutp[j+1]) return(j+1)
      }
    }
  })
  return(factor(factor_x, levels = 1:(length(cutp)+1)))
}



#' Discretize a dataframe from cut points
#'
#' @description
#' `disc_cutp` discretizes the numeric variables of a dataframe using a provided list of cut points.
#'
#' @param df A dataframe.
#' @param cutp A list of cut points, one element per numeric variable.
#'
#' @return A discretized dataframe.
#'
#' @noRd
disc_cutp <- function(df, cutp) {
  ids_cat <- which(sapply(df, is.factor))
  ids_num <- which(sapply(df, is.numeric))
  if(length(ids_num) == 0) {
    warning("The dataframe has no numeric column.")
    return(df)
  }
  df_num <- df[, ids_num, drop = FALSE]
  df_disc <- df_num
  for (j in 1:ncol(df_num)){
    x <- df_num[ ,j]
    cuts <- cutp[[j]]
    df_disc[, j] <- cut_extended(x, cuts)
  }
  df[, ids_num] <- df_disc
  return(df)
}



#' Distance matrix
#'
#' @description
#' `dist_mat` computes pairwise distances within or between datasets.
#'
#' @param orig A dataframe.
#' @param synth Either `NULL`, a dataframe, or a list of dataframes.
#' @param method One of `"auto"`, `"euclidean"` or `"gower"`.
#'
#' @return A distance matrix, or a list of distance matrices.
#'
#' @noRd
dist_mat <- function(orig, synth = NULL, method = c("auto", "euclidean", "gower")) {
  euclid_mat <- function(x, y = NULL) {
    x <- as.matrix(x)
    if(is.null(y)) return(as.matrix(stats::dist(x, method = "euclidean")))
    y <- as.matrix(y)
    d2 <- outer(rowSums(x^2), rowSums(y^2), "+") - 2 * tcrossprod(x, y)
    d2[d2 < 0] <- 0
    sqrt(d2)
  }

  gower_mat <- function(x, y = NULL, rngs) {
    if(is.null(y)) y <- x

    num <- matrix(0, nrow(x), nrow(y))
    den <- matrix(0, nrow(x), nrow(y))

    for(j in seq_along(x)) {
      if(is.logical(x[[j]])) {
        dd <- abs(outer(x[[j]], y[[j]], "-"))
        delta <- matrix(1, length(x[[j]]), length(y[[j]]))
        delta[outer(x[[j]] == FALSE, y[[j]] == FALSE, FUN = "&")] <- 0
        delta[outer(is.na(x[[j]]), is.na(y[[j]]), FUN = "|")] <- 0
      }
      else if(is.character(x[[j]]) || (is.factor(x[[j]]) && !is.ordered(x[[j]]))) {
        dd <- 1 - outer(x[[j]], y[[j]], FUN = "==")
        delta <- matrix(1, length(x[[j]]), length(y[[j]]))
        delta[outer(is.na(x[[j]]), is.na(y[[j]]), FUN = "|")] <- 0
      }
      else if(is.ordered(x[[j]])) {
        xnum <- as.numeric(x[[j]])
        ynum <- as.numeric(y[[j]])
        if(is.null(rngs[[j]]) || is.na(rngs[[j]])) rngs[[j]] <- max(xnum, ynum, na.rm = TRUE) - 1
        if(rngs[[j]] == 0) dd <- matrix(0, length(xnum), length(ynum))
        else {
          zx <- (xnum - 1) / rngs[[j]]
          zy <- (ynum - 1) / rngs[[j]]
          dd <- abs(outer(zx, zy, "-")) / (max(zx, zy, na.rm = TRUE) - min(zx, zy, na.rm = TRUE))
        }
        delta <- matrix(1, length(xnum), length(ynum))
        delta[outer(is.na(xnum), is.na(ynum), FUN = "|")] <- 0
      }
      else {
        if(is.null(rngs[[j]]) || is.na(rngs[[j]])) rngs[[j]] <- max(x[[j]], y[[j]], na.rm = TRUE) - min(x[[j]], y[[j]], na.rm = TRUE)
        if(rngs[[j]] == 0) dd <- matrix(0, length(x[[j]]), length(y[[j]]))
        else dd <- abs(outer(x[[j]], y[[j]], "-")) / rngs[[j]]
        dd[dd > 1] <- 1
        delta <- matrix(1, length(x[[j]]), length(y[[j]]))
        delta[outer(is.na(x[[j]]), is.na(y[[j]]), FUN = "|")] <- 0
      }

      n <- dd * delta
      n[is.na(n)] <- 0
      num <- num + n

      delta[is.na(delta)] <- 0
      den <- den + delta
    }

    out <- num / den
    out
  }

  dist_calc <- function(data.x, data.y = NULL, rngs) {
    if(method == "gower") return(gower_mat(data.x, data.y, rngs = rngs))
    data.x <- scale(data.x, center = FALSE, scale = rngs)
    if(!is.null(data.y)) data.y <- scale(data.y, center = FALSE, scale = rngs)

    euclid_mat(data.x, data.y)
  }

  method <- match.arg(method)
  if(method == "auto") method <- ifelse(all(sapply(orig, is.numeric)), "euclidean", "gower")
  if(is.data.frame(synth)) synth <- list(synth)

  if(method == "euclidean") dist_params <- list(rngs = sapply(orig, stats::sd))
  else if(method == "gower") dist_params <- list(rngs = sapply(orig, function(x) {
    if(is.numeric(x)) return(max(x) - min(x))
    else return(NA)
  }))

  ret_val <- NULL

  if(is.null(synth)) ret_val <- do.call(dist_calc, c(list(data.x = orig), dist_params))
  else ret_val <- lapply(synth, function(s) do.call(dist_calc, c(list(data.x = orig, data.y = s), dist_params)))

  if(!is.data.frame(ret_val) && length(ret_val) == 1) ret_val <- ret_val[[1]]

  return(ret_val)
}
