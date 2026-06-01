#' Overlap of confidence intervals
#'
#' @description
#' `interval_overlap` returns the overlap of confidence intervals constructed from original and synthetic data,
#' as described (for example) in \doi{10.1111/rssa.12358}. Intervals are constructed from t distributions
#' in case of numeric data, and with the Clopper–Pearson method for binomial intervals in case of categorical data.
#'
#' @param orig A vector containing original data.
#' @param synth A vector containing synthetic data, of the same type as `orig`.
#' @param cat The category to consider to construct binomial intervals in case of categorical data.
#' @param conf.level The desired level of confidence for the confidence intervals.
#'
#' @return The computed overlap.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling with replacement
#' synth <- iris[sample(1:nrow(orig), nrow(orig), replace = TRUE), ]
#'
#' interval_overlap(orig$Sepal.Width, synth$Sepal.Width)
#'
#' @export
interval_overlap <- function(orig, synth, cat=NULL, conf.level=0.95) {
  if(is.numeric(orig) && is.numeric(synth)) {
    IC_orig <- stats::t.test(orig, conf.level = conf.level)$conf.int
    IC_synth <- stats::t.test(synth, conf.level = conf.level)$conf.int
  }
  else if(is.factor(orig) && is.factor(synth)) {
    if(is.null(cat)) cat <- names(table(orig))[1]
    IC_orig <- stats::binom.test(x = sum(orig == cat, na.rm = TRUE), n = sum(!is.na(orig)), conf.level = conf.level)$conf.int
    IC_synth <- stats::binom.test(x = sum(synth == cat, na.rm = TRUE), n = sum(!is.na(synth)), conf.level = conf.level)$conf.int
  }
  else {
    stop("Cannot construct intervals: vectors are not of the same type.")
  }
  l_o <- IC_orig[1] # Same notation as in https://doi.org/10.1111/rssa.12358.
  l_s <- IC_synth[1]
  u_o <- IC_orig[2]
  u_s <- IC_synth[2]
  IO <- 0.5*((min(u_o, u_s)-max(l_o, l_s))/(u_o-l_o)+(min(u_o, u_s)-max(l_o, l_s))/(u_s-l_s))
  return(IO)
}



#' Estimated Hellinger distance
#'
#' @description
#' `hellinger_distance` returns an estimate of the Hellinger distance between original and synthetic data,
#' as suggested (for example) in \doi{10.1109/ACCESS.2022.3144765}. Missing values in the input vectors are ignored.
#'
#' @param orig A vector containing original data.
#' @param synth A vector containing synthetic data, of the same type as `orig`.
#'
#' @return The estimated Hellinger distance.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling with replacement
#' synth <- iris[sample(1:nrow(orig), nrow(orig), replace = TRUE), ]
#'
#' hellinger_distance(orig$Species, synth$Species)
#'
#' @export
hellinger_distance <- function(orig, synth) {
  orig <- stats::na.omit(orig)
  synth <- stats::na.omit(synth)

  if(is.numeric(orig) && is.numeric(synth) && !is.integer(orig) && !is.integer(synth)) {
    dx <- stats::density(orig, bw = "SJ")
    dy <- stats::density(synth, bw = "SJ")

    fx <- stats::approxfun(dx$x, dx$y, yleft = 0, yright = 0)
    fy <- stats::approxfun(dy$x, dy$y, yleft = 0, yright = 0)

    lower <- min(dx$x, dy$x)
    upper <- max(dx$x, dy$x)

    res <- sqrt(stats::integrate(function(z) (sqrt(fx(z)) - sqrt(fy(z)))^2, lower = lower, upper = upper)$value / 2)

    return(res)
  }
  else if(typeof(orig) == typeof(synth)) {
    orig <- as.factor(orig)
    synth <- as.factor(synth)
    categories <- union(levels(orig), levels(synth))
    sum_res <- 0
    for(cat in categories) {
      p_i <- sum(orig == cat)/length(orig) # Same notation as in https://doi.org/10.1109/ACCESS.2022.3144765.
      q_i <- sum(synth == cat)/length(synth)
      sum_res <- sum_res + (sqrt(p_i)-sqrt(q_i))^2
    }
    return(sqrt(sum_res)/sqrt(2))
  }
  else stop("Cannot calculate distance: vectors are not of the same type.")
}



#' Mean Hellinger distance
#'
#' @description
#' `mean_hellinger` returns the mean estimated Hellinger distance across all variables of original and synthetic datasets. This is close to \doi{10.1093/jamia/ocaa249}, but using the mean instead of the median.
#'
#' @seealso [opencesp::hellinger_distance()]
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#'
#' @return The average estimated Hellinger distance.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling with replacement
#' synth <- iris[sample(1:nrow(orig), nrow(orig), replace = TRUE), ]
#'
#' mean_hellinger(orig, synth)
#'
#' @export
mean_hellinger <- function(orig, synth) {
  return(mean(unlist(Map(hellinger_distance, orig, synth))))
}



#' Pairwise correlation difference
#'
#' @description
#' `PCD_num` returns the pairwise correlation difference, as defined in \doi{10.1186/s12874-020-00977-1}.
#' The metric is computed on subsets of the input dataframes represented by all their numeric variables.
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#'
#' @return The pairwise correlation difference.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling with replacement
#' synth <- iris[sample(1:nrow(orig), nrow(orig), replace = TRUE), ]
#'
#' PCD_num(orig, synth)
#'
#' @export
PCD_num <- function(orig, synth) {
  colnames(synth) <- colnames(orig)
  orig_num <- orig[, sapply(orig, is.numeric), drop = FALSE]
  synth_num <- synth[, sapply(synth, is.numeric), drop = FALSE]

  c_cols_orig <- which(apply(orig_num, 2, stats::var) == 0)
  c_cols_synth <- which(apply(synth_num, 2, stats::var) == 0)
  c_cols <- c(c_cols_orig, c_cols_synth)
  if(length(c_cols) > 0) {
    orig_num <- orig_num[, -c_cols, drop = FALSE]
    synth_num <- synth_num[, -c_cols, drop = FALSE]
  }

  mat_orig <- stats::cor(orig_num, method="pearson", use="pairwise.complete.obs")
  mat_synth <- stats::cor(synth_num, method="pearson", use="pairwise.complete.obs")
  return(norm(mat_orig - mat_synth, type="F"))
}



#' Cramer's V matrix
#'
#' @description
#' `cramers_mat` returns the matrix of Cramer's V computed between each pair of variables
#' in a dataframe.
#'
#' @param df A dataframe.
#'
#' @return The Cramer's V matrix.
#'
#' @noRd
cramers_mat <- function(df) {
  df <- df[, sapply(df, is.factor), drop = FALSE]
  mat <- matrix(NA, ncol = ncol(df), nrow = ncol(df), dimnames = list(names(df), names(df)))
  for (i in 1:ncol(df)) {
    for (j in 1:ncol(df)) {
      z <- table(df[[i]], df[[j]])
      e <- outer(rowSums(z), colSums(z)) / sum(z)
      statistic <- sum((z - e)^2 / e)
      mat[i, j] <- sqrt(statistic / (sum(z) * (min(nlevels(df[[i]]), nlevels(df[[j]])) - 1)))
    }
  }
  return(mat)
}



#' Pairwise correlation difference adapted for categorical data
#'
#' @description
#' `PCD_cat` returns a metric adapted from the pairwise correlation difference suggested in
#' \doi{10.1186/s12874-020-00977-1}. Contrary to the original proposal, the matrices
#' from which the Frobenius norm is returned contain Cramer's V rather than Pearson
#' correlation coefficients. Consequently, the metric is suitable to nominal data, and is computed
#' on subsets of the input dataframes represented by all their categorical variables.
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#'
#' @return The adapted pairwise correlation difference.
#'
#' @examples
#' data(iris)
#'
#' # categorize numeric variables for the example
#' iris[] <- lapply(iris, function(x) if(is.numeric(x)) cut(x, 2) else x)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling with replacement
#' synth <- iris[sample(1:nrow(orig), nrow(orig), replace = TRUE), ]
#'
#' PCD_cat(orig, synth)
#'
#' @export
PCD_cat <- function(orig, synth) {
  mat_orig <- cramers_mat(orig)
  mat_synth <- cramers_mat(synth)
  return(norm(mat_orig-mat_synth, type="F"))
}



#' Propensity score mean-squared error
#'
#' @description
#' `pMSE` returns the propensity score mean-squared error obtained from an original and synthetic
#' dataset. For each variable, numeric values in the synthetic data are replaced with the nearest value
#' in the original data. This prevents tree-based classifiers (used to estimate the propensity scores) to
#' produce undesirable splits based only on the marginal distributions.
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#' @param method One of `"cart"`, `"gbm"` and `"glm"`. Specifies the method to be used to estimate the propensity scores.
#' @param formula A formula, used to specify the covariates and interaction terms to be used to estimate the propensity scores. The dependent variable is named `"syn"`.
#' @param ... Additional arguments to be passed to the function used to estimate the propensity scores.
#'
#' @return The metric value.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' pMSE(orig, synth, method = "glm")
#'
#' @export
pMSE <- function(orig, synth, method = c("cart","gbm","glm"), formula = syn ~ ., ...) {
  method <- match.arg(method)

  nearest <- function(x, tab) tab[which.min(abs(tab - x))]

  ids_num <- which(sapply(orig, is.numeric))

  synth[, ids_num] <- lapply(ids_num, function(i)
    sapply(synth[, i], function(x) nearest(x, orig[, i]))
  )

  colnames(orig)[colnames(orig) == "syn"] <- "syn_0"
  colnames(synth)[colnames(synth) == "syn"] <- "syn_0"
  orig$syn <- 0
  synth$syn <- 1

  bound <- rbind(orig, synth)
  if(method == "cart") {
    fit <- rpart::rpart(formula, data = bound, method = "class", ...)
    score <- stats::predict(fit, bound, type = "prob")[, 2]
  }
  else if(method == "gbm") {
    fit <- gbm::gbm(formula, data = bound, ...)
    score <- stats::predict(fit, bound, type = "response")
  }
  else {
    fit <- stats::glm(formula, data = bound, family = stats::binomial)
    score <- stats::predict(fit, bound, type = "response")
  }
  return(mean((score - nrow(synth) / nrow(bound))^2, na.rm = TRUE))
}



#' Heuristics for the complexity parameter of tree-based estimation of propensity scores
#'
#' @description
#' `pMSE_cp` returns the mean complexity parameter obtained by tuning decision trees (with [rpart::rpart()]) to estimate propensity scores
#' from a list of synthetic dataframes. Typically, this would be used to choose the complexity parameter for computing pMSE values.
#'
#' @param orig A dataframe containing original data.
#' @param synth_l A list of dataframes containing synthetic data, each with the same variables as `orig`.
#' @param xval Number of cross-validations to perform.
#' @param ... Additional arguments to be passed to the [rpart::rpart()] function.
#'
#' @return The mean complexity value.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' cp <- pMSE_cp(orig, list(synth))
#'
#' pMSE(orig, synth, method = "cart", cp = cp)
#'
#' @export
pMSE_cp <- function(orig, synth_l, xval = 25, ...) {
  target <- ".pmse_syn"
  all_names <- unique(c(names(orig), unlist(lapply(synth_l, names))))

  while (target %in% all_names) {
    target <- paste0(target, "_")
  }

  orig[[target]] <- factor(0, levels = c(0, 1))

  cp_vec <- sapply(synth_l, function(synth) {
    synth[[target]] <- factor(1, levels = c(0, 1))
    bound <- rbind(orig, synth)
    fit <- rpart::rpart(stats::as.formula(paste(target, "~ .")), data = bound, method = "class", xval = xval, ...)
    fit$cptable[which.min(fit$cptable[,"xerror"]),"CP"]
  })

  return(mean(cp_vec))
}



#' Cross-classification/regression metric
#'
#' @description
#' `CCRM` is an internal function intended to facilitate the calculation of cross-classification metrics,
#' as described in \doi{10.1186/s12874-020-00977-1}, and analogous regression metrics. For these calculations,
#' `df1` is split into two parts of equal length, one for the training of CARTs and one to validate the predictions.
#'
#' @param df1 A dataframe.
#' @param df2 A dataframe with the same variables as `df1`.
#' @param mode Either `"class"` or `"reg"`.
#' @param invert A boolean.
#'
#' @return The obtained metric.
#'
#' @noRd
CCRM <- function(df1, df2, mode=c("class", "reg"), invert=FALSE) {
  mode <- match.arg(mode)
  sep_point <- nrow(df1) %/% 2
  df1_train <- df1[1:sep_point, ]
  df1_test <- df1[(sep_point + 1):nrow(df1), ]
  res <- c()
  names_iter <- if(mode=="class") names(df1)[sapply(df1, is.factor)] else names(df1)[sapply(df1, is.numeric)]
  for(var in names_iter) {
    rpart_method <- if(mode=="class") "class" else "anova"
    tree <- rpart::rpart(stats::as.formula(paste(var, "~ .")), data=df1_train, method=rpart_method)
    if(mode=="class") {
        predict_df1 <- stats::predict(tree, df1_test, type="class")
        predict_df2 <- stats::predict(tree, df2, type="class")
        perf_df1 <- mean(predict_df1 == df1_test[[var]])
        perf_df2 <- mean(predict_df2 == df2[[var]])
    }
    else {
        predict_df1 <- stats::predict(tree, df1_test, type="vector")
        predict_df2 <- stats::predict(tree, df2, type="vector")
        perf_df1 <- mean((predict_df1 - df1_test[[var]])^2)
        perf_df2 <- mean((predict_df2 - df2[[var]])^2)
    }
    if(!invert) res <- append(perf_df1/perf_df2, res)
    else res <- append(perf_df2/perf_df1, res)
  }
  return(mean(res))
}



#' Cross-classification metric in the real-synthetic order
#'
#' @description
#' `CCM_RS` returns the CrCl-RS metric, as described in \doi{10.1186/s12874-020-00977-1}.
#' This metric is calculated as the average, over categorical variables, of the ratio of the classification accuracy
#' on the original hold-out data to the classification accuracy on the synthetic data. The classifiers used are CARTs.
#' The training and hold-out sets respectively correspond to the first and second half of the original data.
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#'
#' @return The CrCl-RS metric.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' CCM_RS(orig, synth)
#'
#' @export
CCM_RS <- function(orig, synth) {
    return(CCRM(orig, synth))
}



#' Cross-classification metric in the synthetic-real order
#'
#' @description
#' `CCM_SR` returns the CrCl-SR metric, as described in \doi{10.1186/s12874-020-00977-1}.
#'
#' @seealso [opencesp::CCM_RS()]
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#'
#' @return The CrCl-SR metric.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' CCM_SR(orig, synth)
#'
#' @export
CCM_SR <- function(orig, synth) {
    return(CCRM(synth, orig, invert=TRUE))
}



#' Cross-regression metric in the real-synthetic order
#'
#' @description
#' `CRM_RS` returns a cross-regression metric, adapted from the CrCl-RS metric described
#' in \doi{10.1186/s12874-020-00977-1}. This metric is calculated as the average, over numeric variables,
#' of the ratio between the mean squared prediction error obtained on the original hold-out data and the mean
#' squared prediction error obtained on the synthetic data. Regressions are
#' performed using CART. The training and hold-out sets respectively correspond to the first and second
#' half of the original data.
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#'
#' @return The cross-regression metric.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' CRM_RS(orig, synth)
#'
#' @export
CRM_RS <- function(orig, synth) {
    return(CCRM(orig, synth, mode="reg"))
}



#' Cross-regression metric in the synthetic-real order
#'
#' @description
#' `CRM_SR` returns a cross-regression metric, adapted from the CrCl-SR metric described
#' in \doi{10.1186/s12874-020-00977-1}.
#'
#' @seealso [opencesp::CRM_RS()]
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#'
#' @return The cross-regression metric.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' CRM_SR(orig, synth)
#'
#' @export
CRM_SR <- function(orig, synth) {
    return(CCRM(orig, synth, mode="reg", invert=TRUE))
}



#' Log-cluster metric
#'
#' @description
#' `LCM` returns a log-cluster metric, as described in \doi{10.1186/s12874-020-00977-1}.
#' This metric is based on cluster analysis as proposed initially in \doi{10.29012/jpc.v1i1.568}.
#' Here we perform cluster analysis based on Gower's distance to account for mixed data types (see for example
#' \doi{10.48550/arXiv.2101.02481}.
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#' @param n_clusters The number of clusters to use.
#'
#' @return The log-cluster metric.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' LCM(orig, synth, 3)
#'
#' @export
LCM <- function(orig, synth, n_clusters) {
    df <- rbind(orig, synth)
    d_dist <- cluster::daisy(df, metric = "gower")
    hc <- stats::hclust(d_dist, method = "complete")
    clusters <- stats::cutree(hc, k=n_clusters)
    df <- cbind(df, cluster=as.factor(clusters))
    orig_cl <- utils::head(df, nrow(orig))
    synth_cl <- utils::tail(df, nrow(synth))
    c_sum <- 0
    N_O <- nrow(orig) # Same notation as in https://doi.org/10.29012/jpc.v1i1.568.
    N_M <- nrow(synth)
    c <- N_O / (N_O + N_M)
    for(i in 1:n_clusters) {
        n_jo <- sum(orig_cl$cluster == i)
        n_j <- sum(df$cluster == i)
        if(n_j > 0) c_sum <- c_sum + (n_jo/n_j - c)^2
    }
    return(log(c_sum/n_clusters))
}



#' Empirical Cumulative Distribution Function
#'
#' @description
#' `ECDF` returns the empirical CDF obtained from a numeric dataframe.
#'
#' @param df A dataframe containing only numeric columns, with no missing values.
#'
#' @return A function representing the empirical CDF, which takes numeric vectors of length `ncol(df)`.
#'
#' @noRd
ECDF <- function(df) {
  df <- as.matrix(df)

  function(vec) {
    vec <- as.numeric(unlist(vec, use.names = FALSE))
    mean(rowSums(df <= matrix(vec, nrow = nrow(df), ncol = ncol(df), byrow = TRUE)) == ncol(df))
  }
}



#' Average squared differences between empirical distributions
#'
#' @description
#' `ASDED` returns an empirical distributions-based metric, as proposed in \doi{10.29012/jpc.v1i1.568}
#' (see equation 5 in this paper).
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#'
#' @return The ASDED metric.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' ASDED(orig, synth)
#'
#' @export
ASDED <- function(orig, synth) {
  replace_factor_var <- function(df) {
    cbind(
      df[ , sapply(df, Negate(is.factor)), drop = FALSE],
      stats::model.matrix(~ . - 1, data = df[ , sapply(df, is.factor), drop = FALSE])
    )
  }

  if(!all(sapply(orig, is.numeric))) {
    orig_num <- replace_factor_var(orig)
    synth_num <- replace_factor_var(synth)
  }
  else {
    orig_num <- orig
    synth_num <- synth
  }
  ecdf_orig <- ECDF(orig_num)
  ecdf_synth <- ECDF(synth_num)
  merged <- rbind(orig_num, synth_num)
  sum <-0
  for(i in 1:nrow(merged)) {
      sum <- sum + (ecdf_orig(merged[i,])-ecdf_synth(merged[i,]))^2
  }
  return(sum/nrow(merged))
}
