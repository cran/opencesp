#' Controls for PGB fits
#'
#' @description
#' `pgb_control` encapsulates the hyperparameters to be used for fitting PGB models.
#'
#' @param ntrees An integer, the maximum number of trees to use.
#' @param early_stopping_rounds An integer, the maximum number of iterations allowed without improvement of the validation error.
#' @param maxdepth An integer, the maximum depth of the trees.
#' @param minbucket An integer, the minimum number of training observations in each leaf of the trees.
#' @param eta A positive number, the learning rate of the procedure.
#' @param subsample A number between 0 and 1, the proportion of training observations to sample at each iteration.
#' @param maxbin An integer, the maximum number of discrete bins to bucket continuous features. In the current implementation, this is also
#' the number of observations sampled at each iteration to perform the line search.
#'
#' @return A list with the options.
#'
#' @examples
#' data(iris)
#'
#' controls <- pgb_control(ntrees = 1) # to fit a one-tree PGB model
#'
#' # the following two lines are equivalent
#' fit <- do.call(pgb_cvh, c(list(formula = Sepal.Width ~ ., data = iris), controls))
#' fit <- pgb_cvh(Sepal.Width ~ ., data = iris, ntrees = 1)
#'
#' @export
pgb_control <- function(ntrees = 10000, early_stopping_rounds = 100, maxdepth = 4, minbucket = 5, eta = 0.02, subsample = 0.5, maxbin = 256) {
  return(as.list(environment()))
}



check_formula <- function(formula, data) {
  feat_names <- attr(stats::terms(formula, data = data), "term.labels")
  lab_name <- all.vars(formula)[1]
  all_names <- c(lab_name, feat_names)
  if(!all(all_names %in% colnames(data))) stop("Formula does not match the provided data.")

  return(list(feat_names = feat_names, lab_name = lab_name, all_names = all_names))
}



pgb_build_matrix <- function(data, feat_names) {
  d <- length(feat_names)

  X <- matrix(NA_real_, nrow(data), d)
  types <- integer(d)
  n_levels <- integer(d)

  for (j in seq_len(d)) {
    v <- data[[feat_names[j]]]

    if (is.factor(v) && !is.ordered(v)) {
      X[, j] <- as.double(as.integer(v))
      types[j] <- 1L
      n_levels[j] <- length(levels(v))
    }
    else {
      X[, j] <- as.double(v)
      types[j] <- 0L
      n_levels[j] <- 0L
    }
  }

  colnames(X) <- feat_names
  list(X = X, types = types, n_levels = n_levels)
}



#' Parallel gradient boosting
#'
#' @description
#' `pgb` fits a PGB model.
#'
#' @param formula A formula, with a response but no interaction terms.
#' @param data A dataframe, the training data.
#' @param pvalid A number between 0 and 1, the proportion of observations that are sampled to form a validation set for early stopping.
#' @param valid_data A dataframe (with the same structure as the training data) used as a validation set for early stopping.
#' @param M An integer, the number of target quantiles.
#' @param ... Additional arguments passed to [opencesp::pgb_control()].
#'
#' @details Note that if `valid_data` is provided, then `pvalid` must be 0.
#'
#' @return An object of class `"pgb"`.
#'
#' @examples
#' data(iris)
#'
#' train_data <- iris[1:100, ]
#' valid_data <- iris[101:nrow(iris), ]
#'
#' # train with a specified validation set
#' fit <- pgb(Sepal.Width ~ ., data = train_data, valid_data = valid_data, pvalid = 0)
#'
#' # randomly select 20% of observations to form a validation set
#' fit <- pgb(Sepal.Width ~ ., data = iris, pvalid = 0.2)
#'
#' # train without early stopping
#' fit <- pgb(Sepal.Width ~ ., data = iris, pvalid = 0, ntrees = 50)
#'
#' @export
pgb <- function(formula, data, pvalid = 0.2, valid_data = NULL, M = 50, ...) {
  control <- pgb_control(...)
  ntrees <- control$ntrees
  early_stopping_rounds <- control$early_stopping_rounds
  maxdepth <- control$maxdepth
  minbucket <- control$minbucket
  eta <- control$eta
  subsample <- control$subsample
  maxbin <- control$maxbin

  formula_info <- check_formula(formula, data)
  feat_names <- formula_info$feat_names
  lab_name <- formula_info$lab_name

  if(length(feat_names) < maxdepth) maxdepth <- length(feat_names)

  hasValid <- TRUE
  if(!is.null(valid_data) && pvalid > 0) stop("Cannot use both a validation dataset and pvalid.")
  if(is.null(valid_data) && pvalid == 0) hasValid <- FALSE

  data <- data[which(!is.na(data[, lab_name])), ]

  if(hasValid) {
    if(!is.null(valid_data)) valid_data <- valid_data[which(!is.na(valid_data[, lab_name])), ]
    else {
      nvalid <- round(pvalid * nrow(data))
      valid_ids <- sample(1:nrow(data), nvalid)
      valid_data <- data[valid_ids, ]
      data <- data[-valid_ids, ]
    }
  }

  if(nrow(data) < 2) stop("Not enough training data.")

  mm_train <- pgb_build_matrix(data, feat_names)
  X_train <- .Call("C_data_matrix", mm_train$X, mm_train$types, mm_train$n_levels, PACKAGE = "opencesp")

  if(hasValid) {
    mm_valid <- pgb_build_matrix(valid_data, feat_names)
    X_valid <- .Call("C_data_matrix", mm_valid$X, mm_train$types, mm_train$n_levels, PACKAGE = "opencesp")
    y_valid <- as.double(valid_data[, lab_name])
  }
  else {
    X_valid <- .Call("C_data_matrix", NULL, mm_train$types, mm_train$n_levels, PACKAGE = "opencesp")
    y_valid <- numeric(0)
  }

  params <- .Call("C_pgb_params", M, ntrees, early_stopping_rounds, maxdepth, minbucket, eta, subsample, maxbin, PACKAGE = "opencesp")

  fit <- .Call(
    "C_pgb_fit",
    X_train,
    X_valid,
    as.double(data[, lab_name]),
    y_valid,
    params,
    PACKAGE = "opencesp"
  )

  fit$feat_names <- feat_names
  fit$lab_name <- lab_name
  class(fit) <- "pgb"

  fit$h <- 0

  if(ncol(fit$loss) == ntrees && hasValid) warning("Training stopped too early. Consider increasing ntrees.")

  fit
}



#' Predict method for PGB models
#'
#' @description
#' `predict.pgb` predicts quantile values from a trained PGB model.
#'
#' @param object An object of class `"pgb"`.
#' @param newdata A dataframe, structured like the training data (with or without the response variable).
#' @param project A boolean, whether to correct for quantile crossings with an isotonic regression.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return A matrix of predictions, where each line corresponds to an observation and each column to a quantile level.
#'
#' @examples
#' data(iris)
#'
#' fit <- pgb_cvh(Sepal.Width ~ Petal.Length, data = iris)
#'
#' preds <- predict(fit, iris)
#'
#' plot(iris$Petal.Length, iris$Sepal.Width)
#'
#' matlines(iris$Petal.Length[order(iris$Petal.Length)],
#'          preds[order(iris$Petal.Length), ], type = "l", lty = 1)
#'
#' @export
predict.pgb <- function(object, newdata, project = TRUE, ...) {
  mm <- pgb_build_matrix(newdata, object$feat_names)
  res <- .Call("C_pgb_predict", object$model_ptr, mm$X, PACKAGE = "opencesp")
  if(project) res <- t(apply(res, 1, function(r) stats::isoreg(object$targets, r)$yf))
  res
}


#' Parallel gradient boosting with cross-validation
#'
#' @description
#' `pgb_cvh` fits a PGB model, with its hyperparameters determined by cross-validation
#'
#' @param formula A formula, with a response but no interaction terms.
#' @param data A dataframe, the training data.
#' @param nfolds An integer, the number of folds for the cross-validation procedure.
#' @param select_h One of `"none"`, `"cv"`, or `"greedy"`. If `"cv"`, the smoothing bandwidth is also determined, by cross-validation.
#' If `"greedy"`, an heuristic is used where the number of iterations is determined by cross-validation, and the optimal smoothing
#' bandwidth is determined for this number of iterations. If `"none"`, the bandwidth is not determined.
#' @param ... Additional arguments to [opencesp::pgb()].
#'
#' @return An object of class `"pgb"`.
#'
#' @examples
#' data(iris)
#'
#' fit <- pgb_cvh(Sepal.Width ~ ., data = iris)
#'
#' @export
pgb_cvh <- function(formula, data, nfolds = 5, select_h = c("greedy", "cv", "none"), ...) {
  select_h <- match.arg(select_h)

  formula_info <- check_formula(formula, data)
  feat_names <- formula_info$feat_names
  lab_name <- formula_info$lab_name

  ellipsis <- list(...)
  if(is.null(ellipsis$M)) ellipsis$M <- max(20, 2 * sqrt(nrow(data)))

  ellipsis <- utils::modifyList(pgb_control(), ellipsis)
  if(length(feat_names) < ellipsis$maxdepth) ellipsis$maxdepth <- length(feat_names)

  data <- data[which(!is.na(data[, lab_name])), ]

  fold_id <- sample(rep_len(seq_len(nfolds), nrow(data)))

  params <- .Call("C_pgb_params", ellipsis$M, ellipsis$ntrees, ellipsis$early_stopping_rounds, ellipsis$maxdepth, ellipsis$minbucket, ellipsis$eta, ellipsis$subsample, ellipsis$maxbin, PACKAGE = "opencesp")

  mm <- pgb_build_matrix(data, feat_names)
  X <- .Call("C_data_matrix", mm$X, mm$types, mm$n_levels, PACKAGE = "opencesp")

  laplace_bw_loocv <- function(x) {
    scale <- stats::sd(x)

    h_range <- c(scale / length(x), scale)

    d <- abs(outer(x, x, "-"))
    diag(d) <- Inf

    cv_neg <- function(log_h) {
      h <- exp(log_h)
      s <- rowSums(0.5 * exp(-d / h))
      f_loo <- s / ((length(x) - 1) * h)
      -sum(log(f_loo))
    }

    opt <- stats::optimize(cv_neg, interval = log(h_range))
    exp(opt$minimum)
  }

  if(select_h %in% c("cv", "greedy")) {
    lower <- laplace_bw_loocv(data[, lab_name])
    upper <- stats::sd(data[, lab_name])
  }
  else {
    lower <- 0
    upper <- 0
  }

  select_h_code <- match(select_h, c("none", "cv", "greedy"))

  cvh <- .Call(
    "C_pgb_best_iter",
    X,
    as.double(data[, lab_name]),
    fold_id,
    params,
    select_h_code,
    lower,
    upper,
    PACKAGE = "opencesp"
  )

  ellipsis$ntrees <- cvh$ntrees
  ellipsis$pvalid <- 0
  ellipsis$valid_data <- NULL

  fit <- do.call(pgb, c(list(formula = formula, data = data), ellipsis))
  fit$h <- cvh$h

  fit
}



#' Piecewise-constant conditional densities from PGB models
#'
#' @description
#' `predict_cde_pgb_raw` predicts histogram-like conditional densities (i.e. with no smoothing performed) from a trained PGB model.
#'
#' @param object An object of class `"pgb"`.
#' @param newdata A dataframe, structured like the training data (with or without the response variable).
#' @param y_grid A vector of increasing numeric variables, the grid on which the densities will be evaluated.
#'
#' @return A matrix of predictions, where each line corresponds to an observation and each column to a density value on the provided grid.
#'
#' @examples
#' data(iris)
#'
#' fit <- pgb_cvh(Sepal.Width ~ Sepal.Length, data = iris, select_h = "none")
#'
#' y_grid <- seq(from = min(iris$Sepal.Width), to = max(iris$Sepal.Width), length.out = 200)
#' ids_x <- c(25, 80, 125)
#'
#' cde <- predict_cde_pgb_raw(fit, iris[ids_x, ], y_grid = y_grid)
#'
#' x0 <- iris[ids_x, "Sepal.Length"]
#' s <- diff(range(iris$Sepal.Length)) / 8 / max(cde)
#'
#' plot(iris$Sepal.Length, iris$Sepal.Width, xlab = "Sepal.Length", ylab = "Sepal.Width")
#' for(i in seq_len(nrow(cde))) lines(x0[i] + s * cde[i, ], y_grid, lwd = 2)
#'
#' @export
predict_cde_pgb_raw <- function(object, newdata, y_grid) {
  predict_mat <- predict.pgb(object, newdata)
  out <- matrix(0, nrow(predict_mat), length(y_grid))

  for(m in 1:(ncol(predict_mat) - 1)) {
    nz <- predict_mat[, m + 1] > predict_mat[, m]
    for(j in seq_along(y_grid)) {
      if(any(nz)) {
        out[nz, j] <- out[nz, j] + (object$targets[m + 1] - object$targets[m]) /
          (predict_mat[nz, m + 1] - predict_mat[nz, m]) *
          (y_grid[j] >= predict_mat[nz, m] & y_grid[j] <= predict_mat[nz, m + 1])
      }
      if(any(!nz)) out[!nz & y_grid[j] == predict_mat[, m], j] <- Inf
    }
  }

  out / (object$targets[length(object$targets)] - object$targets[1])
}



#' Predict conditional densities from PGB models
#'
#' @description
#' `predict_cde_pgb` predicts smooth conditional densities from a trained PGB model.
#'
#' @param object An object of class `"pgb"`.
#' @param newdata A dataframe, structured like the training data (with or without the response variable).
#' @param y_grid A vector of increasing numeric variables, the grid on which the densities will be evaluated.
#'
#' @return A matrix of predictions, where each line corresponds to an observation and each column to a density value on the provided grid.
#'
#' @examples
#' data(iris)
#'
#' fit <- pgb_cvh(Sepal.Width ~ Sepal.Length, data = iris)
#'
#' y_grid <- seq(from = min(iris$Sepal.Width), to = max(iris$Sepal.Width), length.out = 200)
#' ids_x <- c(25, 80, 125)
#'
#' cde <- predict_cde_pgb(fit, iris[ids_x, ], y_grid = y_grid)
#'
#' x0 <- iris[ids_x, "Sepal.Length"]
#' s <- diff(range(iris$Sepal.Length)) / 8 / max(cde)
#'
#' plot(iris$Sepal.Length, iris$Sepal.Width, xlab = "Sepal.Length", ylab = "Sepal.Width")
#' for(i in seq_len(nrow(cde))) lines(x0[i] + s * cde[i, ], y_grid, lwd = 2)
#'
#' @export
predict_cde_pgb <- function(object, newdata, y_grid) {
  predict_mat <- predict.pgb(object, newdata)
  .Call("predict_cde_pgb_cpp", predict_mat, object$targets, y_grid, object$h, PACKAGE = "opencesp")
}
