#' ts-AUC
#'
#' @description
#' `tsAUC` computes the AUC and associated p value from a two-sample test according to \doi{10.1145/3411408.3411422}.
#'
#' @param orig A dataframe containing original data.
#' @param synth A dataframe containing synthetic data, with the same variables as `orig`.
#' @param ntreeTry An integer, the number of trees used at the tuning step.
#' @param ntree An integer, the number of trees used at the training step.
#' @param ... options to be given to [randomForest::randomForest()].
#'
#' @return A list with the following elements:
#' \describe{
#'   \item{auc}{The estimated area under the ROC curve.}
#'   \item{p.value}{The p value associated with a one-sided Wilcoxon test.}
#' }
#'
#' @examples
#' data(iris)
#'
#' orig <- iris
#'
#' # simple synthesis by sampling from the product of the marginal distributions
#' synth <- as.data.frame(lapply(orig, function(x) x[sample(length(x), nrow(orig), replace = TRUE)]))
#'
#' tsAUC(orig, synth)$p.value
#'
#' @export
tsAUC <- function(orig, synth, ntreeTry = 50, ntree = 500, ...) {
  X <- rbind(orig, synth)
  y <- factor(c(rep(0, nrow(orig)), rep(1, nrow(synth))))
  invisible(utils::capture.output(tune_res <- randomForest::tuneRF(X, y, mtryStart = round(sqrt(ncol(orig))), ntreeTry=ntreeTry, trace=FALSE, plot=FALSE, doBest=FALSE, ...)))
  best_mtry <- tune_res[which.min(tune_res[, 2]), 1]
  rf_best <- randomForest::randomForest(
    x = X,
    y = y,
    mtry = best_mtry,
    ntree = ntree,
    ...
  )
  oob_prob <- rf_best$votes[, levels(y)[2]]
  pos <- oob_prob[y == levels(y)[2]]
  neg <- oob_prob[y == levels(y)[1]]
  n_pos <- length(pos)
  n_neg <- length(neg)
  auc <- (sum(rank(c(neg, pos), ties.method = "average")[(n_neg + 1):(n_neg + n_pos)]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
  pval <- stats::wilcox.test(pos, neg, alternative = "greater")$p.value

  list(auc = auc, p.value = pval)
}
