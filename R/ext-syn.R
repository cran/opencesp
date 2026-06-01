#' Avatarization of an observation in low dimension
#'
#' @description
#' `rd_avatar` returns the avatar corresponding to an original observation expressed in a low-dimensional space, as described in \doi{10.1038/s41746-023-00771-5}.
#'
#' @details
#' Avatarization being a stochastic process, this function does not necessarily give the same result for successive calls with the same parameters.
#' Nearest neighbors are determined with respect to their Euclidean distances.
#'
#' @param mat A matrix containing original data expressed in a low-dimensional space, where each row represents an observation.
#' @param orig_id The index (in `mat`) of the observation to avatarize.
#' @param k The number of nearest neighbors to consider.
#'
#' @return The resulting avatar in the low-dimensional space.
#'
#' @noRd
rd_avatar <- function(mat, orig_id, k) {
  mat_filt <- mat[-orig_id, ]
  target <- mat[orig_id, , drop=FALSE]
  dists <- sqrt(rowSums((mat_filt - matrix(target, nrow(mat_filt), ncol(mat_filt), byrow = TRUE))^2))
  ids <- order(dists)[seq_len(k)] # Les NN sont déterminés de façon exacte
  contribs_shuffled <- sample(1:k)
  if(any(dists[ids] == 0)) {
    D <- rep(0, k)
    D[dists[ids] == 0] <- 1
  }
  else D <- 1 / dists[ids]
  R <- stats::rexp(k, rate = 1)
  C <- (1/2)^contribs_shuffled
  weights <- D * R * C
  weights <- weights / sum(weights)
  neighbor_data <- mat_filt[ids, , drop = FALSE]
  weighted <- neighbor_data * weights
  return(colSums(weighted))
}



#' Avatarization of a dataset
#'
#' @description
#' `avatarize` returns a dataframe containing avatars of original observations, as described in \doi{10.1038/s41746-023-00771-5}.
#'
#' @details
#' Avatarization being a stochastic procedure, this function does not necessarily give the same result for successive calls with the same parameters.
#' The distance metric used in this implementation of the Avatar method is the Euclidean distance.
#'
#' @param data A dataframe containing original data.
#' @param k The number of nearest neighbors to consider.
#' @param npc The number of dimensions to use for dimensionality reduction.
#'
#' @return The avatar dataframe.
#'
#' @examples
#' data(iris)
#'
#' orig <- iris[sapply(iris, is.numeric)]
#'
#' synth <- avatarize(orig, k = 5, npc = 2)
#'
#' plot(orig$Sepal.Width, orig$Sepal.Length)
#' points(synth$Sepal.Width, synth$Sepal.Length, col = "red")
#'
#' @export
avatarize <- function(data, k, npc) {
  proj_res <- stats::prcomp(data, center=TRUE, scale=TRUE)
  avat_rd_list <- list()
  for(obs_id in 1:nrow(data)) {
    avat_rd <- rd_avatar(proj_res$x[, 1:npc], obs_id, k)
    avat_rd_list[[obs_id]] <- avat_rd
  }
  avat_rd_matrix <- do.call(rbind, avat_rd_list)
  deproject_data <- function(mat, pca_result) {
    unrot <- mat %*% t(pca_result$rotation[, 1:ncol(pca_result$x[, 1:npc])])
    unrot <- sweep(unrot, 2, pca_result$scale, "*")
    unrot <- sweep(unrot, 2, pca_result$center, "+")
    return(unrot)
  }
  return(as.data.frame(deproject_data(avat_rd_matrix, proj_res)))
}
