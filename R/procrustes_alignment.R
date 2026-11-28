#' Align stacked subject and object configurations
#'
#' Use one translation, orthogonal rotation or reflection, and uniform scale
#' for all points. The centroids are the means of the stacked subject and
#' object matrices, so each point has equal weight. Lower-dimensional inputs
#' are padded with zero columns.
#' @param source,target Lists containing `subjects` and `objects` coordinate
#'   matrices. Match object rows by ID and subject rows by ID when both matrices
#'   are named. With two unnamed subject matrices, match by row order.
#' @return A list with aligned `subjects` and `objects` in target row order.
#'   Also returns `ss` (residual sum of squares), `m2` (residual sum of squares
#'   divided by the centered target sum of squares), and `rmse` (root mean
#'   squared Euclidean residual per point).
#' @export
align_configurations <- function(source, target) {
  if (is.null(source$subjects) || is.null(source$objects) ||
      is.null(target$subjects) || is.null(target$objects)) {
    stop("Both configurations must contain subject and object matrices.", call. = FALSE)
  }
  validate_coordinates(source$subjects, source$objects)
  validate_coordinates(target$subjects, target$objects)

  match_points <- function(source_points, target_points, type) {
    source_ids <- rownames(source_points)
    target_ids <- rownames(target_points)
    if (is.null(source_ids) && is.null(target_ids) &&
        nrow(source_points) == nrow(target_points)) {
      return(source_points)
    }
    if (is.null(source_ids) || is.null(target_ids) || !setequal(source_ids, target_ids)) {
      stop(type, " must correspond by ID or by row order when both matrices are unnamed.",
           call. = FALSE)
    }
    source_points[target_ids, , drop = FALSE]
  }

  source_points <- rbind(
    match_points(source$subjects, target$subjects, "Subjects"),
    match_points(source$objects, target$objects, "Objects")
  )
  target_points <- rbind(target$subjects, target$objects)
  ndim <- max(ncol(source_points), ncol(target_points))
  pad <- function(points) {
    cbind(points, matrix(0, nrow(points), ndim - ncol(points)))
  }
  source_points <- pad(source_points)
  target_points <- pad(target_points)

  source_centered <- sweep(source_points, 2L, colMeans(source_points))
  target_mean <- colMeans(target_points)
  target_centered <- sweep(target_points, 2L, target_mean)
  source_ss <- sum(source_centered^2)
  target_ss <- sum(target_centered^2)
  if (!is.finite(source_ss) || !is.finite(target_ss) ||
      source_ss == 0 || target_ss == 0) {
    stop("Each configuration must have finite, nonzero centered variation.", call. = FALSE)
  }

  # A single orthogonal transformation minimizes the joint residual.
  fit <- svd(crossprod(source_centered, target_centered))
  rotation <- fit$u %*% t(fit$v)
  aligned <- sweep((sum(fit$d) / source_ss) * (source_centered %*% rotation),
                   2L, target_mean, FUN = "+")
  ss <- sum((target_points - aligned)^2)
  colnames(aligned) <- paste0("D", seq_len(ndim))

  subject_rows <- seq_len(nrow(target$subjects))
  aligned_subjects <- aligned[subject_rows, , drop = FALSE]
  aligned_objects <- aligned[-subject_rows, , drop = FALSE]
  rownames(aligned_subjects) <- rownames(target$subjects)
  rownames(aligned_objects) <- rownames(target$objects)
  list(subjects = aligned_subjects, objects = aligned_objects,
       ss = ss, m2 = ss / target_ss, rmse = sqrt(ss / nrow(aligned)))
}
