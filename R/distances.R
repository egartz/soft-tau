#' Compute the Euclidean distances between subjects and objects.
#' @param subjects A numeric matrix of subject coordinates, with subjects in rows and dimensions in columns.
#' @param objects A numeric matrix of object coordinates, with objects in rows and dimensions in columns.
#' @return A numeric distance matrix with subjects in rows and objects in
#'   columns.
#' @export
compute_distance_matrix <- function(subjects, objects, skip_validation=FALSE) {
  if (!skip_validation) {
    validate_coordinates(subjects = subjects, objects = objects)
  }
  # compute squared distances by inner-product expansion
  subject_norms <- rowSums(subjects * subjects)
  object_norms <- rowSums(objects * objects)
  cross_products <- tcrossprod(subjects, objects)
  norm_sums <- outer(
    subject_norms,
    object_norms,
    FUN = "+"
  )
  squared_distances <- norm_sums - 2 * cross_products
  # correct small negative values caused by floating-point error
  tolerance <- 100 * .Machine$double.eps * pmax(1, abs(norm_sums) + 2 * abs(cross_products))
  rounding_error <- squared_distances < 0 & abs(squared_distances) <= tolerance
  squared_distances[rounding_error] <- 0
  if (any(squared_distances < 0)) {
    stop("Euclidean distance computation produced negative squared distances", call. = FALSE)
  }
  distance_matrix <- sqrt(squared_distances)
  dimnames(distance_matrix) <- list(rownames(subjects), rownames(objects))
  if (!skip_validation) {
    validate_distance_matrix(distance_matrix)
  }
  distance_matrix
}
