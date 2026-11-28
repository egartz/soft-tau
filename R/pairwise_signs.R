#' Compute pairwise signs from a rank order matrix
#' @param rank_order_matrix A numeric matrix of complete rank orders, with subjects as rows and objects as columns. Object IDs cannot contain hyphens.
#' @return A list containing `signs` and `pairs`.
#' @export
compute_pairwise_signs <- function(rank_order_matrix) {
  validate_rank_order_matrix(rank_order_matrix)
  object_ids <- colnames(rank_order_matrix)
  if (any(grepl("-", object_ids, fixed = TRUE))) {
    stop("Object IDs cannot contain hyphens, which separate object IDs in pair labels.",
         call. = FALSE)
  }
  n_subjects <- nrow(rank_order_matrix)
  n_objects <- ncol(rank_order_matrix)
  subject_identifiers <- rownames(rank_order_matrix)
  if (is.null(subject_identifiers)) {
    subject_identifiers <- paste0("S", seq_len(n_subjects))
  }
  pairs <- utils::combn(ncol(rank_order_matrix), 2L)
  pair_identifiers <- paste(object_ids[pairs[1L, ]], object_ids[pairs[2L, ]], sep = "-")
  colnames(pairs) <- pair_identifiers

  signs <- sign(rank_order_matrix[, pairs[1L, ], drop = FALSE] - rank_order_matrix[, pairs[2L, ], drop = FALSE])
  dimnames(signs) <- list(subject_identifiers, pair_identifiers)
  validate_object_pairs_matrix(pairs, n_objects)
  validate_pairwise_signs_matrix(signs, pairs, n_subjects)
  list(signs = signs, pairs = pairs)
}

#' Compute pairwise distance differences using pre-converted PyTorch index tensors
compute_pairwise_distance_differences <- function(distances, idx1, idx2) {
  d1 <- torch::torch_index_select(distances, dim = 2L, index = idx1)
  d2 <- torch::torch_index_select(distances, dim = 2L, index = idx2)
  differences <- d1 - d2
  scale_factor <- (torch::torch_mean(distances) + 1e-10)$detach()
  differences / scale_factor
}
