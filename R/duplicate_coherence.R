#' Detect duplicate rank-orders and calculate each subject's individual
#' average distance to its duplicates
#' @param subjects A numeric matrix of subject coordinates.
#' @param rank_order_matrix The observed complete rank-order matrix.
#'
#' @return A data frame with one row per subject and columns:
#'   `subject`, `has_duplicates`, `duplicate_isotonic_region`, and
#'   `avg_duplicate_distance`.
#' @export
compute_duplicate_coherence <- function(subjects, rank_order_matrix) {
  validate_coordinates(subjects = subjects)
  validate_rank_order_matrix(rank_order_matrix)

  if (nrow(subjects) != nrow(rank_order_matrix)) {
    stop(
      "`subjects` and `rank_order_matrix` must have the same number of rows.",
      call. = FALSE
    )
  }

  # coordinate rows correspond to rank-order rows
  subject_names <- rownames(rank_order_matrix)

  if (is.null(subject_names)) {
    subject_names <- paste0("S", seq_len(nrow(subjects)))
  }

  coordinate_names <- rownames(subjects)
  if (!is.null(rownames(rank_order_matrix)) && !is.null(coordinate_names)) {
    if (!setequal(subject_names, coordinate_names)) {
      stop("Coordinates and rank orders must have the same subject IDs.", call. = FALSE)
    }
    subjects <- subjects[subject_names, , drop = FALSE]
  }
  rownames(subjects) <- subject_names

  # subjects with the same string have the same complete rank-order
  rank_strings <- apply(
    rank_order_matrix,
    1,
    paste,
    collapse = ","
  )

  isotonic_regions <- split(
    seq_len(nrow(rank_order_matrix)),
    rank_strings
  )

  out <- data.frame(
    subject = subject_names,
    has_duplicates = FALSE,
    duplicate_isotonic_region = NA_character_,
    avg_duplicate_distance = NA_real_,
    stringsAsFactors = FALSE
  )

  for (isotonic_region in isotonic_regions) {
    region_size <- length(isotonic_region)

    if (region_size > 1L) {
      out$has_duplicates[isotonic_region] <- TRUE

      region_coordinates <- subjects[
        isotonic_region, ,
        drop = FALSE
      ]

      # pairwise Euclidean distances among subjects in isotonic region
      region_distances <- compute_distance_matrix(
        subjects = region_coordinates,
        objects = region_coordinates
      )
      # divide row sum by number of other subjects in isotonic region
      out$avg_duplicate_distance[isotonic_region] <-
        rowSums(region_distances) / (region_size - 1L)

      for (subject_index in isotonic_region) {
        other_indices <- setdiff(
          isotonic_region,
          subject_index
        )

        out$duplicate_isotonic_region[subject_index] <- paste(
          subject_names[other_indices],
          collapse = ", "
        )
      }
    }
  }

  out
}
