#' Convert subjects' and objects' coordinates into a rank order matrix
#' @param subjects A numeric matrix of subject coordinates, with subjects in rows and dimensions in columns.
#' @param objects A numeric matrix of object coordinates, with objects in rows and dimensions in columns.
#' @param return_distance_matrix Logical. If TRUE, return both the rank order matrix and distance matrix.
#' @return A rank order matrix, or a list containing the rank order matrix and distance matrix.
#' @export
#'
coordinates_to_rank_order_matrix <- function(subjects, objects, return_distance_matrix = FALSE) {
  validate_coordinates(subjects = subjects, objects = objects)
  validate_logical(return_distance_matrix, argument = "return_distance_matrix")
  distance_matrix <- compute_distance_matrix(subjects, objects)
  subject_identifiers <- rownames(subjects)
  if (is.null(subject_identifiers)) {
    subject_identifiers <- paste0("S", seq_len(nrow(subjects)))
  }
  rownames(distance_matrix) <- subject_identifiers
  has_ties <- apply(distance_matrix,1L,function(x) anyDuplicated(x) > 0L)
  if (any(has_ties)) {
    stop(paste0(
      "The fitted distances are tied for subjects: ",
      paste(subject_identifiers[has_ties], collapse = ", "),
      ". Hence, cannot recover the strict rank order matrix."
    ), call. = FALSE)
  }
  # for each subject, convert distances to rank orders (1 is closest, preferred)
  # will never need `ties.method="average"`
  rank_order_matrix <- t(apply(distance_matrix, 1L, rank, ties.method = "average"))
  dimnames(rank_order_matrix) <- dimnames(distance_matrix)
  validate_rank_order_matrix(rank_order_matrix)
  if (return_distance_matrix) {
    return(list(
      rank_order_matrix = rank_order_matrix,
      distance_matrix = distance_matrix
    ))
  }
  rank_order_matrix
}

#' Compute subject-level Kendall's tau
#' @param observed_rank_order_matrix A numeric matrix of observed complete strict rank orders, with
#' subjects in rows and objects in columns.
#' @param recovered_rank_order_matrix A numeric matrix of recovered complete strict rank orders, with
#' subjects in rows and objects in columns.
#' @return A list containing:
#' \describe{
#'   \item{summary}{A one-row data frame summarizing the distribution of
#'   subject-level Kendall's tau values.}
#'   \item{subjects}{A data frame containing each subject's Kendall's tau and
#'   concordant and discordant pair counts.}
#' }
#' @export
evaluate_rank_recovery <- function(observed_rank_order_matrix, recovered_rank_order_matrix) {
  validate_rank_order_matrix(observed_rank_order_matrix)
  validate_rank_order_matrix(recovered_rank_order_matrix)
  if (!identical(dim(observed_rank_order_matrix), dim(recovered_rank_order_matrix))) {
    stop("`observed_rank_order_matrix` and `recovered_rank_order_matrix` must have the same dimensionality",
      call. = FALSE
    )
  }
  if (!identical(colnames(observed_rank_order_matrix), colnames(recovered_rank_order_matrix))) {
    stop(
      paste0(
        "`observed_rank_order_matrix` and ",
        "`recovered_rank_order_matrix` must have identical object ",
        "identifiers and order."
      ),
      call. = FALSE
    )
  }
  observed_subjects <- rownames(observed_rank_order_matrix)
  recovered_subjects <- rownames(recovered_rank_order_matrix)
  if (is.null(observed_subjects) && is.null(recovered_subjects)) {
    subject_identifiers <- paste0(
      "S",
      seq_len(nrow(observed_rank_order_matrix))
    )
  } else if (
    is.null(observed_subjects) ||
      is.null(recovered_subjects) ||
      !identical(observed_subjects, recovered_subjects)
  ) {
    stop(
      paste0(
        "`observed_rank_order_matrix` and ",
        "`recovered_rank_order_matrix` must have identical subject ",
        "identifiers and order."
      ),
      call. = FALSE
    )
  } else {
    subject_identifiers <- observed_subjects
  }
  n_subjects <- nrow(observed_rank_order_matrix)
  observed_pairwise <- compute_pairwise_signs(
    observed_rank_order_matrix
  )
  recovered_pairwise <- compute_pairwise_signs(
    recovered_rank_order_matrix
  )

  observed_signs <- observed_pairwise$signs
  recovered_signs <- recovered_pairwise$signs
  n_pairs <- ncol(observed_pairwise$pairs)
  concordant <- rowSums(
    observed_signs == recovered_signs
  )
  discordant <- n_pairs - concordant
  tau <- (
    concordant - discordant
  ) / n_pairs

  subjects <- data.frame(
    subject = subject_identifiers,
    tau = as.numeric(tau),
    n_concordant = as.integer(concordant),
    n_discordant = as.integer(discordant),
    n_pairs = rep.int(as.integer(n_pairs), n_subjects),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  summary <- data.frame(
    n_subjects = as.integer(n_subjects),
    mean_tau = mean(tau),
    sd_tau = stats::sd(tau),
    min_tau = min(tau),
    max_tau = max(tau),
    n_perfect = as.integer(sum(tau == 1)),
    proportion_perfect = mean(tau == 1),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  list(
    summary = summary,
    subjects = subjects
  )
}
