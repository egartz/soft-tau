# Rank Order Matrix
validate_rank_order_matrix <- function(rank_order_matrix) {
  if (!is.matrix(rank_order_matrix) || !is.numeric(rank_order_matrix)) {
    stop("`rank_order_matrix` must be a numeric matrix.", call. = FALSE)
  }
  if (nrow(rank_order_matrix) < 1L || ncol(rank_order_matrix) < 2L) {
    stop("`rank_order_matrix` must have at least one subject and two objects.", call. = FALSE)
  }
  if (anyNA(rank_order_matrix) || any(!is.finite(rank_order_matrix))) {
    stop("`rank_order_matrix` must have non-missing and finite values.", call. = FALSE)
  }
  if (is.null(colnames(rank_order_matrix)) || anyNA(colnames(rank_order_matrix)) || any(colnames(rank_order_matrix) == "") ||
      anyDuplicated(colnames(rank_order_matrix))) {
    stop("`rank_order_matrix` must have non-missing and unique object identifiers.", call. = FALSE)
  }
  if (!is.null(rownames(rank_order_matrix)) && (anyNA(rownames(rank_order_matrix)) || any(rownames(rank_order_matrix) == "") || anyDuplicated(rownames(rank_order_matrix)))) {
    stop("`rank_order_matrix` must have non-missing and unique subject identifiers.", call. = FALSE)
  }

  m <- ncol(rank_order_matrix)
  expected_ranks <- seq_len(m)
  valid_rows <- apply(rank_order_matrix, 1L, function(x) setequal(x, expected_ranks))
  if (any(!valid_rows)) {
    subject_identifiers <- rownames(rank_order_matrix)
    if (is.null(subject_identifiers)) {
      subject_identifiers <- paste0("S", seq_len(nrow(rank_order_matrix)))
    }
    stop(
      paste0(
        "Each row of `rank_order_matrix` must be a permutation of `1:m`. ",
        "Invalid subject(s): ",
        paste(subject_identifiers[!valid_rows], collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Coordinate Matrices
validate_coordinates <- function(subjects = NULL, objects = NULL) {
  if (is.null(subjects) && is.null(objects)) {
    stop("At least one of `subjects` or `objects` must be supplied.", call. = FALSE)
  }
  if (!is.null(subjects)) {
    if (!is.matrix(subjects) || !is.numeric(subjects)) {
      stop("`subjects` must be a numeric matrix.", call. = FALSE)
    }
    if (nrow(subjects) < 1L || ncol(subjects) < 1L) {
      stop("`subjects` must have at least one subject and one dimension.", call. = FALSE)
    }
    if (anyNA(subjects) || any(!is.finite(subjects))) {
      stop("`subjects` must contain only non-missing finite values.", call. = FALSE)
    }
    if (!is.null(rownames(subjects)) && (anyNA(rownames(subjects)) || any(rownames(subjects) == "") || anyDuplicated(rownames(subjects)))) {
      stop("`subjects` must have non-missing unique subject identifiers.", call. = FALSE)
    }
    if (!is.null(colnames(subjects)) && (anyNA(colnames(subjects)) || any(colnames(subjects) == "") || anyDuplicated(colnames(subjects)))) {
      stop("`subjects` must have non-missing unique dimension identifiers.", call. = FALSE)
    }
  }
  if (!is.null(objects)) {
    if (!is.matrix(objects) || !is.numeric(objects)) {
      stop("`objects` must be a numeric matrix.", call. = FALSE)
    }
    if (nrow(objects) < 2L || ncol(objects) < 1L) {
      stop("`objects` must have at least two objects and one dimension.", call. = FALSE)
    }
    if (anyNA(objects) || any(!is.finite(objects))) {
      stop("`objects` must contain only non-missing finite values.", call. = FALSE)
    }
    if (is.null(rownames(objects)) || anyNA(rownames(objects)) || any(rownames(objects) == "") || anyDuplicated(rownames(objects))) {
      stop("`objects` must have non-missing unique object identifiers.", call. = FALSE)
    }
    if (!is.null(colnames(objects)) && (anyNA(colnames(objects)) || any(colnames(objects) == "") || anyDuplicated(colnames(objects)))) {
      stop("`objects` must have non-missing unique dimension identifiers.", call. = FALSE)
    }
  }
  if (!is.null(subjects) && !is.null(objects)) {
    if (ncol(subjects) != ncol(objects)) {
      stop("`subjects` and `objects` must have the same dimensionality.", call. = FALSE)
    }
    if (!is.null(colnames(subjects)) && !is.null(colnames(objects)) && !identical(colnames(subjects), colnames(objects))) {
      stop("`subjects` and `objects` must use identical dimension identifiers and order.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Distance Matrix
validate_distance_matrix <- function(distance_matrix) {
  if (!is.matrix(distance_matrix) || !is.numeric(distance_matrix)) {
    stop("`distance_matrix` must be a numeric matrix.", call. = FALSE)
  }
  if (nrow(distance_matrix) < 1L || ncol(distance_matrix) < 2L) {
    stop("`distance_matrix` must have at least one subject and two objects.", call. = FALSE)
  }
  if (anyNA(distance_matrix) || any(!is.finite(distance_matrix)) || any(distance_matrix < 0)) {
    stop("`distance_matrix` must contain only non-missing, finite, non-negative values.", call. = FALSE)
  }
  if (!is.null(rownames(distance_matrix)) && (anyNA(rownames(distance_matrix)) || any(rownames(distance_matrix) == "") || anyDuplicated(rownames(distance_matrix)))) {
    stop("`distance_matrix` must have non-missing unique subject identifiers.", call. = FALSE)
  }
  if (is.null(colnames(distance_matrix)) || anyNA(colnames(distance_matrix)) || any(colnames(distance_matrix) == "") || anyDuplicated(colnames(distance_matrix))) {
    stop("`distance_matrix` must have non-missing unique object identifiers.", call. = FALSE)
  }
  invisible(TRUE)
}

# Object Pairs Matrix
validate_object_pairs_matrix <- function(pairs, n_objects) {
  validate_integer(n_objects, argument = "n_objects", minimum = 2L)

  if (!is.matrix(pairs) || !is.numeric(pairs) || nrow(pairs) != 2L || anyNA(pairs) || any(!is.finite(pairs)) || any(pairs != floor(pairs))) {
    stop("`pairs` must be a two-row integer-valued matrix.", call. = FALSE)
  }

  expected_n_pairs <- choose(n_objects, 2L)
  if (ncol(pairs) != expected_n_pairs) {
    stop(paste0("`pairs` must have exactly choose(`n_objects`, 2) columns; expected ", expected_n_pairs, "."), call. = FALSE)
  }
  if (any(pairs < 1L) || any(pairs > n_objects)) {
    stop("`pairs` must contain only object indices from 1 to `n_objects`.", call. = FALSE)
  }
  if (any(pairs[1L, ] >= pairs[2L, ])) {
    stop("Each column of `pairs` must contain two increasing object indices.", call. = FALSE)
  }

  expected_pairs <- utils::combn(n_objects, 2L)

  # integer indexing
  observed_keys <- as.double(pairs[1L, ]) +
    (as.double(pairs[2L, ]) - 1) * as.double(n_objects)
  expected_keys <- as.double(expected_pairs[1L, ]) +
    (as.double(expected_pairs[2L, ]) - 1) * as.double(n_objects)

  # Pair column names are descriptive metadata and must not affect equality.
  if (!identical(sort(unname(observed_keys)), sort(unname(expected_keys)))) {
    stop("`pairs` must contain every pair of objects exactly once.", call. = FALSE)
  }

  invisible(TRUE)
}

# Pairwise Signs Matrix
validate_pairwise_signs_matrix <- function(signs, pairs, n_subjects) {
  validate_integer(n_subjects, argument = "n_subjects", minimum = 1L)

  if (!is.matrix(pairs) || !is.numeric(pairs) || nrow(pairs) != 2L || ncol(pairs) < 1L) {
    stop("`pairs` must be a two-row numeric matrix.", call. = FALSE)
  }
  if (!is.matrix(signs) || !is.numeric(signs)) {
    stop("`signs` must be a numeric matrix.", call. = FALSE)
  }
  if (nrow(signs) != n_subjects) {
    stop("`signs` must have one row per subject.", call. = FALSE)
  }
  if (ncol(signs) != ncol(pairs)) {
    stop("`signs` must have one column per object pair.", call. = FALSE)
  }
  if (anyNA(signs) || any(!is.finite(signs)) || any(!(signs %in% c(-1, 1)))) {
    stop("`signs` must contain only the values -1 and 1.", call. = FALSE)
  }
  if (!is.null(rownames(signs)) && (anyNA(rownames(signs)) || any(rownames(signs) == "") || anyDuplicated(rownames(signs)))) {
    stop("`signs` must have non-missing unique subject identifiers.", call. = FALSE)
  }
  if (is.null(colnames(signs)) || anyNA(colnames(signs)) || any(colnames(signs) == "") || anyDuplicated(colnames(signs))) {
    stop("`signs` must have non-missing unique object-pair identifiers.", call. = FALSE)
  }
  if (anyNA(pairs) || any(!is.finite(pairs)) || any(pairs != floor(pairs)) || any(pairs < 1L) || any(pairs[1L, ] >= pairs[2L, ])) {
    stop("`pairs` must contain positive integer pairs with the smaller index first.", call. = FALSE)
  }

  validate_object_pairs_matrix(pairs, n_objects = max(pairs))
  invisible(TRUE)
}

#### DATA TYPES
validate_integer <- function(value, argument, minimum = -Inf, maximum = Inf) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) || !is.finite(value) || value != floor(value)) {
    stop(sprintf("`%s` must be one finite integer.", argument), call. = FALSE)
  }
  if (value < minimum) {
    stop(sprintf("`%s` must be at least `%s`.", argument, minimum), call. = FALSE)
  }
  if (value > maximum) {
    stop(sprintf("`%s` must be at most `%s`.", argument, maximum), call. = FALSE)
  }
  invisible(TRUE)
}
validate_real_number <- function(value, argument, minimum = -Inf, maximum = Inf, minimum_inclusive = TRUE, maximum_inclusive = TRUE) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) || !is.finite(value)) {
    stop(sprintf("`%s` must be one finite numeric value.", argument), call. = FALSE)
  }
  below_minimum <- if (minimum_inclusive) value < minimum else value <= minimum
  above_maximum <- if (maximum_inclusive) value > maximum else value >= maximum

  if (below_minimum) {
    relation <- if (minimum_inclusive) "at least" else "greater than"
    stop(sprintf("`%s` must be %s %s.", argument, relation, minimum), call. = FALSE)
  }
  if (above_maximum) {
    relation <- if (maximum_inclusive) "at most" else "less than"
    stop(sprintf("`%s` must be %s %s.", argument, relation, maximum), call. = FALSE)
  }
  invisible(TRUE)
}

validate_logical <- function(value, argument) {
  if (!is.logical(value) || length(value) != 1L || is.na(value)) {
    stop(sprintf("`%s` must be either TRUE or FALSE.", argument), call. = FALSE)
  }
  invisible(TRUE)
}

#### HYPERPARAMETERS
validate_activation <- function(activation, margin, alpha) {
  valid_activations <- c("softplus", "hinge", "squared_hinge", "exp", "sigmoid")
  if (!is.character(activation) || length(activation) != 1L || is.na(activation) || !activation %in% valid_activations) {
    stop(paste0("`activation` must be one of: ", paste(sprintf("'%s'", valid_activations), collapse = ", "), "."), call. = FALSE)
  }
  validate_real_number(margin, argument = "margin", minimum = 0)

  if (activation %in% c("softplus", "exp", "sigmoid")) {
    validate_real_number(alpha, "alpha", minimum = 0, minimum_inclusive = FALSE)
  }
  if (activation %in% c("hinge", "squared_hinge") && margin <= 0) {
    stop("`margin` must be greater than zero when `activation` is 'hinge' or 'squared_hinge'.", call. = FALSE)
  }
  invisible(TRUE)
}
