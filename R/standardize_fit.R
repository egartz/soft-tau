#' Standardize an unfolding model fit
#' @param fit A fit returned by `smacof::unfolding()` or
#'   `optimize_soft_tau()`.
#' @param rank_order_matrix The observed complete strict rank-order matrix.
#' @return The original `fit` augmented with standardized `method`,
#' `subjects`, `objects`, and `rank_order_matrix` fields.
#' @export
standardize_fit <- function(fit, rank_order_matrix) {
  if (!is.list(fit)) {
    stop("`fit` is missing or invalid.", call. = FALSE)
  }
  method <- identify_unfolding_method(fit)
  validate_rank_order_matrix(rank_order_matrix)
  # assign `subjects` and `objects` coordinates
  if (method == "smacof") {
    subjects <- fit$conf.row
    objects <- fit$conf.col
  } else {
    subjects <- fit$subjects
    objects <- fit$objects
  }
  # validate coordinate matrices
  if (!is.matrix(subjects) || !is.numeric(subjects)) {
    stop("`subjects` must be a numeric matrix.", call. = FALSE)
  }
  if (!is.matrix(objects) || !is.numeric(objects)) {
    stop("`objects` must be a numeric matrix.", call. = FALSE)
  }
  if (nrow(subjects) != nrow(rank_order_matrix)) {
    stop(
      "`subjects` must have one row per subject in `rank_order_matrix`.",
      call. = FALSE
    )
  }
  if (nrow(objects) != ncol(rank_order_matrix)) {
    stop(
      "`objects` must have one row per object in `rank_order_matrix`.",
      call. = FALSE
    )
  }
  # establish expected subject identifiers
  subject_identifiers <- rownames(rank_order_matrix)
  if (is.null(subject_identifiers)) {
    subject_identifiers <- paste0(
      "S",
      seq_len(nrow(rank_order_matrix))
    )
    rownames(rank_order_matrix) <- subject_identifiers
  }

  # assign or align subject-coordinate identifiers
  coordinate_subject_identifiers <- rownames(subjects)
  if (is.null(coordinate_subject_identifiers)) {
    rownames(subjects) <- subject_identifiers
  } else {
    if (!setequal(
      coordinate_subject_identifiers,
      subject_identifiers
    )) {
      stop(
        paste0(
          "`subjects` and `rank_order_matrix` must use identical ",
          "subject identifiers."
        ),
        call. = FALSE
      )
    }
    subjects <- subjects[
      subject_identifiers, ,
      drop = FALSE
    ]
  }

  # assign or align object-coordinate identifiers
  object_identifiers <- colnames(rank_order_matrix)
  coordinate_object_identifiers <- rownames(objects)

  if (is.null(coordinate_object_identifiers)) {
    rownames(objects) <- object_identifiers
  } else {
    if (!setequal(
      coordinate_object_identifiers,
      object_identifiers
    )) {
      stop(
        paste0(
          "`objects` and `rank_order_matrix` must use identical ",
          "object identifiers."
        ),
        call. = FALSE
      )
    }
    objects <- objects[
      object_identifiers, ,
      drop = FALSE
    ]
  }

  # standardize dimension identifiers
  dimension_identifiers <- paste0(
    "D",
    seq_len(ncol(subjects))
  )
  colnames(subjects) <- dimension_identifiers
  colnames(objects) <- dimension_identifiers

  # validate the aligned coordinates
  validate_coordinates(
    subjects = subjects,
    objects = objects
  )
  # return fit
  fit$method <- method
  fit$subjects <- subjects
  fit$objects <- objects
  fit$rank_order_matrix <- rank_order_matrix
  class(fit) <- unique(c("unfolding_fit", class(fit)))
  fit
}

# identify whether the `fit` method is `smacof` or `soft_tau`
identify_unfolding_method <- function(fit) {
  if (inherits(fit, "unfolding_fit") && length(fit$method) == 1L &&
    fit$method %in% c("smacof", "soft_tau")) {
    return(fit$method)
  }
  has_smacof_coordinates <- !is.null(fit$conf.row) && !is.null(fit$conf.col)
  has_soft_tau_coordinates <- !is.null(fit$subjects) && !is.null(fit$objects)
  if (has_smacof_coordinates && has_soft_tau_coordinates) {
    stop("`fit` invalid: different coordinates.", call. = FALSE)
  }
  if (has_smacof_coordinates) {
    return("smacof")
  }
  if (has_soft_tau_coordinates) {
    return("soft_tau")
  }
  stop(paste0(
    "invalid `fit`: expected `conf.row` and `conf.col` from SMACOF,",
    " or `subjects` and `objects` from soft tau."
  ), call. = FALSE)
}
