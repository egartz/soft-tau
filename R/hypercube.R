#' Generate a dataset by sampling subjects and objects independently and
#' uniformly from the hypercube of [-1, 1]^p_true. The Euclidean distances
#' from each subject to each object are converted to rank-orders.
#' A run directory is named with readable settings and a SHA-256 hash of the
#' data generation settings. The hash excludes p_fit as one generated dataset
#' can be reused for several fitted dimensions and both methods.
#' @param N The number of subjects (positive integer).
#' @param M The number of objects (integer at least 2).
#' @param p_true The number of dimensions used to generate the coordinates.
#' @param seed A random seed value.
#' @param replicate An optional replication number.
#' @param output_directory The directory for run folders, which defaults to
#'  `experiments/hypercube/runs` relative to the current working directory.
#' @param overwrite If TRUE, replace an existing folder with the same run ID.
#' @return Returns a list with the run ID, run directory, and generated data,
#' each saved as its own RDS file.
#' @examples
#' # generate_hypercube(20, 8, 5, seed = 20261004, replicate = 1)
#' @export
generate_hypercube <- function(N, M, p_true, seed, replicate = 1L,
                               output_directory = file.path(
                                 "experiments", "hypercube", "runs"),
                               overwrite = FALSE) {
  # validate inputs
  validate_integer(N, argument = "N", minimum = 1L,
                   maximum = .Machine$integer.max)
  validate_integer(M, argument = "M", minimum = 2L,
                   maximum = .Machine$integer.max)
  validate_integer(p_true, argument = "p_true", minimum = 1L,
                   maximum = .Machine$integer.max)
  validate_integer(seed, argument = "seed", minimum = 0L,
                   maximum = .Machine$integer.max)
  validate_integer(replicate, argument = "replicate", minimum = 1L,
                   maximum = .Machine$integer.max)
  N <- as.integer(N)
  M <- as.integer(M)
  p_true <- as.integer(p_true)
  seed <- as.integer(seed)
  replicate <- as.integer(replicate)
  validate_logical(overwrite, argument = "overwrite")
  # record and hash the inputs for the dataset generation
  generation <- list(
    generator = "uniform_hypercube_v1", # version 1
    N = N, M = M, p_true = p_true, seed = seed, replicate = replicate,
    coordinate_bounds = c(-1, 1) )
  run_hash <- digest::digest(generation, algo = "sha256")
  # ex. `run_N20_M8_p5_rep1_<hash>/`
  run_id <- sprintf("run_N% d_M% d_ptrue% d_rep% d_%s",
                    N, M, p_true, replicate, substr(run_hash, 1L, 12L))
  run_id <- gsub(" ", "", run_id, fixed = TRUE)
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  # hash doesn’t need to be human-readable, it's saved in `metadata.rds`
  final_directory <- file.path(output_directory, run_id)
  if (dir.exists(final_directory) && !overwrite) {
    saved_metadata_path <- file.path(final_directory, "metadata.rds")
    if (!file.exists(saved_metadata_path)) {
      stop("Run directory exists but has no metadata.rds; inspect or set `overwrite = TRUE`.",
           call. = FALSE)
    }
    saved_metadata <- readRDS(saved_metadata_path)
    if (!identical(saved_metadata$generation, generation)) {
      stop("Run ID collision: saved settings do not match this request.",
           call. = FALSE)
    }
    required_files <- c(
      "true_subjects.rds",
      "true_objects.rds",
      "true_distances.rds",
      "true_rank_order_matrix.rds",
      "input_tie_flags.rds"
    )
    missing_files <- required_files[
      !file.exists(file.path(final_directory, required_files))
    ]
    if (length(missing_files) > 0L) {
      stop(
        "Existing run is missing saved data file(s): ",
        paste(missing_files, collapse = ", "),
        ". Set `overwrite = TRUE` to regenerate the run.",
        call. = FALSE
      )
    }
    saved_data <- list(
      subjects = readRDS(file.path(final_directory, "true_subjects.rds")),
      objects = readRDS(file.path(final_directory, "true_objects.rds")),
      distances = readRDS(file.path(final_directory, "true_distances.rds")),
      rank_order_matrix = readRDS(
        file.path(final_directory, "true_rank_order_matrix.rds")),
      tie_flags = readRDS(file.path(final_directory, "input_tie_flags.rds"))
    )
    return(invisible(list(
      run_id = run_id,
      run_directory = final_directory,
      metadata = saved_metadata,
      data = saved_data
    )))
  }
  # preserve random-number state after `set.seed(seed)`
  had_rng_state <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_rng_state) old_rng_state <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_rng_state) {
      assign(".Random.seed", old_rng_state, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)

  subjects <- matrix(
    stats::runif(N * p_true, min = -1, max = 1), nrow = N, ncol = p_true,
    dimnames = list(paste0("S", seq_len(N)), paste0("D", seq_len(p_true)))
  )
  objects <- matrix(
    stats::runif(M * p_true, min = -1, max = 1), nrow = M, ncol = p_true,
    dimnames = list(paste0("O", seq_len(M)), paste0("D", seq_len(p_true)))
  )
  # compute the distance matrix.
  distances <- compute_distance_matrix(subjects, objects)
  # saves the tie flags
  # later use or update `coordinates_to_rank_order_matrix()` to exclude
  rank_order_matrix <- t(apply(distances, 1L, rank, ties.method = "average"))
  dimnames(rank_order_matrix) <- dimnames(distances)
  ties <- data.frame(
    subject = rownames(distances),
    exact_tie = apply(distances, 1L, function(x) anyDuplicated(x) > 0L),
    stringsAsFactors = FALSE
  )

  generated <- list(
    subjects = subjects,
    objects = objects,
    distances = distances,
    rank_order_matrix = rank_order_matrix,
    tie_flags = ties
  )
  metadata <- list(
    run_id = run_id,
    run_hash = run_hash,
    created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    generation = generation,
    R_version = R.version.string,
    generator_file_version = "uniform_hypercube_v1"
  )
  # with `temporary_directory`, an interrupted save is less likely to leave a run
  # folder that looks complete but is missing files
  temporary_directory <- tempfile(pattern = paste0(".", run_id, "-"),
                                  tmpdir = output_directory)
  dir.create(temporary_directory, showWarnings = FALSE)
  on.exit(unlink(temporary_directory, recursive = TRUE, force = TRUE), add = TRUE)
  saveRDS(subjects, file.path(temporary_directory, "true_subjects.rds"), version = 3)
  saveRDS(objects, file.path(temporary_directory, "true_objects.rds"), version = 3)
  saveRDS(distances, file.path(temporary_directory, "true_distances.rds"), version = 3)
  saveRDS(rank_order_matrix, file.path(temporary_directory, "true_rank_order_matrix.rds"), version = 3)
  saveRDS(ties, file.path(temporary_directory, "input_tie_flags.rds"), version = 3)
  saveRDS(metadata, file.path(temporary_directory, "metadata.rds"), version = 3)
  if (dir.exists(final_directory)) {
    if (!overwrite) stop("Run directory already exists.", call. = FALSE)
    unlink(final_directory, recursive = TRUE, force = TRUE)
  }
  if (!file.rename(temporary_directory, final_directory)) {
    stop("Failed to move completed run into final directory.",call. = FALSE)
  }

  invisible(list(
    run_id = run_id,
    run_directory = final_directory,
    metadata = metadata,
    data = generated
  ))
}

#' Fit an unfolding model for a saved hypercube run
#' @param run_directory Directory containing the saved run's RDS files.
#' @param method `"softtau"` or `"smacof"`
#' @param p_fit Number of fitted dimensions.
#' @param seed Random seed for soft-tau initialization.
#' @param settings Optional list of settings. Missing use the defaults.
#' @param output_directory Directory for fit folders. Defaults to
#'   `experiments/hypercube/fits` relative to the current working directory.
#' @param overwrite If TRUE, replace an existing folder with the same fit ID.
#' @return An invisible list with the fit ID, fit directory, metadata, fitted
#'   data, and fit summary stored as RDS
#' @export
fit_hypercube <- function(
    run_directory, method = c("softtau", "smacof"), p_fit, seed,
    settings = NULL,
    output_directory = file.path("experiments", "hypercube", "fits"),
    overwrite = FALSE) {
  method <- match.arg(method)
  validate_integer(p_fit, argument = "p_fit", minimum = 1L,
                   maximum = .Machine$integer.max)
  validate_integer(seed, argument = "seed", minimum = 0L,
                   maximum = .Machine$integer.max)
  p_fit <- as.integer(p_fit)
  seed <- as.integer(seed)
  validate_logical(overwrite, argument = "overwrite")

  if (!is.character(run_directory) || length(run_directory) != 1L ||
      is.na(run_directory) || !dir.exists(run_directory)) {
    stop("`run_directory` must name an existing run directory.", call. = FALSE)
  }
  required_run_files <- c(
    "metadata.rds", "true_rank_order_matrix.rds", "input_tie_flags.rds"
  )
  missing_run_files <- required_run_files[
    !file.exists(file.path(run_directory, required_run_files))
  ]
  if (length(missing_run_files)) {
    stop("Run is missing file(s): ", paste(missing_run_files, collapse = ", "),
         call. = FALSE)
  }

  run_metadata <- readRDS(file.path(run_directory, "metadata.rds"))
  true_ranks <- readRDS(file.path(run_directory, "true_rank_order_matrix.rds"))
  input_ties <- readRDS(file.path(run_directory, "input_tie_flags.rds"))
  # Check the saved matrix before matching flags. Tied rows can have average ranks.
  if (!is.matrix(true_ranks) || !is.numeric(true_ranks) ||
      nrow(true_ranks) < 1L || ncol(true_ranks) < 2L) {
    stop("The saved rankings must be a numeric matrix with at least one subject and two objects.",
         call. = FALSE)
  }
  if (any(!is.finite(true_ranks))) {
    stop("The saved rankings must contain only finite values.", call. = FALSE)
  }
  object_ids <- colnames(true_ranks)
  if (is.null(object_ids) || anyNA(object_ids) || any(object_ids == "") ||
      anyDuplicated(object_ids)) {
    stop("The saved rankings must have nonempty, unique object identifiers.",
         call. = FALSE)
  }

  if (!is.data.frame(input_ties) ||
      !all(c("subject", "exact_tie") %in% names(input_ties)) ||
      !is.logical(input_ties$exact_tie) || !is.null(dim(input_ties$exact_tie)) ||
      anyNA(input_ties$exact_tie)) {
    stop("`input_tie_flags.rds` must contain subject IDs and nonmissing logical exact_tie flags.",
         call. = FALSE)
  }
  flag_ids <- input_ties$subject
  if (!is.atomic(flag_ids) || !is.null(dim(flag_ids))) {
    stop("Tie flag subject identifiers must be a vector.", call. = FALSE)
  }
  flag_ids <- as.character(flag_ids)
  if (anyNA(flag_ids) || any(flag_ids == "") || anyDuplicated(flag_ids)) {
    stop("Tie flag subject identifiers must be nonempty and unique.",
         call. = FALSE)
  }
  if (nrow(true_ranks) != nrow(input_ties)) {
    stop("The rank matrix and input tie flags have different row counts.",
         call. = FALSE)
  }

  subject_ids <- rownames(true_ranks)
  if (is.null(subject_ids)) {
    # Older unnamed matrices use tie flag row order to identify subjects.
    subject_ids <- flag_ids
    rownames(true_ranks) <- subject_ids
  }
  if (anyNA(subject_ids) || any(subject_ids == "") || anyDuplicated(subject_ids)) {
    stop("The saved rankings must have nonempty, unique subject identifiers.",
         call. = FALSE)
  }
  tie_rows <- match(subject_ids, flag_ids)
  if (anyNA(tie_rows)) {
    stop("Input tie flags must contain every subject in the rank matrix.",
         call. = FALSE)
  }
  input_ties <- input_ties[tie_rows, , drop = FALSE]
  keep_subject <- !input_ties$exact_tie
  ranks_to_fit <- true_ranks[keep_subject, , drop = FALSE]
  if (!nrow(ranks_to_fit)) {
    stop("This run has no subjects with strict input rankings.", call. = FALSE)
  }
  validate_rank_order_matrix(ranks_to_fit)

  default_settings <- if (method == "softtau") {
    list(activation = "softplus", alpha = 1, margin = 0.1,
         learning_rate = 0.05, steps = 2500L, verbose = FALSE,
         history_every = 250L)
  } else {
    list(type = "ordinal", conditionality = "row", itmax = 10000L, eps=1e-4)
  }
  if (is.null(settings)) settings <- list()
  if (!is.list(settings) || (length(settings) &&
                             (is.null(names(settings)) || any(names(settings) == "")))) {
    stop("`settings` must be a named list.", call. = FALSE)
  }
  unknown_settings <- setdiff(names(settings), names(default_settings))
  if (length(unknown_settings)) {
    stop("Unknown setting(s) for ", method, ": ",
         paste(unknown_settings, collapse = ", "), call. = FALSE)
  }
  settings <- utils::modifyList(default_settings, settings)

  fit_spec <- list(
    source_run_hash = run_metadata$run_hash,
    method = method,
    p_fit = p_fit,
    seed = seed,
    settings = settings,
    fit_protocol = "rank_recovery_v1"
  )
  fit_hash <- digest::digest(fit_spec, algo = "sha256")
  fit_id <- sprintf("%s_pfit%d_seed%d_%s", method, p_fit, seed,
                    substr(fit_hash, 1L, 12L))
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  fit_directory <- file.path(output_directory, fit_id)
  required_fit_files <- c(
    "fitted_subjects.rds", "fitted_objects.rds", "fitted_distances.rds",
    "fitted_rank_order_matrix.rds", "fit_summary.rds", "fit_metadata.rds"
  )

  if (dir.exists(fit_directory) && !overwrite) {
    metadata_path <- file.path(fit_directory, "fit_metadata.rds")
    if (!file.exists(metadata_path)) {
      stop("Fit directory exists without fit_metadata.rds: ", fit_directory,
           call. = FALSE)
    }
    saved_metadata <- readRDS(metadata_path)
    if (!identical(saved_metadata$fit_spec, fit_spec)) {
      stop("Fit ID collision: saved settings differ from this request.",
           call. = FALSE)
    }
    missing_fit_files <- required_fit_files[
      !file.exists(file.path(fit_directory, required_fit_files))
    ]
    if (length(missing_fit_files)) {
      stop("Existing fit is missing file(s): ",
           paste(missing_fit_files, collapse = ", "),
           ". Set `overwrite = TRUE` to regenerate it.", call. = FALSE)
    }
    saved_data <- list(
      subjects = readRDS(file.path(fit_directory, "fitted_subjects.rds")),
      objects = readRDS(file.path(fit_directory, "fitted_objects.rds")),
      distances = readRDS(file.path(fit_directory, "fitted_distances.rds")),
      rank_order_matrix = readRDS(file.path(
        fit_directory, "fitted_rank_order_matrix.rds")),
      fit_summary = readRDS(file.path(fit_directory, "fit_summary.rds"))
    )
    return(invisible(list(fit_id = fit_id, fit_hash = fit_hash,
                          fit_directory = fit_directory,
                          metadata = saved_metadata, data = saved_data)))
  }

  if (method == "softtau") {
    model_fit <- optimize_soft_tau(
      rank_order_matrix = ranks_to_fit, ndim = p_fit, seed = seed,
      activation = settings$activation, alpha = settings$alpha,
      margin = settings$margin, learning_rate = settings$learning_rate,
      steps = settings$steps, verbose = settings$verbose,
      history_every = settings$history_every
    )
    optimization <- if (!is.null(model_fit$optimization)) {
      model_fit$optimization
    } else {
      list(
        activation = settings$activation,
        alpha = settings$alpha,
        margin = settings$margin,
        learning_rate = settings$learning_rate,
        steps = settings$steps,
        final_loss = model_fit$loss,
        history = model_fit$history
      )
    }
  } else {
    had_rng_state <- exists(".Random.seed", envir = .GlobalEnv,
                            inherits = FALSE)
    if (had_rng_state) old_rng_state <- get(".Random.seed", envir = .GlobalEnv)
    on.exit({
      if (had_rng_state) {
        assign(".Random.seed", old_rng_state, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv,
                        inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(seed)
    model_fit <- smacof::unfolding(
      delta = ranks_to_fit, ndim = p_fit,
      type = settings$type,
      conditionality = settings$conditionality,
      itmax = settings$itmax,
      eps = settings$eps
    )
    optimization <- list(
      initialization = "SVD (smacof default when init = NULL)",
      n_iterations = as.integer(model_fit$niter),
      stress = as.numeric(model_fit$stress),
      penalized_stress = as.numeric(model_fit$pstress),
      eps = settings$eps,
      itmax = settings$itmax
    )
  }

  coordinates <- standardize_fit(model_fit, ranks_to_fit)
  fitted_distances <- compute_distance_matrix(
    coordinates$subjects, coordinates$objects
  )
  fitted_ties <- apply(fitted_distances, 1L,
                       function(x) anyDuplicated(x) > 0L)
  fitted_ranks <- t(apply(fitted_distances, 1L, rank,
                          ties.method = "average"))
  dimnames(fitted_ranks) <- dimnames(fitted_distances)

  per_subject <- data.frame(
    subject = rownames(true_ranks),
    input_tie = input_ties$exact_tie,
    fitted_tie = NA,
    kendall_tau = NA_real_,
    perfect_recovery = NA,
    stringsAsFactors = FALSE
  )
  fitted_rows <- match(rownames(ranks_to_fit), per_subject$subject)
  per_subject$fitted_tie[fitted_rows] <- fitted_ties
  comparable <- which(!fitted_ties)
  if (length(comparable)) {
    recovery <- evaluate_rank_recovery(
      ranks_to_fit[comparable, , drop = FALSE],
      fitted_ranks[comparable, , drop = FALSE]
    )
    comparable_rows <- fitted_rows[comparable]
    per_subject$kendall_tau[comparable_rows] <- recovery$subjects$tau
    per_subject$perfect_recovery[comparable_rows] <-
      recovery$subjects$tau == 1
  }
  fit_summary <- list(
    overall = data.frame(
      method = method, p_fit = p_fit,
      subjects_compared = length(comparable),
      subjects_with_input_ties = sum(input_ties$exact_tie),
      subjects_with_fitted_ties = sum(fitted_ties),
      mean_kendall_tau = if (length(comparable)) {
        mean(per_subject$kendall_tau, na.rm = TRUE)
      } else NA_real_,
      proportion_perfect = if (length(comparable)) {
        mean(per_subject$perfect_recovery, na.rm = TRUE)
      } else NA_real_,
      row.names = NULL
    ),
    per_subject = per_subject,
    optimization = optimization
  )

  data <- list(
    subjects = coordinates$subjects,
    objects = coordinates$objects,
    distances = fitted_distances,
    rank_order_matrix = fitted_ranks,
    fit_summary = fit_summary
  )
  metadata <- list(
    fit_id = fit_id, fit_hash = fit_hash, fit_spec = fit_spec,
    source_run_id = run_metadata$run_id,
    source_run_hash = run_metadata$run_hash,
    fit_directory = fit_directory,
    created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    R_version = R.version.string,
    smacof_version = if (method == "smacof") {
      as.character(utils::packageVersion("smacof"))
    } else NA_character_,
    torch_version = if (method == "softtau") {
      as.character(utils::packageVersion("torch"))
    } else NA_character_
  )

  temporary_directory <- tempfile(
    pattern = paste0(".", fit_id, "-"), tmpdir = output_directory
  )
  dir.create(temporary_directory, showWarnings = FALSE)
  on.exit(unlink(temporary_directory, recursive = TRUE, force = TRUE), add = TRUE)
  saveRDS(data$subjects, file.path(temporary_directory,
                                   "fitted_subjects.rds"), version = 3)
  saveRDS(data$objects, file.path(temporary_directory,
                                  "fitted_objects.rds"), version = 3)
  saveRDS(data$distances, file.path(temporary_directory,
                                    "fitted_distances.rds"), version = 3)
  saveRDS(data$rank_order_matrix, file.path(temporary_directory,
                                            "fitted_rank_order_matrix.rds"),
          version = 3)
  saveRDS(data$fit_summary, file.path(temporary_directory,
                                      "fit_summary.rds"), version = 3)
  saveRDS(metadata, file.path(temporary_directory, "fit_metadata.rds"),
          version = 3)
  if (dir.exists(fit_directory)) {
    if (!overwrite) stop("Fit directory already exists.", call. = FALSE)
    unlink(fit_directory, recursive = TRUE, force = TRUE)
  }
  if (!file.rename(temporary_directory, fit_directory)) {
    stop("Failed to move completed fit into its final directory.",
         call. = FALSE)
  }
  invisible(list(fit_id = fit_id, fit_hash = fit_hash,
                 fit_directory = fit_directory,
                 metadata = metadata, data = data))
}
