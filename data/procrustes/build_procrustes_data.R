build_procrustes_data <- function(root, manifest, alignment) {
  read_coordinates <- function(directory, prefix) {
    subject_file <- file.path(directory, paste0(prefix, "_subjects.rds"))
    object_file <- file.path(directory, paste0(prefix, "_objects.rds"))
    if (!all(file.exists(subject_file, object_file))) {
      stop("Missing coordinates under ", directory,
           ". First refit the basic benchmark.", call. = FALSE)
    }
    list(subjects = readRDS(subject_file), objects = readRDS(object_file))
  }

  read_fit <- function(method, fit) {
    fit_root <- file.path(root, method, "fits", fit$run_id,
                          sprintf("pfit_%02d", fit$p_fit))
    fit_directory <- file.path(fit_root, fit$fit_id)
    # Older soft-tau fits have an extra start directory.
    if (method == "multistart" && !dir.exists(fit_directory)) {
      archived_fit <- Sys.glob(file.path(fit_root,
                                        sprintf("start_%03d_*", fit$start_id),
                                        fit$fit_id))
      if (length(archived_fit) == 1L) {
        fit_directory <- archived_fit
      }
    }
    read_coordinates(fit_directory, "fitted")
  }

  group_errors <- function(aligned, target) {
    stacked_target <- rbind(target$subjects, target$objects)
    centered_target <- scale(stacked_target, scale = FALSE)
    radius_squared <- mean(rowSums(centered_target^2))
    squared_errors <- c(subjects = 0, objects = 0)
    for (group in names(squared_errors)) {
      target_points <- target[[group]]
      fitted_points <- aligned[[group]]
      extra_dimensions <- ncol(fitted_points) - ncol(target_points)
      target_points <- cbind(target_points,
                             matrix(0, nrow(target_points), extra_dimensions))
      squared_errors[group] <- mean(rowSums((fitted_points - target_points)^2)) /
        radius_squared
    }

    # Combining the two squared errors by point count gives the joint residual.
    counts <- c(nrow(target$subjects), nrow(target$objects))
    joint_error <- weighted.mean(squared_errors, counts)
    stopifnot(isTRUE(all.equal(joint_error, aligned$m2, tolerance = 1e-10)))
    sqrt(squared_errors)
  }

  overlay_diagnostics <- function(configuration, radius) {
    # Check each cloud's spread along its two principal axes.
    groups <- c("subjects", "objects")
    axis_ratio <- axis_width <- numeric(length(groups))
    for (i in seq_along(groups)) {
      points <- configuration[[groups[i]]]
      centered <- scale(points, scale = FALSE)
      axis_lengths <- svd(centered, nu = 0L, nv = 0L)$d
      if (axis_lengths[1L] > 0) {
        axis_ratio[i] <- axis_lengths[2L] / axis_lengths[1L]
      }
      axis_width[i] <- axis_lengths[2L] / sqrt(nrow(points)) / radius
    }

    subject_distances <- as.matrix(stats::dist(configuration$subjects)) / radius
    diag(subject_distances) <- Inf
    nearest_subject <- apply(subject_distances, 1L, min)
    object_spacing <- min(stats::dist(configuration$objects)) / radius
    list(
      width = min(axis_width),
      keep = min(axis_ratio) >= 0.35 &&
        mean(nearest_subject >= 0.04) >= 0.70 && object_spacing >= 0.08
    )
  }

  # Load the fit indices and the generating coordinates for each dataset.
  methods <- c("smacof", "multistart")
  index_files <- file.path(root, methods, "fit_index.csv")
  missing <- index_files[!file.exists(index_files)]
  if (length(missing)) {
    stop("Missing ", missing[1L], ". First refit the basic benchmark.", call. = FALSE)
  }
  smacof_index <- utils::read.csv(index_files[1L])
  softtau_index <- utils::read.csv(index_files[2L])
  truth_by_run <- setNames(vector("list", nrow(manifest)), manifest$run_id)
  for (run_id in manifest$run_id) {
    truth_by_run[[run_id]] <- read_coordinates(file.path(root, "runs", run_id), "true")
  }

  joint_results <- group_results <- overlay_candidates <-
    vector("list", nrow(smacof_index))

  for (i in seq_len(nrow(smacof_index))) {
    smacof_fit <- smacof_index[i, ]
    run_id <- smacof_fit$run_id
    p_fit <- smacof_fit$p_fit
    starts <- softtau_index[softtau_index$run_id == run_id &
                              softtau_index$p_fit == p_fit, ]
    stopifnot(identical(sort(as.integer(starts$start_id)), 1:10))

    # Align each method to the truth. Also align every soft-tau start to SMACOF.
    truth <- truth_by_run[[run_id]]
    smacof_coordinates <- read_fit("smacof", smacof_fit)
    smacof_to_truth <- alignment(smacof_coordinates, truth)
    n_starts <- nrow(starts)
    softtau_truth_m2 <- softtau_smacof_m2 <- numeric(n_starts)
    softtau_group_errors <- matrix(NA_real_, 2L, n_starts,
                                   dimnames = list(c("subjects", "objects"), NULL))
    softtau_to_smacof <- vector("list", n_starts)
    for (j in seq_len(n_starts)) {
      softtau_coordinates <- read_fit("multistart", starts[j, ])
      to_truth <- alignment(softtau_coordinates, truth)
      to_smacof <- alignment(softtau_coordinates, smacof_coordinates)
      softtau_truth_m2[j] <- to_truth$m2
      softtau_smacof_m2[j] <- to_smacof$m2
      softtau_group_errors[, j] <- group_errors(to_truth, truth)
      softtau_to_smacof[[j]] <- to_smacof
    }

    # Average soft-tau starts within the same dataset and fitted dimension.
    key <- data.frame(M = smacof_fit$M, run_id = run_id, p_fit = p_fit)
    joint_results[[i]] <- cbind(
      key, n_softtau_starts = n_starts,
      proc_true_smacof_joint_m2 = smacof_to_truth$m2,
      proc_true_softtau_joint_m2_mean = mean(softtau_truth_m2),
      proc_true_softtau_joint_m2_sd = stats::sd(softtau_truth_m2),
      proc_softtau_smacof_joint_m2_mean = mean(softtau_smacof_m2),
      proc_softtau_smacof_joint_m2_sd = stats::sd(softtau_smacof_m2)
    )
    smacof_errors <- group_errors(smacof_to_truth, truth)
    softtau_errors <- rowMeans(softtau_group_errors)
    group_results[[i]] <- cbind(
      key, data.frame(method = c("SMACOF", "soft-tau"),
                      subjects = c(smacof_errors[["subjects"]], softtau_errors[["subjects"]]),
                      objects = c(smacof_errors[["objects"]], softtau_errors[["objects"]]))
    )

    # Screen the two-dimensional examples for the overlay figure.
    if (p_fit != 2L) next
    smacof_points <- rbind(smacof_coordinates$subjects, smacof_coordinates$objects)
    radius <- sqrt(mean(rowSums(scale(smacof_points, scale = FALSE)^2)))
    smacof_shape <- overlay_diagnostics(smacof_coordinates, radius)
    if (!smacof_shape$keep) next

    point_type <- c(rep("Subject", nrow(smacof_coordinates$subjects)),
                    rep("Object", nrow(smacof_coordinates$objects)))
    eligible_starts <- which(softtau_smacof_m2 <= 0.70)
    run_candidates <- vector("list", length(eligible_starts))
    for (k in seq_along(eligible_starts)) {
      j <- eligible_starts[k]
      fitted <- softtau_to_smacof[[j]]
      softtau_shape <- overlay_diagnostics(fitted, radius)
      if (!softtau_shape$keep) next

      softtau_points <- rbind(fitted$subjects, fitted$objects)
      stopifnot(isTRUE(all.equal(colMeans(smacof_points), colMeans(softtau_points),
                                tolerance = 1e-10, check.attributes = FALSE)))
      run_candidates[[k]] <- cbind(
        key, start_id = starts$start_id[j],
        smacof_fit_id = smacof_fit$fit_id, softtau_fit_id = starts$fit_id[j],
        smacof_tau = smacof_fit$mean_kendall_tau,
        softtau_tau = starts$mean_kendall_tau[j], m2 = fitted$m2,
        min_axis_width = min(smacof_shape$width, softtau_shape$width),
        point_type = point_type, point = rownames(smacof_points),
        x = smacof_points[, 1L], y = smacof_points[, 2L],
        x_aligned = softtau_points[, 1L], y_aligned = softtau_points[, 2L],
        row.names = NULL
      )
    }
    overlay_candidates[[i]] <- do.call(rbind, run_candidates)
  }

  # Choose the three widest pairs, using each dataset at most once.
  candidates <- do.call(rbind, overlay_candidates)
  if (is.null(candidates)) {
    stop("No overlay candidates passed the screen.", call. = FALSE)
  }
  pairs <- unique(candidates[c("run_id", "start_id", "m2", "min_axis_width")])
  by_width <- order(-pairs$min_axis_width, pairs$m2, pairs$run_id, pairs$start_id)
  pairs <- pairs[by_width, ]
  selected <- head(pairs[!duplicated(pairs$run_id), ], 3L)
  if (nrow(selected) < 3L) {
    stop("Fewer than three datasets passed the overlay screen.", call. = FALSE)
  }
  overlays <- vector("list", nrow(selected))
  for (i in seq_len(nrow(selected))) {
    matched <- candidates$run_id == selected$run_id[i] &
      candidates$start_id == selected$start_id[i]
    overlays[[i]] <- candidates[matched, ]
  }

  list(joint = do.call(rbind, joint_results),
       groups = do.call(rbind, group_results),
       overlays = do.call(rbind, overlays))
}
