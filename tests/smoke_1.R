library(softtau)

subjects <- rbind(S1 = c(x = 0, y = 0), S2 = c(x = 3, y = 1), S3 = c(x = 0, y = 2))
objects <- rbind(A = c(x = 0, y = 0), B = c(x = 2, y = 0), C = c(x = 4, y = 3))
ranks <- coordinates_to_rank_order_matrix(subjects, objects)
pairs <- compute_pairwise_signs(ranks)
stopifnot(identical(colnames(pairs$pairs), c("A-B", "A-C", "B-C")),
          identical(colnames(pairs$signs), colnames(pairs$pairs)),
          evaluate_rank_recovery(ranks, ranks)$summary$mean_tau == 1)
bad_ids <- ranks
colnames(bad_ids)[1] <- "A-B"
stopifnot(inherits(try(compute_pairwise_signs(bad_ids), silent = TRUE), "try-error"))

dupes <- compute_duplicate_coherence(subjects[c("S3", "S1", "S2"), ], ranks)
stopifnot(all(dupes$subject == rownames(ranks)),
          all(dupes$has_duplicates == c(TRUE, FALSE, TRUE)),
          all(dupes$avg_duplicate_distance[c(1, 3)] == 2))
raw <- list(subjects = subjects, objects = objects, loss = 0)
fit <- standardize_fit(raw, ranks)
smacof_shape <- list(conf.row = fit$subjects, conf.col = fit$objects)
stopifnot(identical(extract_coordinates(fit), extract_coordinates(smacof_shape)),
          identical(extract_coordinates(list(data = raw)), extract_coordinates(raw)))
stopifnot(isTRUE(all.equal(
  align_coordinates(extract_coordinates(raw), extract_coordinates(raw))$objects,
  objects, tolerance = 1e-12
)))
if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("ggrepel", quietly = TRUE)) {
  plot <- plot_coordinates(torch_fit = fit, smacof_fit = smacof_shape, show = "both")
  stopifnot(inherits(plot, "ggplot"), nrow(plot$data) == 2L * (nrow(subjects) + nrow(objects)))
  invisible(ggplot2::ggplot_build(plot))
}

required_app <- c("shiny", "plotly", "dplyr", "tidyr", "tibble", "purrr", "gtools", "colorspace", "scales")
if (all(vapply(required_app, requireNamespace, logical(1), quietly = TRUE))) {
  region_labels <- rank_order_matrix_to_regions(ranks)
  stopifnot(identical(unname(region_labels[1]), "A > B > C"))
  observed <- rbind(subjects, S4 = c(x = 1, y = 0))
  for (mode in c("theoretical", "observed", "rank_order_matrix")) {
    app_args <- list(objects = objects, mode = mode, grid_length = 17L, maximum_subjects = 10L)
    if (mode == "observed") app_args$subjects <- observed
    if (mode == "rank_order_matrix") app_args$rank_order_matrix <- ranks
    app <- do.call(launch_isotonic_region_app, app_args)
    stopifnot(inherits(app, "shiny.appobj"))
    shiny::testServer(app$serverFuncSource(), {
      session$setInputs(sample_size = 4, new_sample = 0L, show_bisectors = TRUE,
                        show_bisector_labels = TRUE, show_region_labels = TRUE,
                        show_legend = TRUE)
      if (mode == "observed") stopifnot("Tied distances" %in% displayed_subjects()$rank_order)
      if (mode != "rank_order_matrix") stopifnot(nrow(displayed_subjects()) == 4L)
      stopifnot(nzchar(output$isotonic_plot))
    })
  }
}

run <- generate_hypercube(12L, 4L, 2L, 42L, output_directory = tempfile("hypercube-"))
if (requireNamespace("smacof", quietly = TRUE)) {
  suppressWarnings({
    saved <- fit_hypercube(run$run_directory, "smacof", p_fit = 2L, seed = 3L,
                          output_directory = tempfile("smacof-"))
  })
  stopifnot(saved$data$fit_summary$overall$subjects_compared > 0L,
            !is.na(saved$metadata$smacof_version), is.na(saved$metadata$torch_version))
}

if (requireNamespace("torch", quietly = TRUE) &&
    isTRUE(tryCatch({ torch::torch_tensor(1); TRUE }, error = function(e) FALSE))) {
  fit <- fit_hypercube(run$run_directory, "softtau", p_fit = 2L, seed = 3L,
                      settings = list(steps = 4L, history_every = 2L),
                      output_directory = tempfile("softtau-"))
  stopifnot(is.na(fit$metadata$smacof_version), !is.na(fit$metadata$torch_version),
            is.finite(fit$data$fit_summary$optimization$final_loss))
}
