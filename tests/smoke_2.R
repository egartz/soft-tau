library(softtau)

observed <- rbind(S1 = c(A = 1, B = 2, C = 3))
recovered <- rbind(S1 = c(A = 1, B = 3, C = 2))
tau <- evaluate_rank_recovery(observed, recovered)$subjects
stopifnot(isTRUE(all.equal(tau$tau, 1 / 3)),
          tau$n_concordant == 2L, tau$n_discordant == 1L)
bad <- observed
bad[1, ] <- c(0, 2, 4)
bad_error <- tryCatch(compute_pairwise_signs(bad), error = conditionMessage)
stopifnot(is.character(bad_error), grepl("permutation", bad_error))

target <- list(subjects = rbind(S1 = c(0, 1), S2 = c(2, 4), S3 = c(3, 0)),
               objects = rbind(A = c(-1, 3), B = c(4, 2)))
reflect <- matrix(c(0, 1, 1, 0), 2)
transform <- function(x) sweep(3 * (x %*% reflect), 2, c(12, -7), "+")
source <- lapply(target, function(x) transform(x)[rev(seq_len(nrow(x))), , drop = FALSE])
fit <- align_configurations(source, target)
stopifnot(isTRUE(all.equal(unname(fit$subjects), unname(target$subjects), tolerance = 1e-12)),
          isTRUE(all.equal(unname(fit$objects), unname(target$objects), tolerance = 1e-12)),
          fit$m2 < 1e-20)
missing <- source
rownames(missing$subjects)[1] <- "other"
missing_error <- tryCatch(align_configurations(missing, target), error = conditionMessage)
stopifnot(is.character(missing_error), grepl("correspond by ID", missing_error))

line <- lapply(target, function(x) x[, 1L, drop = FALSE])
padded <- lapply(line, function(x) cbind(x, 0))
stopifnot(align_configurations(line, padded)$m2 < 1e-20)

# Unequal subject and object counts exercise the shared centroid and weighting.
shifted <- target
shifted$subjects <- sweep(shifted$subjects, 2, c(4, -1), "+")
joint <- align_configurations(shifted, target)
if (requireNamespace("smacof", quietly = TRUE)) {
  reference <- smacof::Procrustes(rbind(target$subjects, target$objects),
                                  rbind(shifted$subjects, shifted$objects))
  stopifnot(isTRUE(all.equal(unname(rbind(joint$subjects, joint$objects)),
                            unname(reference$Yhat), tolerance = 1e-12)))
}

run <- generate_hypercube(12L, 4L, 2L, 42L, output_directory = tempfile("tie-test-"))
tied <- run$data$rank_order_matrix
tied[1, ] <- c(1.5, 1.5, 3, 4)
flags <- data.frame(subject = rev(rownames(tied)), exact_tie = FALSE)
flags$exact_tie[flags$subject == rownames(tied)[1L]] <- TRUE
saveRDS(tied, file.path(run$run_directory, "true_rank_order_matrix.rds"))
saveRDS(flags, file.path(run$run_directory, "input_tie_flags.rds"))
if (requireNamespace("smacof", quietly = TRUE)) {
  fit <- suppressWarnings(fit_hypercube(run$run_directory, "smacof", 2L, 1L,
                                       output_directory = tempfile("tie-fit-")))
  first <- fit$data$fit_summary$per_subject[1, ]
  stopifnot(first$input_tie, is.na(first$kendall_tau),
            nrow(fit$data$rank_order_matrix) == nrow(tied) - 1L)
}
flags$exact_tie <- TRUE
saveRDS(flags, file.path(run$run_directory, "input_tie_flags.rds"))
empty <- tryCatch(fit_hypercube(run$run_directory, "smacof", 2L, 1L), error = conditionMessage)
stopifnot(is.character(empty), grepl("no subjects with strict input rankings", empty))
