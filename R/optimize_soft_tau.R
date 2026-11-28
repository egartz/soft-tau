#' Given some unfolding configuration, compute a soft Kendall's tau loss
#' @param subjects A torch tensor of subjects' coordinates.
#' @param objects A torch tensor of objects' coordinates.
#' @param signs_tensor A tensor of "target" pairwise signs. Each indicates the desired direction of a pairwise distance difference.
#' @param pairs A matrix enumerating all of the pairs of objects to compare.
#' @param margin The required separation between pairwise distance to be validated as correct.
#' @param alpha The steepness or smoothness of the softplus, exponential, and
#' sigmoid activations. It is not used by hinge or squared-hinge loss.
#' @param activation The choice of activation function. It may be "softplus","hinge","squared_hinge", "exp", or "sigmoid".
#' @return A list containing the mean pairwise soft-tau `loss` and the
#' subject-level mean losses in `subject_loss`.
#' @export
soft_tau_loss <- function(subjects, objects, signs_tensor, idx1, idx2, margin = 0, alpha = 1,
                          activation = c("softplus", "hinge", "squared_hinge", "exp", "sigmoid")) {
  activation <- match.arg(activation)
  distances <- torch::torch_cdist(subjects, objects, p = 2)
  distance_differences <- compute_pairwise_distance_differences(distances, idx1, idx2)

  agreement <- signs_tensor * distance_differences
  penalty <- margin - agreement

  if (activation == "softplus") {
    pairwise_loss <- torch::nnf_softplus(alpha * penalty) / alpha
  } else if (activation == "hinge") {
    pairwise_loss <- torch::torch_clamp(penalty, min = 0)
  } else if (activation == "squared_hinge") {
    pairwise_loss <- torch::torch_clamp(penalty, min = 0)^2
  } else if (activation == "exp") {
    pairwise_loss <- torch::torch_exp(alpha * penalty)
  } else if (activation == "sigmoid") {
    pairwise_loss <- torch::torch_sigmoid(alpha * penalty)
  }
  subject_loss <- torch::torch_mean(pairwise_loss, dim = 2)
  loss <- torch::torch_mean(subject_loss)
  list(loss = loss, subject_loss = subject_loss)
}

#' Given some unfolding configuration, optimize for a soft Kendall's tau loss
#' @param rank_order_matrix A matrix of observed rank orders, with subjects as rows and objects as columns.
#' @param ndim The number of latent dimensions for the unfolding configuration.
#' @param seed Integer random seed used to initialize the coordinates.
#' @param learning_rate The Adam optimizer learning rate. Default to `0.05`.
#' @param steps The number of gradient descent steps. Default to `1000`.
#' @param activation The choice of activation function.
#' It may be "softplus","hinge","squared_hinge", "exp", or "sigmoid".
#' @param margin The required separation between pairwise distance to be
#' validated as correct. Default to `0`.
#' @param alpha The steepness or smoothness of the softplus, exponential, and
#' sigmoid activations. It is not used by hinge or squared-hinge loss.
#' @param verbose  Logical. If `TRUE`, print optimization progress messages.
#'  If `FALSE`, suppress all progress messages.
#' @param history_every A positive integer value. The number of optimization
#' steps between stored checkpoints. Loss and Kendall's tau are evaluated after
#' the same update. The first and last steps are always stored.
#' @return A list containing:
#' \describe{
#'   \item{method}{The fitting method, `"soft_tau"`.}
#'   \item{settings}{The optimization settings.}
#'   \item{subjects}{The optimized subject-coordinate matrix.}
#'   \item{objects}{The optimized object-coordinate matrix.}
#'   \item{loss}{The final mean loss.}
#'   \item{subject_loss}{The final subject-level mean losses.}
#'   \item{history}{The stored optimization-loss history.}
#' }
#' @export
optimize_soft_tau <- function(rank_order_matrix, ndim = 2, seed = 1,
                              activation = c("softplus", "hinge", "squared_hinge", "exp", "sigmoid"),
                              margin = 0, alpha = 1, learning_rate = 0.05, steps = 1000,
                              verbose = TRUE, history_every = 100) {
  activation <- match.arg(activation)
  validate_rank_order_matrix(rank_order_matrix)
  validate_integer(ndim, "ndim", minimum = 1L)
  validate_integer(seed, "seed")
  validate_integer(steps, "steps", minimum = 1L)
  validate_integer(history_every, "history_every", minimum = 1L)
  validate_real_number(learning_rate, "learning_rate", minimum = 0, minimum_inclusive = FALSE)
  validate_logical(verbose, "verbose")
  validate_activation(activation, margin, alpha)
  history_every <- as.integer(history_every)

  if (is.null(rownames(rank_order_matrix))) {
    rownames(rank_order_matrix) <- paste0("S", seq_len(nrow(rank_order_matrix)))
  }

  target <- compute_pairwise_signs(rank_order_matrix)
  signs_tensor <- torch::torch_tensor(target$signs, dtype = torch::torch_float())
  pairs <- target$pairs

  # convert indices to LongTensors
  idx1 <- torch::torch_tensor(pairs[1L, ], dtype = torch::torch_long())
  idx2 <- torch::torch_tensor(pairs[2L, ], dtype = torch::torch_long())

  n_subjects <- nrow(rank_order_matrix)
  n_objects <- ncol(rank_order_matrix)

  torch::torch_manual_seed(seed)
  subjects <- torch::torch_randn(n_subjects, ndim, requires_grad = TRUE)
  objects <- torch::torch_randn(n_objects, ndim, requires_grad = TRUE)
  optimizer <- torch::optim_adam(list(subjects, objects), lr = learning_rate)

  scheduled_steps <- if (history_every <= steps) {
    seq.int(from = history_every, to = steps, by = history_every)
  } else {
    integer(0)
  }
  keep <- sort(unique(c(1L, scheduled_steps, steps)))
  history <- data.frame(step = integer(length(keep)),
                        loss = numeric(length(keep)),
                        mean_kendall_tau = numeric(length(keep)))
  history_index <- 0L

  if (verbose) message("activation=", activation)

  for (step in seq_len(steps)) {
    optimizer$zero_grad()

    out <- soft_tau_loss(
      subjects = subjects, objects = objects,
      signs_tensor = signs_tensor, idx1 = idx1, idx2 = idx2,
      margin = margin, alpha = alpha, activation = activation
    )

    out$loss$backward()
    optimizer$step()

    torch::with_no_grad({
      all_coordinates <- torch::torch_cat(list(subjects, objects), dim = 1)
      center <- torch::torch_mean(all_coordinates, dim = 1, keepdim = TRUE)
      subjects$sub_(center)
      objects$sub_(center)
    })

    if (step %in% keep) {
      history_index <- history_index + 1L
      torch::with_no_grad({
        checkpoint <- soft_tau_loss(
          subjects = subjects, objects = objects,
          signs_tensor = signs_tensor, idx1 = idx1, idx2 = idx2,
          margin = margin, alpha = alpha, activation = activation
        )
        loss_value <- as.numeric(checkpoint$loss$item())
        if (!is.finite(loss_value)) {
          stop(paste0("A non-finite loss at step ", step, "."), call. = FALSE)
        }
        history$step[history_index] <- step
        history$loss[history_index] <- loss_value
        history$mean_kendall_tau[history_index] <- tryCatch(
          evaluate_rank_recovery(
            rank_order_matrix,
            coordinates_to_rank_order_matrix(
              structure(
                as.matrix(torch::as_array(subjects)),
                dimnames = list(rownames(rank_order_matrix), paste0("D", seq_len(ndim)))
              ),
              structure(
                as.matrix(torch::as_array(objects)),
                dimnames = list(colnames(rank_order_matrix), paste0("D", seq_len(ndim)))
              )
            )
          )$summary$mean_tau,
          error = function(e) NA_real_
        )
      })
      if (verbose) {
        message("step=", step, " loss=", format(round(loss_value, 4), nsmall = 4))
      }
    }
  }
  history <- history[seq_len(history_index), , drop = FALSE]
  # The last step is always a checkpoint.
  torch::with_no_grad({
    final_subject_loss <- as.numeric(torch::as_array(checkpoint$subject_loss))
    final_subjects <- as.matrix(torch::as_array(subjects))
    final_objects <- as.matrix(torch::as_array(objects))
  })
  final_loss <- history$loss[history_index]

  names(final_subject_loss) <- rownames(rank_order_matrix)
  dimnames(final_subjects) <- list(rownames(rank_order_matrix), paste0("D", seq_len(ndim)))
  dimnames(final_objects) <- list(colnames(rank_order_matrix), paste0("D", seq_len(ndim)))

  settings <- list(
    ndim = ndim, seed = seed, activation = activation, margin = margin,
    alpha = alpha, learning_rate = learning_rate, steps = steps,
    verbose = verbose, history_every = history_every
  )

  list(
    method = "soft_tau", settings = settings, subjects = final_subjects,
    objects = final_objects, loss = final_loss, subject_loss = final_subject_loss,
    history = history
  )
}
