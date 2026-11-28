utils::globalVariables(c("D1", "D2", "label", "legend", "point_type"))

#' Given a fitted unfolding model, extract subjects' and objects' coordinates.
#' @param fit A soft-tau, SMACOF, standardized, or saved hypercube fit.
#' @param method Either the choice of `torch`'s `soft_tau` or `smacof`'s `unfolding()`
#' @return A list with the subjects' and objects' coordinates, as matrices.
#' @export
extract_coordinates <- function(fit, method = c("torch", "smacof")) {
  if (is.list(fit$data) && !is.null(fit$data$subjects)) fit <- fit$data
  if (missing(method)) {
    method <- if (identify_unfolding_method(fit) == "smacof") "smacof" else "torch"
  } else {
    method <- match.arg(method)
  }
  if (!is.null(fit$subjects) && !is.null(fit$objects)) {
    subjects <- as.matrix(fit$subjects)
    objects <- as.matrix(fit$objects)
  } else if (method == "smacof" && !is.null(fit$conf.row) && !is.null(fit$conf.col)) {
    subjects <- as.matrix(fit$conf.row)
    objects <- as.matrix(fit$conf.col)
  } else {
    stop("The fit must contain subject and object coordinates.", call. = FALSE)
  }
  # if missing, set default labels
  if (is.null(rownames(subjects))) {
    rownames(subjects) <- paste0("S", seq_len(nrow(subjects)))
  }
  if (is.null(rownames(objects))) {
    rownames(objects) <- paste0("O", seq_len(nrow(objects)))
  }
  validate_coordinates(subjects, objects)
  # return extracted coordinates
  list(subjects = subjects, objects = objects)
}

#' Align coordinates between two different unfolding configurations
#' @param source Coordinates to transform
#' @param target Coordinates to hold constant
#' @param scale Optional: Allow a global scale adjustment
#' @return The `source` coordinates aligned to the `target` coordinates
#' @export
align_coordinates <- function(source, target, scale = TRUE) {
  validate_coordinates(source$subjects, source$objects)
  validate_coordinates(target$subjects, target$objects)
  validate_logical(scale, "scale")
  if (ncol(source$objects) != ncol(target$objects)) {
    stop("Both configurations must have the same number of dimensions.", call. = FALSE)
  }
  shared <- intersect(rownames(source$objects), rownames(target$objects))
  if (length(shared) < 2) {
    stop("Alignment requires at least two shared objects.")
  }
  # source X,Y
  X <- source$objects[shared, , drop = FALSE]
  Y <- target$objects[shared, , drop = FALSE]
  # source X,Y average values
  X_center <- colMeans(X)
  Y_center <- colMeans(Y)
  # transform X,Y so their centers are at the origin (subtract average values)
  Xc <- sweep(X, 2, X_center)
  Yc <- sweep(Y, 2, Y_center)
  # compute the best reflection and rotation
  svd_fit <- svd(t(Xc) %*% Yc)
  rotation <- svd_fit$u %*% t(svd_fit$v)
  # if `scale==TRUE`, then compute the best global scaling factor
  scale_factor <- 1
  if (scale) {
    spread <- sum(Xc^2)
    if (spread == 0) stop("Cannot rescale a configuration with coincident shared objects.", call. = FALSE)
    scale_factor <- sum(svd_fit$d) / spread
  }
  # align the matrix as transformation
  align_matrix <- function(M) {
    aligned <- scale_factor * (sweep(M, 2, X_center) %*% rotation) +
      matrix(Y_center, nrow = nrow(M), ncol = ncol(M), byrow = TRUE)
    dimnames(aligned) <- dimnames(M)
    aligned
  }
  list(
    subjects = align_matrix(source$subjects),
    objects = align_matrix(source$objects)
  )
}

#' Convert unfolding coordinates into data frame
#' @param coordinates List with subjects and objects matrices
#' @param method Either the choice of `torch`'s `soft_tau` or `smacof`'s `unfolding()`
#' @return A data frame that is ready for plotting
#' @export
coordinates_to_data_frame <- function(coordinates, method = c("torch", "smacof")) {
  method <- match.arg(method)
  subjects <- as.data.frame(coordinates$subjects)
  objects <- as.data.frame(coordinates$objects)
  # label dimensions
  ndim <- ncol(coordinates$subjects)
  colnames(subjects) <- paste0("D", seq_len(ndim))
  colnames(objects) <- paste0("D", seq_len(ndim))
  # label subjects
  subjects$label <- rownames(coordinates$subjects)
  subjects$point_type <- "Subject"
  subjects$method <- if (method == "torch") {
    "Torch"
  } else {
    "SMACOF"
  }
  # label objects
  objects$label <- rownames(coordinates$objects)
  objects$point_type <- "Object"
  objects$method <- if (method == "torch") {
    "Torch"
  } else {
    "SMACOF"
  }
  # return data frame
  data <- rbind(subjects, objects)
  data$legend <- paste(data$method, data$point_type, sep = ": ")
  data
}

#' Plot unfolding coordinates from `torch`, `smacof`, or both
#' @param torch_fit Optional: Fitted `torch` result
#' @param smacof_fit Optional fitted `smacof` result
#' @param show One of "torch", "smacof", or "both"
#' @param align Use Procrustes alignment on the coordinates. By default, align the `torch` coordinates with the `smacof` coordinates.
#' @param label_subjects Whether to label subject points
#' @param label_objects Whether to label object points
#' @param title Optional: Title
#' @param alpha Opacity of subjects' coordinates (since sensitive)
#' @param size Size of subjects' coordinates (since sensitive)
#' @return A ggplot
#' @export
plot_coordinates <- function(torch_fit = NULL, smacof_fit = NULL,
                             show = c("torch", "smacof", "both"), align = TRUE,
                             label_subjects = FALSE, label_objects = TRUE,
                             title = NULL, size = 1, alpha = 0.35) {
  show <- match.arg(show)
  # validate inputs
  if (show %in% c("torch", "both") && is.null(torch_fit)) {
    stop("`torch_fit` is required when show='torch' or show='both'.")
  }
  if (show %in% c("smacof", "both") && is.null(smacof_fit)) {
    stop("`smacof_fit` is required when show='smacof' or show='both'.")
  }
  # validate libraries
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Install ggplot2.")
  }
  if ((label_subjects || label_objects) &&
    !requireNamespace("ggrepel", quietly = TRUE)) {
    stop("Install ggrepel.")
  }
  # extract coordinates
  if (show %in% c("torch", "both")) {
    torch_coordinates <- extract_coordinates(torch_fit, method = "torch")
  }
  if (show %in% c("smacof", "both")) {
    smacof_coordinates <- extract_coordinates(smacof_fit, method = "smacof")
  }
  # if `both` and `align==TRUE` then align `torch` to `smacof` coordinates
  if (show == "both" && align) {
    torch_coordinates <- align_coordinates(
      source = torch_coordinates,
      target = smacof_coordinates, scale = TRUE
    )
  }
  data <- list()
  # convert to data frame
  if (show %in% c("torch", "both")) {
    data$torch <- coordinates_to_data_frame(torch_coordinates, "torch")
  }
  if (show %in% c("smacof", "both")) {
    data$smacof <- coordinates_to_data_frame(smacof_coordinates, "smacof")
  }
  data <- do.call(rbind, data)
  # dimensions
  ndim <- sum(grepl("^D", names(data)))
  if (ndim != 2) {
    stop("This function only supports 2D coordinates.")
  }
  # plot coordinates
  p <- ggplot2::ggplot(data, ggplot2::aes(x = D1, y = D2)) +
    ggplot2::coord_equal(clip = "off") +
    ggplot2::geom_point(
      data = subset(data, point_type == "Subject"),
      ggplot2::aes(color = legend), size = size, alpha = alpha
    ) +
    ggplot2::geom_point(
      data = subset(data, point_type == "Object"),
      ggplot2::aes(color = legend), size = 4, stroke = 1
    ) +
    # shape codes and colors
    ggplot2::scale_color_manual(
      name = "Legend",
      labels = function(labels) sub("^Torch:", "soft-tau:", labels),
      values = c(
        "SMACOF: Object" = "#228B22",
        "SMACOF: Subject" = "#9CAF88",
        "Torch: Object" = "#000080",
        "Torch: Subject" = "#87CEEB"
      )
    ) +
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = 0.20),
      breaks = pretty, minor_breaks = ggplot2::waiver()
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = 0.20),
      breaks = pretty, minor_breaks = ggplot2::waiver()
    ) +
    ggplot2::theme(
      plot.margin = ggplot2::margin(20, 20, 20, 20),
      panel.grid.major = ggplot2::element_line(linewidth = 0.6),
      panel.grid.minor = ggplot2::element_line(linewidth = 0.3)
    ) +
    ggplot2::labs(title = title, x = "Dimension 1", y = "Dimension 2") +
    ggplot2::theme_minimal()
  # label coordinates
  if (label_objects) {
    p <- p +
      ggrepel::geom_text_repel(
        data = subset(data, point_type == "Object"),
        ggplot2::aes(label = label, color = legend),
        fontface = "bold", show.legend = FALSE, box.padding = 0.3,
        point.padding = 0.3, max.overlaps = Inf, segment.color = NA
      )
  }
  if (label_subjects) {
    p <- p +
      ggrepel::geom_text_repel(
        data = subset(data, point_type == "Subject"),
        ggplot2::aes(label = label, color = legend),
        show.legend = FALSE, size = 4, box.padding = 0.3,
        point.padding = 0.3, max.overlaps = Inf, segment.color = NA
      )
  }
  p
}
