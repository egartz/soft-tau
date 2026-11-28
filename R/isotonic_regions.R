utils::globalVariables(c(
  "Rank Order", "Status", "count", "edge_score", "label", "pair", "proportion",
  "rank_margin", "rank_order", "subject", "subject_id", "subject_name", "weight", "x", "y"
))

#' Convert a rank order matrix into a rank region string
#' @param rank_order_matrix A rank order matrix with subjects in rows and objects in columns.
#' @return A character vector of rank orders, with object IDs separated by ` > `.
#' @export
rank_order_matrix_to_regions <- function(rank_order_matrix) {
  validate_rank_order_matrix(rank_order_matrix)
  if (any(grepl(" > ", colnames(rank_order_matrix), fixed = TRUE))) {
    stop("Object IDs cannot contain the rank separator ' > '.", call. = FALSE)
  }
  # for each subject, collapse object labels into one string as a region name
  rank_order_regions <- apply(rank_order_matrix, 1, function(row) {
    paste(colnames(rank_order_matrix)[order(row)], collapse = " > ")
  })
  rank_order_regions
}

#' Launch an app to interactively model theoretical or observed subjects within isotonic regions.
#' @param objects A matrix or data frame of object coordinates.
#' @param subjects A matrix or data frame of subject coordinates, required if mode="observed".
#' @param rank_order_matrix A rank-order matrix used when
#'   `mode = "rank_order_matrix"`.
#' @param mode Whether to model "theoretical" or "observed" subject coordinates.
#' @param x_limits The x-axis limits. If NULL, limits are generated automatically.
#' @param y_limits The y-axis limits. If NULL, limits are generated automatically.
#' @param opacity A numeric length-two vector giving the minimum and maximum
#'   region opacity.
#' @param buffer Numeric buffer added around automatically-generated limits.
#' @param maximum_subjects Maximum number of theoretical subjects to generate.
#' @param animation_interval Animation speed in milliseconds.
#' @param grid_length Number of grid points per axis for approximating isotonic regions.
#' @param seed Random seed for theoretical subject generation.
#' @param title Optional Shiny app title.
#' @return A Shiny app.
#' @export
launch_isotonic_region_app <- function(objects = NULL, subjects = NULL,
                                       rank_order_matrix = NULL,
                                       mode = c(
                                         "theoretical", "observed",
                                         "rank_order_matrix"
                                       ),
                                       x_limits = NULL, y_limits = NULL,
                                       opacity = c(0.05, 0.85),
                                       buffer = 1, maximum_subjects = 1000,
                                       animation_interval = 100, grid_length = 100,
                                       seed = 1961, title = NULL) {
  mode <- match.arg(mode)
  # check packages
  required_packages <- c("shiny", "plotly", "dplyr", "tidyr", "tibble", "purrr", "gtools", "colorspace", "scales")
  missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_packages) > 0) {
    stop("Install: ", paste(missing_packages, collapse = ", "), call. = FALSE)
  }
  # check mode and input compatibility
  if (mode == "observed" && is.null(subjects)) {
    stop("For mode='observed', 'subjects' input is required.", call. = FALSE)
  }
  if (!is.null(subjects) && mode != "observed") {
    warning("`subjects` was inputted but can only be used when mode='observed'.")
  }
  if (mode == "rank_order_matrix" && is.null(rank_order_matrix)) {
    stop("For mode='rank_order_matrix', a 'rank_order_matrix' is required.", call. = FALSE)
  }
  if (!is.null(rank_order_matrix) && mode != "rank_order_matrix") {
    warning("`rank_order_matrix` was inputted but can only be used when mode='rank_order_matrix'.")
  }

  # standardize coordinates
  standardize_coordinates <- function(data, type = c("objects", "subjects")) {
    type <- match.arg(type)
    if (is.matrix(data)) {
      if (ncol(data) != 2) {
        stop("This app is designed for 2D coordinates only.", call. = FALSE)
      }
      labels <- rownames(data)
      if (type == "objects" && is.null(labels)) {
        stop("`objects` must have row names.", call. = FALSE)
      }
      if (is.null(labels)) {
        labels <- as.character(seq_len(nrow(data)))
      }
      data <- tibble::tibble(label = labels, x = as.numeric(data[, 1]), y = as.numeric(data[, 2]))
      if (type == "subjects") {
        data <- dplyr::transmute(data, subject = seq_len(nrow(data)),
                                 subject_name = label, x = x, y = y)
      }
    } else {
      data <- tibble::as_tibble(data)
      if (!all(c("x", "y") %in% names(data))) {
        stop("The coordinate dimensions must be `x` and `y`.", call. = FALSE)
      }
      if (type == "objects") {
        if (!"label" %in% names(data)) {
          stop("`objects` must include a `label` column.", call. = FALSE)
        }
        data <- data |> dplyr::transmute(label = as.character(label), x = as.numeric(x), y = as.numeric(y))
      } else {
        if (!"subject" %in% names(data)) {
          data$subject <- seq_len(nrow(data))
        }
        if (!"subject_name" %in% names(data)) {
          data$subject_name <- as.character(data$subject)
        }
        data <- data |>
          dplyr::transmute(
            subject = as.integer(subject),
            subject_name = as.character(subject_name),
            x = as.numeric(x), y = as.numeric(y)
          )
      }
    }
    if (type == "objects") {
      if (anyDuplicated(data$label)) {
        stop("Object labels must be unique.", call. = FALSE)
      }
      if (nrow(data) < 2) {
        stop("More than 1 object is required.", call. = FALSE)
      }
    }
    data
  }
  objects <- standardize_coordinates(objects, type = "objects")
  if (!is.null(subjects)) {
    subjects <- standardize_coordinates(subjects, type = "subjects")
  }
  object_coordinates <- objects |>
    tibble::column_to_rownames("label") |>
    as.matrix()
  validate_coordinates(objects = object_coordinates)
  if (any(grepl("-", rownames(object_coordinates), fixed = TRUE))) {
    stop("Object IDs cannot contain hyphens, which separate IDs in bisector labels.",
         call. = FALSE)
  }
  # make limits and title
  make_limits <- function(values, buffer = 1) {
    value_range <- range(values, na.rm = TRUE)
    if (diff(value_range) == 0) {
      value_range <- value_range + c(-1, 1)
    }
    value_range + c(-buffer, buffer)
  }
  if (is.null(x_limits)) {
    if (mode == "observed") {
      x_limits <- make_limits(c(objects$x, subjects$x), buffer = buffer)
    } else {
      x_limits <- make_limits(objects$x, buffer = buffer)
    }
  }
  if (is.null(y_limits)) {
    if (mode == "observed") {
      y_limits <- make_limits(c(objects$y, subjects$y), buffer = buffer)
    } else {
      y_limits <- make_limits(objects$y, buffer = buffer)
    }
  }
  if (is.null(title)) {
    title <- dplyr::case_when(
      mode == "theoretical" ~ "Theoretical Subjects by Isotonic Region",
      mode == "observed" ~ "Observed Subjects by Isotonic Region",
      mode == "rank_order_matrix" ~ "Observed Rank Order Distribution by Isotonic Region"
    )
  }
  # helper functions
  region_ranks <- function(subject_coordinates) {
    distances <- compute_distance_matrix(subject_coordinates, object_coordinates)
    ordered <- t(apply(distances, 1L, sort))
    margin <- apply(ordered, 1L, function(x) min(diff(x)))
    order_label <- rep("Tied distances", nrow(distances))
    strict <- margin > 0
    if (any(strict)) {
      ranks <- t(apply(distances[strict, , drop = FALSE], 1L, rank))
      colnames(ranks) <- colnames(distances)
      order_label[strict] <- rank_order_matrix_to_regions(ranks)
    }
    tibble::tibble(rank_order = order_label, rank_margin = margin)
  }

  compute_subject_rank_orders <- function(subjects) {
    coordinates <- as.matrix(subjects[c("x", "y")])
    subjects$rank_order <- region_ranks(coordinates)$rank_order
    subjects
  }
  compute_rank_order_matrix_weights <- function(rank_order_matrix, object_coordinates) {
    rank_order_matrix <- tibble::as_tibble(rank_order_matrix)
    # remove subject_id if present
    if ("subject_id" %in% names(rank_order_matrix)) {
      rank_order_matrix <- rank_order_matrix |> dplyr::select(-subject_id)
    }
    # remove subject if present
    if ("subject" %in% names(rank_order_matrix)) {
      rank_order_matrix <- rank_order_matrix |> dplyr::select(-subject)
    }
    object_labels <- rownames(object_coordinates)
    if (!all(object_labels %in% names(rank_order_matrix))) {
      stop("'rank_order_matrix' missing some object labels.", call. = FALSE)
    }
    rank_order_matrix <- rank_order_matrix |>
      dplyr::select(dplyr::all_of(object_labels)) |>
      as.matrix()
    rank_orders <- rank_order_matrix_to_regions(rank_order_matrix)
    tibble::tibble(rank_order = rank_orders) |>
      dplyr::count(rank_order, name = "weight") |>
      dplyr::mutate(
        proportion = weight / sum(weight),
        opacity = scales::rescale(weight, to = opacity, from = range(weight, na.rm = TRUE))
      )
  }
  # make bisectors
  make_bisector <- function(object_1, object_2, objects,
                            x_limits, y_limits, n_points = 1000) {
    object_1_coordinates <- objects |> dplyr::filter(label == object_1)
    object_2_coordinates <- objects |> dplyr::filter(label == object_2)
    a <- 2 * (object_2_coordinates$x - object_1_coordinates$x)
    b <- 2 * (object_2_coordinates$y - object_1_coordinates$y)
    c_value <- object_2_coordinates$x^2 + object_2_coordinates$y^2 - object_1_coordinates$x^2 - object_1_coordinates$y^2
    pair_name <- paste(object_1, object_2, sep = "-")
    if (abs(b) > 1e-10) {
      x_values <- seq(x_limits[1], x_limits[2], length.out = n_points)
      tibble::tibble(pair = pair_name, x = x_values, y = (c_value - a * x_values) / b) |>
        dplyr::filter(y >= y_limits[1], y <= y_limits[2])
    } else {
      x_constant <- c_value / a
      tibble::tibble(
        pair = pair_name, x = rep(x_constant, n_points),
        y = seq(y_limits[1], y_limits[2], length.out = n_points)
      )
    }
  }
  pairs <- utils::combn(objects$label, 2, simplify = FALSE)
  bisectors <- purrr::map_dfr(pairs, function(pair) {
    make_bisector(
      object_1 = pair[1], object_2 = pair[2],
      objects = objects, x_limits = x_limits, y_limits = y_limits,
      n_points = maximum_subjects
    )
  })
  label_padding <- 0.04 * max(diff(x_limits), diff(y_limits))
  bisector_labels <- bisectors |>
    dplyr::group_by(pair) |>
    dplyr::mutate(edge_score = pmax(abs(x / max(abs(x_limits))), abs(y / max(abs(y_limits))))) |>
    dplyr::slice_max(order_by = edge_score, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      label = sub("-", " = ", pair),
      x = pmin(pmax(x, x_limits[1] + label_padding), x_limits[2] - label_padding),
      y = pmin(pmax(y, y_limits[1] + label_padding), y_limits[2] - label_padding)
    )
  # approximate isotonic regions on grid
  region_label_grid <- tidyr::expand_grid(
    x = seq(x_limits[1], x_limits[2], length.out = grid_length),
    y = seq(y_limits[1], y_limits[2], length.out = grid_length)
  )
  region_coordinates <- region_label_grid |>
    dplyr::select(x, y) |>
    as.matrix()
  region_label_grid <- dplyr::bind_cols(region_label_grid, region_ranks(region_coordinates)) |>
    dplyr::filter(rank_margin > 0)
  if (!nrow(region_label_grid)) {
    stop("The grid contains no strict rank regions. Check the object coordinates and axis limits.",
         call. = FALSE)
  }

  if (mode == "rank_order_matrix") {
    rank_order_weights <- compute_rank_order_matrix_weights(
      rank_order_matrix = rank_order_matrix, object_coordinates = object_coordinates
    )
    region_label_grid <- region_label_grid |>
      dplyr::left_join(rank_order_weights, by = "rank_order") |>
      dplyr::mutate(
        weight = tidyr::replace_na(weight, 0),
        proportion = tidyr::replace_na(proportion, 0),
        opacity = tidyr::replace_na(opacity, 0)
      )
  } else {
    rank_order_weights <- NULL
  }
  possible_rank_orders <- sort(unique(region_label_grid$rank_order))
  show_all_orders <- nrow(object_coordinates) <= 8L
  all_rank_orders <- possible_rank_orders
  if (show_all_orders) {
    all_rank_orders <- apply(
      gtools::permutations(
        n = nrow(object_coordinates),
        r = nrow(object_coordinates),
        v = rownames(object_coordinates)
      ),
      1, paste0, collapse = " > "
    )
  }
  region_labels <- region_label_grid |>
    dplyr::group_by(rank_order) |>
    dplyr::slice_max(order_by = rank_margin, n = 1, with_ties = FALSE) |>
    dplyr::ungroup()

  rank_order_colors <- stats::setNames(colorspace::qualitative_hcl(
    n = length(possible_rank_orders), palette = "Dark 3"
  ), possible_rank_orders)
  rank_order_colors["Tied distances"] <- "#6b7280"
  # make subjects
  generate_subject_sample <- function(seed, maximum_subjects, x_limits, y_limits) {
    set.seed(seed)
    generated_subjects <- tibble::tibble(
      subject = seq_len(maximum_subjects),
      subject_name = as.character(seq_len(maximum_subjects)),
      x = stats::runif(maximum_subjects, min = x_limits[1], max = x_limits[2]),
      y = stats::runif(maximum_subjects, min = y_limits[1], max = y_limits[2])
    )
    compute_subject_rank_orders(generated_subjects)
  }
  if (mode == "observed") {
    observed_subjects <- compute_subject_rank_orders(subjects)
    maximum_subjects <- nrow(observed_subjects)
  } else if (mode == "rank_order_matrix") {
    observed_subjects <- NULL
    maximum_subjects <- 1
  } else {
    observed_subjects <- NULL
  }
  # user interface
  ui <- shiny::fluidPage(
    shiny::tags$head(
      shiny::tags$style(
        shiny::HTML("
        .control-label{font-weight:600;}
          .explanation-box{
            padding:12px;
            margin-top:15px;
            background-color:#f7f7f7;
            border:1px solid #dddddd;
            border-radius:5px;
          }
          .bottom-count{
            margin-top:12px;
            margin-bottom:20px;
            font-size:18px;
            font-weight:600;
            text-align:center;
          }
          .btn-row{
            margin-top:10px;
            margin-bottom:12px;
          }
          .table-heading{margin-top:18px;}
        ")
      )
    ),
    shiny::titlePanel(title),
    shiny::sidebarLayout(
      shiny::sidebarPanel(
        shiny::sliderInput(
          inputId = "sample_size",
          label = ifelse(mode == "theoretical", "Number of Subjects:",
            "Number of Displayed Subjects:"
          ),
          min = 1, max = maximum_subjects, value = 1, step = 1, sep = ","
        ),
        shiny::fluidRow(
          class = "btn-row", shiny::column(width = 4, shiny::actionButton(
            inputId = "play_animation", label = "Play",
            icon = shiny::icon("play"), width = "100%"
          )),
          shiny::column(width = 4, shiny::actionButton(
            inputId = "pause_animation", label = "Pause",
            icon = shiny::icon("pause"), width = "100%"
          )),
          shiny::column(width = 4, shiny::actionButton(inputId = "reset_animation", label = "Reset", icon = shiny::icon("rotate-left"), width = "100%"))
        ),
        shiny::checkboxInput(inputId = "show_bisectors", label = "Show Perpendicular Bisectors", value = TRUE),
        shiny::checkboxInput(inputId = "show_bisector_labels", label = "Label Equidistance Boundaries", value = FALSE),
        shiny::checkboxInput(inputId = "show_region_labels", label = "Label Isotonic Regions", value = TRUE),
        shiny::checkboxInput(inputId = "show_legend", label = "Show Color Legend", value = TRUE),
        if (mode == "theoretical") {
          shiny::actionButton(inputId = "new_sample", label = "Generate New Sample", icon = shiny::icon("shuffle"), width = "100%")
        },
        shiny::div(
          class = "explanation-box", shiny::tags$strong("Interpretation"),
          shiny::tags$p(
            shiny::tags$b(paste(objects$label, collapse = ", ")),
            " represent the fixed object set."
          ),
          shiny::tags$p(shiny::tags$b("The colored points"), " represent the subject set."),
          shiny::tags$p(paste(
            "A subject's Rank Order lists the objects from nearest",
            "to farthest. For example, BCDA means that B is nearest,",
            "followed by C, D, and A."
          )),
          shiny::tags$p(paste(
            "Each line labeled A = B contains ideal points that",
            "are equally distant from objects A and B."
          )),
          shiny::tags$p(paste(
            "Hover over a subject point for its coordinates and",
            "Rank Order. Click a subject to retain its information",
            "below the plot."
          ))
        )
      ),
      shiny::mainPanel(
        plotly::plotlyOutput(outputId = "isotonic_plot", height = "720px"),
        shiny::div(class = "bottom-count", shiny::textOutput(
          outputId = "sample_count_bottom", inline = TRUE
        )),
        shiny::h4("Selected Subject"),
        shiny::tableOutput(outputId = "selected_subject"),
        shiny::fluidRow(
          shiny::column(
            width = 6,
            shiny::h3(class = "table-heading", "Observed Rank Orders"),
            shiny::tableOutput(outputId = "rank_table")
          ),
          shiny::column(
            width = 6,
            shiny::h3(class = "table-heading", "Un-Observed Rank Orders"),
            shiny::tableOutput(outputId = "unobserved_table")
          )
        )
      )
    )
  )
  # server
  server <- function(input, output, session) {
    animation_running <- shiny::reactiveVal(FALSE)
    shiny::observeEvent(input$play_animation, {
      if (input$sample_size >= maximum_subjects) {
        shiny::updateSliderInput(session, "sample_size", value = 1)
      }
      animation_running(TRUE)
    })
    shiny::observeEvent(input$pause_animation, {
      animation_running(FALSE)
    })
    shiny::observeEvent(input$reset_animation, {
      animation_running(FALSE)
      shiny::updateSliderInput(session, "sample_size", value = 1)
    })
    shiny::observe({
      shiny::invalidateLater(animation_interval, session)
      if (!isTRUE(animation_running())) {
        return()
      }
      current_n <- input$sample_size
      if (current_n < maximum_subjects) {
        shiny::updateSliderInput(session, "sample_size", value = current_n + 1)
      } else {
        animation_running(FALSE)
      }
    })
    if (mode == "theoretical") {
      app_subjects <- shiny::eventReactive(input$new_sample,
        {
          generate_subject_sample(
            seed = seed + input$new_sample,
            maximum_subjects = maximum_subjects,
            x_limits = x_limits, y_limits = y_limits
          )
        },
        ignoreNULL = FALSE
      )
    } else if (mode == "observed") {
      app_subjects <- shiny::reactive({
        observed_subjects
      })
    } else {
      app_subjects <- shiny::reactive({
        tibble::tibble(
          subject = integer(),
          subject_name = character(),
          x = double(), y = double(),
          rank_order = character()
        )
      })
    }
    displayed_subjects <- shiny::reactive({
      app_subjects() |>
        dplyr::slice_head(n = input$sample_size)
    })
    output$sample_count_bottom <- shiny::renderText({
      paste0(input$sample_size, " subject", ifelse(input$sample_size == 1, "", "s"), " displayed")
    })

    output$isotonic_plot <- plotly::renderPlotly({
      current_subjects <- displayed_subjects()
      p <- plotly::plot_ly(source = "subjects")
      if (isTRUE(input$show_bisectors)) {
        for (pair_name in unique(bisectors$pair)) {
          current_line <- bisectors |> dplyr::filter(pair == pair_name)
          p <- p |>
            plotly::add_lines(
              data = current_line, x = ~x, y = ~y, inherit = FALSE,
              line = list(color = "rgba(75,75,75,0.82)", width = 1.5),
              hoverinfo = "none", showlegend = FALSE, name = pair_name
            )
        }
      }

      if (isTRUE(input$show_bisectors) &&
        isTRUE(input$show_bisector_labels)) {
        p <- p |>
          plotly::add_text(
            data = bisector_labels, x = ~x, y = ~y, text = ~label, inherit = FALSE,
            textfont = list(size = 11, color = "rgb(55,55,55)"),
            textposition = "middle center", hoverinfo = "none",
            showlegend = FALSE, name = "Equidistance Boundaries"
          )
      }
      if (isTRUE(input$show_region_labels)) {
        p <- p |>
          plotly::add_text(
            data = region_labels, x = ~x, y = ~y, text = ~rank_order, inherit = FALSE,
            textfont = list(size = 11, color = "rgba(15,15,15,0.92)"),
            textposition = "middle center", hoverinfo = "none",
            showlegend = FALSE, name = "Isotonic Regions"
          )
      }
      if (mode != "rank_order_matrix") {
        for (current_order in unique(current_subjects$rank_order)) {
          current_group <- current_subjects |> dplyr::filter(rank_order == current_order)
          if (nrow(current_group) == 0) {
            next
          }
          p <- p |>
            plotly::add_markers(
              data = current_group, x = ~x, y = ~y, key = current_group$subject, inherit = FALSE,
              marker = list(
                size = 5, opacity = 0.90,
                color = unname(if (current_order %in% names(rank_order_colors)) rank_order_colors[current_order] else "#6b7280"),
                line = list(width = 0)
              ),
              text = ~ paste0(
                "<b>Subject ", subject_name, "</b>",
                "<br>Rank Order: ", rank_order,
                "<br>Dimension 1: ", round(x, 3),
                "<br>Dimension 2: ", round(y, 3)
              ),
              name = current_order, legendgroup = current_order
            )
        }
      }

      if (mode == "rank_order_matrix") {
        weighted_grid <- region_label_grid |>
          dplyr::filter(weight > 0) |>
          dplyr::mutate(
            rgba_color = scales::alpha(unname(rank_order_colors[rank_order]), opacity),
            hover_label = paste0(
              "<b>Rank Order: ", rank_order, "</b>",
              "<br>Count: ", weight,
              "<br>Proportion: ", scales::percent(proportion, accuracy = 0.1)
            )
          )
        p <- p |>
          plotly::add_markers(
            data = weighted_grid, x = ~x, y = ~y, inherit = FALSE,
            marker = list(size = 7, color = ~rgba_color, line = list(width = 0)),
            text = ~hover_label, hoverinfo = "text", showlegend = FALSE, name = "Observed Weight"
          )
      }
      p <- p |>
        plotly::add_trace(
          data = objects, x = ~x, y = ~y, type = "scatter", mode = "markers+text", inherit = FALSE,
          marker = list(size = 18, color = "white", line = list(color = "black", width = 1.5)),
          text = ~label, textfont = list(size = 12, color = "black", family = "Arial Black"),
          textposition = "middle center",
          hovertext = ~ paste0(
            "<b>Object ", label, "</b>",
            "<br>Dimension 1: ", round(x, 3),
            "<br>Dimension 2: ", round(y, 3)
          ),
          hoverinfo = "text", showlegend = FALSE, name = "Objects"
        )
      p |>
        plotly::layout(
          title = list(text = ""),
          xaxis = list(
            title = "Dimension 1", range = x_limits,
            autorange = FALSE, fixedrange = FALSE, zeroline = FALSE
          ),
          yaxis = list(
            title = "Dimension 2", range = y_limits,
            autorange = FALSE, fixedrange = FALSE, zeroline = FALSE,
            scaleanchor = "x", scaleratio = 1
          ),
          hovermode = "closest",
          legend = list(title = list(text = "Rank Order"), itemsizing = "constant"),
          margin = list(l = 70, r = 30, b = 70, t = 90)
        ) |>
        plotly::config(
          displaylogo = FALSE, scrollZoom = TRUE, responsive = TRUE,
          modeBarButtonsToRemove = c("autoScale2d", "lasso2d", "select2d")
        ) |>
        plotly::event_register("plotly_click")
    })
    output$selected_subject <- shiny::renderTable({
      if (is.null(input[["plotly_click-subjects"]])) {
        return(tibble::tibble(Message = "Click on a subject to display its information."))
      }
      click <- plotly::event_data("plotly_click", source = "subjects")
      if (is.null(click) || is.null(click$key)) {
        return(tibble::tibble(Message = "Click on a subject to display its information."))
      }
      selected_id <- suppressWarnings(as.integer(click$key))
      if (is.na(selected_id)) {
        return(tibble::tibble(Message = "Click on a subject to display its information."))
      }
      selected_subject <- displayed_subjects() |> dplyr::filter(subject == selected_id)
      if (nrow(selected_subject) == 0) {
        return(tibble::tibble(Message = "The selected subject is not displayed."))
      }
      selected_subject |> dplyr::transmute(
        Subject = subject_name,
        `Rank Order` = rank_order,
        `Dimension 1` = round(x, 3),
        `Dimension 2` = round(y, 3)
      )
    })

    output$rank_table <- shiny::renderTable({
      displayed_subjects() |>
        dplyr::count(rank_order, name = "count") |>
        dplyr::mutate(
          proportion = count / sum(count),
          proportion = scales::percent(proportion, accuracy = 0.1)
        ) |>
        dplyr::arrange(dplyr::desc(count), rank_order) |>
        dplyr::rename(`Rank Order` = rank_order, Count = count, Proportion = proportion)
    })

    output$unobserved_table <- shiny::renderTable({
      if (!show_all_orders) {
        return(tibble::tibble(Message = "Full enumeration is available for up to eight objects."))
      }
      observed_orders <- unique(displayed_subjects()$rank_order)
      unobserved_orders <- setdiff(all_rank_orders, observed_orders)

      if (length(unobserved_orders) == 0) {
        return(tibble::tibble(Message = paste0(
          "All ", length(all_rank_orders),
          " Rank Orders are observed."
        )))
      }
      tibble::tibble(
        `Rank Order` = unobserved_orders,
        Status = dplyr::case_when(
          unobserved_orders %in% possible_rank_orders ~
            "Represented on the grid and unobserved in this sample",
          TRUE ~ "Not detected on the grid"
        )
      ) |>
        dplyr::arrange(Status, `Rank Order`)
    })
  }
  shiny::shinyApp(ui = ui, server = server)
}
