# ==============================================================================
# SEC Visualization Functions
#
# Publication-ready plots for SEC/GPC analysis results
# ==============================================================================

#' @importFrom tidyr pivot_wider pivot_longer
NULL

# ==============================================================================
# sec_results Class
# ==============================================================================

#' Create SEC Results Object
#'
#' Constructor for the `sec_results` class, which wraps processed SEC/GPC data
#' and enables ggplot2's `autoplot()` functionality for automatic visualization.
#'
#' @param data A data frame containing processed SEC results with measure columns.
#'   Typically the output from `bake()` on a prepped SEC recipe.
#' @param sample_id Optional. Column name containing sample identifiers.
#'   If `NULL`, auto-detection is attempted.
#'
#' @return An object of class `sec_results` (inherits from `tbl_df`).
#'
#' @details
#' The `sec_results` class provides a unified interface for SEC/GPC data that
#' enables:
#' \itemize{
#'   \item Automatic plot selection via `autoplot()`
#'   \item Integration with ggplot2 theming
#'   \item Summary statistics access
#' }
#'
#' **Expected Data Structure:**
#' The input data should contain measure columns (list columns with `location`
#' and `value` components). Common measure columns include:
#' \itemize{
#'   \item `ri`, `uv`, `mals` - Detector signals
#'   \item `mw` - Molecular weight from calibration
#'   \item `concentration` - Concentration profile
#'   \item `intrinsic_visc` - Intrinsic viscosity
#'   \item `rg` - Radius of gyration
#' }
#'
#' @family sec-visualization
#' @export
#'
#' @examples
#' library(ggplot2)
#' library(recipes)
#' library(measure)
#'
#' # Two polystyrene samples
#' runs <- subset(sec_triple_detect, sample_id %in% c("PS-50K", "PS-100K"))
#' standards <- data.frame(
#'   retention = sec_ps_standards$retention_time,
#'   log_mw = sec_ps_standards$log_mp
#' )
#'
#' # Baseline, integration limits and a molecular weight for each reading
#' processed <- recipe(ri_signal + elution_time ~ sample_id, data = runs) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(elution_time),
#'     col_name = "ri"
#'   ) |>
#'   step_sec_baseline(measures = "ri") |>
#'   step_sec_integration_window(measures = "ri") |>
#'   step_sec_conventional_cal(standards = standards, extrapolation = "none") |>
#'   step_sec_mw_averages(measures = "ri") |>
#'   prep() |>
#'   bake(new_data = NULL)
#'
#' # Wrap as sec_results
#' results <- sec_results(processed, sample_id = "sample_id")
#' results
#'
#' # Use autoplot for automatic visualization
#' autoplot(results)
#' autoplot(results, type = "mwd")
sec_results <- function(data, sample_id = NULL) {
  if (!is.data.frame(data)) {
    cli::cli_abort("{.arg data} must be a data frame.")
  }

  # Validate that we have measure columns
  measure_cols <- find_measure_cols(data)
  if (length(measure_cols) == 0) {
    cli::cli_abort(
      c(
        "No measure columns found in {.arg data}.",
        "i" = "SEC results should contain processed measure columns.",
        "i" = "Use {.fn bake} on a prepped SEC recipe to create processed data."
      )
    )
  }

  # Auto-detect sample_id if not provided
  if (is.null(sample_id)) {
    potential_ids <- c("sample_id", "sample", "id", "sample_name", "name")
    for (col in potential_ids) {
      if (col %in% names(data)) {
        sample_id <- col
        break
      }
    }
  } else {
    # Validate explicit sample_id exists
    if (!sample_id %in% names(data)) {
      cli::cli_abort(
        c(
          "Column {.val {sample_id}} not found in {.arg data}.",
          "i" = "Available columns: {.val {names(data)}}"
        )
      )
    }
  }

  # Construct the object
  new_sec_results(data, sample_id = sample_id, measure_cols = measure_cols)
}

#' Low-level constructor for sec_results
#' @noRd
new_sec_results <- function(
  x,
  sample_id = NULL,
  measure_cols = character()
) {
  stopifnot(is.data.frame(x))

  structure(
    tibble::as_tibble(x),
    class = c("sec_results", class(tibble::tibble())),
    sample_id = sample_id,
    measure_cols = measure_cols
  )
}

#' @export
print.sec_results <- function(x, ...) {
  sample_id_col <- attr(x, "sample_id")
  measure_cols <- attr(x, "measure_cols")

  cli::cli_h1("SEC Analysis Results")
  cli::cli_bullets(
    c(
      "*" = "Samples: {nrow(x)}",
      "*" = "Measure columns: {.val {measure_cols}}",
      "*" = "Sample ID column: {.val {sample_id_col %||% 'none'}}"
    )
  )
  cli::cli_text("")

  # Print as tibble
  NextMethod()
}

# ==============================================================================
# autoplot Method
# ==============================================================================

#' Automatic Plot for SEC Results
#'
#' Creates a ggplot2 visualization appropriate for SEC/GPC analysis results.
#' Automatically selects the best plot type based on available data, or
#' allows explicit selection via the `type` argument.
#'
#' @param object An `sec_results` object created by [sec_results()].
#' @param type Type of plot to create. One of:
#'   - `"auto"`: Automatically detect best plot type (default)
#'   - `"chromatogram"`: Basic chromatogram (signal vs time)
#'   - `"mwd"`: Molecular weight distribution
#'   - `"conformation"`: Rg-MW or eta-MW scaling plot
#'   - `"composition"`: UV/RI ratio or composition plot
#' @param overlay_mw Logical. For chromatogram plots, overlay molecular weight
#'   on secondary y-axis? Default is `TRUE` when MW data is available.
#' @param detectors Character vector of detector columns to plot for
#'   multi-detector overlays. Default is `c("ri", "uv", "mals")`.
#' @param log_scale Character. Apply log scale to axes. Options:
#'   - `"x"`: Log scale on x-axis (default for MWD plots)
#'   - `"y"`: Log scale on y-axis
#'   - `"both"`: Log scale on both axes
#'   - `"none"`: No log scaling
#' @param ... Additional arguments passed to the underlying plot function.
#'
#' @return A ggplot2 object.
#'
#' @details
#' When `type = "auto"` (default), the plot type is selected based on
#' available data:
#' \enumerate{
#'   \item If `mw` column present: MWD plot
#'   \item If multiple detectors: Multi-detector overlay
#'   \item Otherwise: Basic chromatogram
#' }
#'
#' The resulting ggplot2 object can be further customized with standard
#' ggplot2 functions like `+ theme_bw()` or `+ labs()`.
#'
#' @family sec-visualization
#' @export
#'
#' @examples
#' library(ggplot2)
#' library(recipes)
#' library(measure)
#'
#' # Two polystyrene samples
#' runs <- subset(sec_triple_detect, sample_id %in% c("PS-50K", "PS-100K"))
#' standards <- data.frame(
#'   retention = sec_ps_standards$retention_time,
#'   log_mw = sec_ps_standards$log_mp
#' )
#'
#' # Baseline, integration limits and a molecular weight for each reading
#' processed <- recipe(ri_signal + elution_time ~ sample_id, data = runs) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(elution_time),
#'     col_name = "ri"
#'   ) |>
#'   step_sec_baseline(measures = "ri") |>
#'   step_sec_integration_window(measures = "ri") |>
#'   step_sec_conventional_cal(standards = standards, extrapolation = "none") |>
#'   step_sec_mw_averages(measures = "ri") |>
#'   prep() |>
#'   bake(new_data = NULL)
#'
#' # Create sec_results object
#' results <- sec_results(processed)
#'
#' # Auto-detect best plot type
#' autoplot(results)
#'
#' # Specific plot types
#' autoplot(results, type = "chromatogram", normalize = TRUE)
#' autoplot(results, type = "mwd", show_averages = TRUE)
#'
#' # Customize with ggplot2
#' autoplot(results, type = "mwd") +
#'   theme_classic() +
#'   labs(title = "Molecular Weight Distribution")
autoplot.sec_results <- function(
  object,
  type = c("auto", "chromatogram", "mwd", "conformation", "composition"),
  overlay_mw = TRUE,
  detectors = c("ri", "uv", "mals"),
  log_scale = c("x", "none", "y", "both"),
  ...
) {
  check_ggplot2_available()

  type <- match.arg(type)
  log_scale <- match.arg(log_scale)

  # Get measure columns from attributes
  measure_cols <- attr(object, "measure_cols")
  sample_id <- attr(object, "sample_id")

  if (is.null(measure_cols) || length(measure_cols) == 0) {
    measure_cols <- find_measure_cols(object)
  }

  # Auto-detect plot type
  if (type == "auto") {
    type <- detect_plot_type(measure_cols)
  }

  # Dispatch to appropriate plot function
  p <- switch(
    type,
    "chromatogram" = autoplot_chromatogram(
      object,
      sample_id = sample_id,
      overlay_mw = overlay_mw,
      detectors = detectors,
      ...
    ),
    "mwd" = autoplot_mwd(
      object,
      sample_id = sample_id,
      log_scale = log_scale,
      ...
    ),
    "conformation" = autoplot_conformation(
      object,
      sample_id = sample_id,
      ...
    ),
    "composition" = autoplot_composition(
      object,
      sample_id = sample_id,
      ...
    ),
    cli::cli_abort("Unknown plot type: {.val {type}}")
  )

  p
}

#' Detect best plot type based on available measures
#' @noRd
detect_plot_type <- function(measure_cols) {
  # Check for MW-related columns -> MWD plot
  if ("mw" %in% measure_cols) {
    return("mwd")
  }

  # Check for conformation data -> conformation plot
  if ("rg" %in% measure_cols || "intrinsic_visc" %in% measure_cols) {
    return("conformation")
  }

  # Check for composition data
  if ("composition" %in% measure_cols || "uv_ri_ratio" %in% measure_cols) {
    return("composition")
  }

  # Default to chromatogram
  "chromatogram"
}

#' Internal: Chromatogram plot for autoplot
#' @noRd
autoplot_chromatogram <- function(
  object,
  sample_id = NULL,
  overlay_mw = TRUE,
  detectors = c("ri", "uv", "mals"),
  ...
) {
  measure_cols <- attr(object, "measure_cols") %||% find_measure_cols(object)

  # Find available detectors
  available_detectors <- intersect(detectors, measure_cols)

  if (length(available_detectors) == 0) {
    # Use first available measure
    available_detectors <- measure_cols[1]
  }

  if (length(available_detectors) > 1) {
    # Multi-detector overlay
    plot_sec_multidetector(
      object,
      detectors = available_detectors,
      sample_id = sample_id,
      ...
    )
  } else {
    # Single detector chromatogram
    plot_sec_chromatogram(
      object,
      measures = available_detectors,
      sample_id = sample_id,
      ...
    )
  }
}

#' Internal: MWD plot for autoplot
#' @noRd
autoplot_mwd <- function(object, sample_id = NULL, log_scale = "x", ...) {
  # Use existing MWD plot function
  p <- plot_sec_mwd(
    object,
    sample_id = sample_id,
    log_mw = log_scale %in% c("x", "both"),
    ...
  )

  # Apply y log scale if requested
  if (log_scale %in% c("y", "both")) {
    p <- p + ggplot2::scale_y_log10()
  }

  p
}

#' Internal: Conformation plot for autoplot
#' @noRd
autoplot_conformation <- function(object, sample_id = NULL, ...) {
  measure_cols <- attr(object, "measure_cols") %||% find_measure_cols(object)

  # Determine conformation plot type
  if ("rg" %in% measure_cols && "mw" %in% measure_cols) {
    type <- "rg_mw"
  } else if ("intrinsic_visc" %in% measure_cols && "mw" %in% measure_cols) {
    type <- "eta_mw"
  } else if ("rh" %in% measure_cols && "mw" %in% measure_cols) {
    type <- "rh_mw"
  } else {
    cli::cli_abort(
      c(
        "Cannot create conformation plot.",
        "i" = "Need both MW and conformation data (rg, intrinsic_visc, or rh).",
        "i" = "Available measures: {.val {measure_cols}}"
      )
    )
  }

  plot_sec_conformation(
    object,
    type = type,
    sample_id = sample_id,
    ...
  )
}

#' Internal: Composition plot for autoplot
#' @noRd
autoplot_composition <- function(object, sample_id = NULL, ...) {
  measure_cols <- attr(object, "measure_cols") %||% find_measure_cols(object)

  # Check for composition column
  comp_col <- NULL
  if ("composition" %in% measure_cols) {
    comp_col <- "composition"
  } else if ("uv_ri_ratio" %in% measure_cols) {
    comp_col <- "uv_ri_ratio"
  }

  if (is.null(comp_col)) {
    cli::cli_abort(
      c(
        "Cannot create composition plot.",
        "i" = "Need composition or uv_ri_ratio measure column.",
        "i" = "Available measures: {.val {measure_cols}}"
      )
    )
  }

  # Use chromatogram plot for composition
  plot_sec_chromatogram(
    object,
    measures = comp_col,
    sample_id = sample_id,
    y_label = if (comp_col == "composition") "Composition" else "UV/RI Ratio",
    ...
  )
}

#' Plot SEC Chromatogram
#'
#' Creates a chromatogram plot from SEC data showing detector signal vs
#' elution time/volume.
#'
#' @param data A data frame containing SEC results with measure columns,
#'   or a tibble from [measure_sec_slice_table()].
#' @param measures Character vector of measure column names to plot.
#'   If `NULL`, plots all measure columns found.
#' @param sample_id Column name containing sample identifiers. If `NULL`,
#'   attempts to auto-detect or uses row numbers.
#' @param x_label Label for x-axis. Default is "Elution Time (min)".
#' @param y_label Label for y-axis. Default is "Signal".
#' @param normalize Logical. Normalize signals to 0-1 range for comparison?
#'   Default is `FALSE`.
#' @param facet_by How to facet the plot. One of:
#'   - `"none"`: All on single plot (default)
#'   - `"measure"`: Separate panel per detector/measure
#'   - `"sample"`: Separate panel per sample
#' @param color_by What to map to color aesthetic. One of `"sample"` (default)
#'   or `"measure"`.
#' @param ... Additional arguments passed to [ggplot2::geom_line()].
#'
#' @return A ggplot2 object.
#'
#' @details
#' This is the fundamental SEC visualization showing raw or processed
#' chromatographic data. Works with both:
#' - Processed recipe output (data frames with measure_list columns)
#' - Slice tables from [measure_sec_slice_table()]
#'
#' @family sec-visualization
#' @export
#'
#' @examples
#' \dontrun{
#' library(recipes)
#' library(measure)
#'
#' # Process SEC data
#' processed <- recipe(~., data = sec_triple_detect) |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(elution_time),
#'     col_name = "ri"
#'   ) |>
#'   step_sec_baseline(measures = "ri") |>
#'   prep() |>
#'   bake(new_data = NULL)
#'
#' # Basic chromatogram
#' plot_sec_chromatogram(processed, measures = "ri")
#'
#' # Normalized overlay of multiple samples
#' plot_sec_chromatogram(processed, measures = "ri", normalize = TRUE)
#'
#' # Faceted by sample
#' plot_sec_chromatogram(processed, facet_by = "sample")
#' }
plot_sec_chromatogram <- function(
  data,
  measures = NULL,

  sample_id = NULL,
  x_label = "Elution Time (min)",
  y_label = "Signal",
  normalize = FALSE,
  facet_by = c("none", "measure", "sample"),
  color_by = c("sample", "measure"),
  ...
) {
  check_ggplot2_available()

  facet_by <- match.arg(facet_by)
  color_by <- match.arg(color_by)

  # Convert to slice table if needed
  slice_data <- prepare_plot_data(
    data,
    measures = measures,
    sample_id = sample_id
  )

  if (nrow(slice_data) == 0) {
    cli::cli_abort("No data to plot after extraction.")
  }

  # Normalize if requested
  if (normalize) {
    slice_data <- slice_data |>
      dplyr::group_by(.data$sample_id, .data$measure) |>
      dplyr::mutate(
        value = (.data$value - min(.data$value, na.rm = TRUE)) /
          (max(.data$value, na.rm = TRUE) -
            min(.data$value, na.rm = TRUE) +
            1e-10)
      ) |>
      dplyr::ungroup()
    y_label <- paste0(y_label, " (normalized)")
  }

  # Build the plot
  if (color_by == "sample") {
    p <- ggplot2::ggplot(
      slice_data,
      ggplot2::aes(
        x = .data$location,
        y = .data$value,
        color = .data$sample_id,
        group = interaction(.data$sample_id, .data$measure)
      )
    )
  } else {
    p <- ggplot2::ggplot(
      slice_data,
      ggplot2::aes(
        x = .data$location,
        y = .data$value,
        color = .data$measure,
        group = interaction(.data$sample_id, .data$measure)
      )
    )
  }

  p <- p +
    ggplot2::geom_line(...) +
    ggplot2::labs(x = x_label, y = y_label) +
    ggplot2::theme_minimal()

  # Add faceting
  if (facet_by == "measure") {
    p <- p + ggplot2::facet_wrap(~measure, scales = "free_y")
  } else if (facet_by == "sample") {
    p <- p + ggplot2::facet_wrap(~sample_id, scales = "free_y")
  }

  p
}

#' Plot Molecular Weight Distribution
#'
#' Creates a molecular weight distribution (MWD) plot showing differential
#' or cumulative distribution.
#'
#' @param data A data frame containing SEC results with calibrated MW data.
#' @param mw_col Name of the molecular weight measure column. Default is `"mw"`.
#'   Values can be log10 or absolute. The scale recorded by the calibration or
#'   scattering step is used. Without a record, a column whose values are all
#'   below 20 is read as log10.
#' @param concentration_col Name of the concentration/signal column used for
#'   weighting. If `NULL`, uses the signal that the molecular weights were
#'   calculated from, or else the first measure column that does not hold
#'   molecular weights.
#' @param sample_id Column name containing sample identifiers.
#' @param type Type of distribution to plot:
#'   - `"differential"`: dW/d(log M) vs log M (default)
#'   - `"cumulative"`: Cumulative weight fraction vs log M
#'   - `"both"`: Both on faceted plot
#' @param show_averages Logical. Show vertical lines for Mn, Mw, Mz?
#'   Default is `TRUE`. Requires these columns to be present in data.
#' @param log_mw Logical. Use log10(MW) on x-axis? Default is `TRUE`.
#' @param x_label Label for x-axis. Default is auto-generated based on `log_mw`.
#' @param y_label Label for y-axis. Default is auto-generated based on `type`.
#' @param ... Additional arguments passed to [ggplot2::geom_line()].
#'
#' @return A ggplot2 object.
#'
#' @details
#' The MWD plot is the standard way to visualize polymer molecular weight
#' distributions. The differential distribution (dW/d log M) shows the
#' weight fraction of polymer at each molecular weight. Each curve covers the
#' integration window and leaves out the excluded regions recorded in `data`,
#' as [step_sec_mw_distribution()] does.
#'
#' When `show_averages = TRUE`, vertical dashed lines are added for:
#' - Mn (number-average): leftmost
#' - Mw (weight-average): middle
#' - Mz (z-average): rightmost
#'
#' @family sec-visualization
#' @export
#'
#' @examples
#' library(recipes)
#' library(measure)
#'
#' # Two polystyrene samples
#' runs <- subset(sec_triple_detect, sample_id %in% c("PS-50K", "PS-100K"))
#' standards <- data.frame(
#'   retention = sec_ps_standards$retention_time,
#'   log_mw = sec_ps_standards$log_mp
#' )
#'
#' # Baseline, integration limits and a molecular weight for each reading
#' processed <- recipe(ri_signal + elution_time ~ sample_id, data = runs) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(elution_time),
#'     col_name = "ri"
#'   ) |>
#'   step_sec_baseline(measures = "ri") |>
#'   step_sec_integration_window(measures = "ri") |>
#'   step_sec_conventional_cal(standards = standards, extrapolation = "none") |>
#'   step_sec_mw_averages(measures = "ri") |>
#'   prep() |>
#'   bake(new_data = NULL)
#'
#' plot_sec_mwd(processed, sample_id = "sample_id")
#'
#' # Cumulative distribution
#' plot_sec_mwd(processed, sample_id = "sample_id", type = "cumulative")
#'
#' # Without MW average lines
#' plot_sec_mwd(processed, sample_id = "sample_id", show_averages = FALSE)
plot_sec_mwd <- function(
  data,
  mw_col = "mw",
  concentration_col = NULL,
  sample_id = NULL,
  type = c("differential", "cumulative", "both"),
  show_averages = TRUE,
  log_mw = TRUE,
  x_label = NULL,
  y_label = NULL,
  ...
) {
  check_ggplot2_available()

  type <- match.arg(type)

  # Set default axis labels
  if (is.null(x_label)) {
    x_label <- if (log_mw) expression(log[10](M)) else "Molecular Weight (Da)"
  }
  if (is.null(y_label)) {
    y_label <- switch(
      type,
      "differential" = expression(dW / d ~ log ~ M),
      "cumulative" = "Cumulative Weight Fraction",
      "both" = "Distribution"
    )
  }

  # Check for MW column
  if (!mw_col %in% find_measure_cols(data)) {
    cli::cli_abort(
      "Molecular weight column {.val {mw_col}} not found in data."
    )
  }

  if (is.null(concentration_col)) {
    concentration_col <- .sec_plot_signal_col(data, mw_col)
    if (is.null(concentration_col)) {
      cli::cli_abort(
        c(
          "A molecular weight distribution needs a detector signal.",
          "i" = "Set {.arg concentration_col} to a signal measure column."
        )
      )
    }
  } else if (!concentration_col %in% find_measure_cols(data)) {
    cli::cli_abort(
      "Signal column {.val {concentration_col}} not found in data."
    )
  }

  sample_ids <- if (!is.null(sample_id) && sample_id %in% names(data)) {
    data[[sample_id]]
  } else {
    seq_len(nrow(data))
  }
  plot_data <- .sec_plot_distributions(
    data,
    mw_col,
    concentration_col,
    sample_ids
  )
  if (nrow(plot_data) == 0) {
    cli::cli_abort("No molecular weight distribution to plot.")
  }
  if (type != "both") {
    plot_data <- plot_data[plot_data$dist_type == type, ]
  }
  plot_data$sample_id <- factor(
    plot_data$sample_id,
    levels = unique(sample_ids)
  )
  plot_data$x_val <- if (log_mw) plot_data$log_mw else 10^plot_data$log_mw

  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = .data$x_val,
      y = .data$y,
      color = .data$sample_id,
      group = .data$curve
    )
  ) +
    ggplot2::geom_line(...)
  if (type == "both") {
    p <- p + ggplot2::facet_wrap(~dist_type, scales = "free_y")
  }

  p <- p +
    ggplot2::labs(x = x_label, y = y_label, color = "Sample") +
    ggplot2::theme_minimal()

  # Add MW average lines if available and requested
  if (show_averages && type != "both") {
    p <- add_mw_average_lines(p, data, sample_id, log_mw)
  }

  p
}

#' Plot Multi-Detector SEC Overlay
#'
#' Creates an overlay plot of multiple SEC detectors, optionally normalized
#' and aligned.
#'
#' @param data A data frame containing SEC results with multiple detector
#'   measure columns.
#' @param detectors Character vector of detector column names to include.
#'   Common values: `c("ri", "uv", "mals", "visc")`.
#' @param sample_id Column name containing sample identifiers. If `NULL`,
#'   plots all samples or auto-detects.
#' @param samples Character vector of specific sample IDs to plot.
#'   If `NULL`, plots all samples.
#' @param normalize Logical. Normalize each detector to 0-1 range for
#'   comparison? Default is `TRUE`.
#' @param x_label Label for x-axis. Default is "Elution Time (min)".
#' @param facet Logical. Create separate panel for each sample?
#'   Default is `FALSE` (overlay).
#' @param ... Additional arguments passed to [ggplot2::geom_line()].
#'
#' @return A ggplot2 object.
#'
#' @details
#' Multi-detector overlay plots are essential for:
#' - Verifying detector alignment after delay correction
#' - Identifying composition drift in copolymers (UV/RI differences)
#' - Detecting aggregates (MALS response higher than expected from RI)
#' - Checking for baseline issues across detectors
#'
#' When `normalize = TRUE` (default), each detector signal is scaled to 0-1
#' range, making it easy to compare peak shapes and positions across
#' detectors with very different response magnitudes.
#'
#' @family sec-visualization
#' @export
#'
#' @examples
#' library(recipes)
#' library(measure)
#'
#' # Two polystyrene samples
#' runs <- subset(sec_triple_detect, sample_id %in% c("PS-50K", "PS-100K"))
#'
#' processed <- recipe(
#'   ri_signal + uv_signal + mals_signal + elution_time ~ sample_id,
#'   data = runs
#' ) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(elution_time),
#'     col_name = "ri"
#'   ) |>
#'   step_measure_input_long(
#'     uv_signal,
#'     location = vars(elution_time),
#'     col_name = "uv"
#'   ) |>
#'   step_measure_input_long(
#'     mals_signal,
#'     location = vars(elution_time),
#'     col_name = "mals"
#'   ) |>
#'   step_sec_baseline() |>
#'   prep() |>
#'   bake(new_data = NULL)
#'
#' # Multi-detector overlay for single sample
#' plot_sec_multidetector(
#'   processed,
#'   detectors = c("ri", "uv", "mals"),
#'   sample_id = "sample_id",
#'   samples = "PS-100K"
#' )
#'
#' # Faceted by sample
#' plot_sec_multidetector(
#'   processed,
#'   detectors = c("ri", "uv"),
#'   sample_id = "sample_id",
#'   facet = TRUE
#' )
plot_sec_multidetector <- function(
  data,
  detectors,
  sample_id = NULL,
  samples = NULL,
  normalize = TRUE,
  x_label = "Elution Time (min)",
  facet = FALSE,
  ...
) {
  check_ggplot2_available()

  if (missing(detectors) || length(detectors) == 0) {
    cli::cli_abort(
      "{.arg detectors} must specify at least one detector column."
    )
  }

  # Check detectors exist
  available_measures <- find_measure_cols(data)
  missing_det <- setdiff(detectors, available_measures)
  if (length(missing_det) > 0) {
    cli::cli_warn(
      "Detector columns not found: {.val {missing_det}}. Skipping."
    )
    detectors <- intersect(detectors, available_measures)
    if (length(detectors) == 0) {
      cli::cli_abort("No valid detector columns found.")
    }
  }

  # Extract slice data
  slice_data <- prepare_plot_data(
    data,
    measures = detectors,
    sample_id = sample_id
  )

  # Filter to specific samples if requested
  if (!is.null(samples)) {
    slice_data <- dplyr::filter(slice_data, .data$sample_id %in% samples)
    if (nrow(slice_data) == 0) {
      cli::cli_abort("No data found for samples: {.val {samples}}")
    }
  }

  # Normalize if requested
  if (normalize) {
    slice_data <- slice_data |>
      dplyr::group_by(.data$sample_id, .data$measure) |>
      dplyr::mutate(
        value = (.data$value - min(.data$value, na.rm = TRUE)) /
          (max(.data$value, na.rm = TRUE) -
            min(.data$value, na.rm = TRUE) +
            1e-10)
      ) |>
      dplyr::ungroup()
  }

  # Create prettier detector labels
  detector_labels <- c(
    "ri" = "RI",
    "uv" = "UV",
    "mals" = "MALS",
    "visc" = "Viscometer",
    "viscometer" = "Viscometer",
    "dad" = "DAD",
    "lals" = "LALS",
    "rals" = "RALS",
    "dls" = "DLS"
  )

  slice_data <- slice_data |>
    dplyr::mutate(
      detector = dplyr::if_else(
        .data$measure %in% names(detector_labels),
        detector_labels[.data$measure],
        .data$measure
      )
    )

  # Build plot
  p <- ggplot2::ggplot(
    slice_data,
    ggplot2::aes(
      x = .data$location,
      y = .data$value,
      color = .data$detector,
      group = interaction(.data$sample_id, .data$measure)
    )
  ) +
    ggplot2::geom_line(...) +
    ggplot2::labs(
      x = x_label,
      y = if (normalize) "Normalized Signal" else "Signal",
      color = "Detector"
    ) +
    ggplot2::theme_minimal()

  if (facet) {
    p <- p + ggplot2::facet_wrap(~sample_id)
  }

  p
}

#' Plot SEC Conformation Data
#'
#' Creates conformation plots showing structure-MW relationships from
#' multi-detector SEC data (Mark-Houwink plots, Rg-MW scaling).
#'
#' @param data A data frame containing SEC results with MW and conformation
#'   data (Rg, intrinsic viscosity).
#' @param type Type of conformation plot:
#'   - `"rg_mw"`: Radius of gyration vs molecular weight (default)
#'   - `"eta_mw"`: Intrinsic viscosity vs molecular weight
#'   - `"rh_mw"`: Hydrodynamic radius vs molecular weight
#' @param mw_col Name of molecular weight column. Default is `"mw"`.
#' @param y_col Name of y-axis column. If `NULL`, auto-detected based on type.
#' @param sample_id Column name containing sample identifiers.
#' @param show_fit Logical. Show power-law fit line? Default is `TRUE`.
#' @param show_exponent Logical. Annotate slope/exponent on plot?
#'   Default is `TRUE`.
#' @param compare_linear Data frame with linear reference polymer for
#'   branching comparison. Should have same structure as main data.
#' @param ... Additional arguments passed to [ggplot2::geom_point()].
#'
#' @return A ggplot2 object.
#'
#' @details
#' Conformation plots reveal polymer architecture:
#'
#' **Rg-MW (radius of gyration):**
#' Log-log slope indicates conformation:
#' - 0.33: Compact sphere

#' - 0.5-0.6: Random coil (linear polymer in good solvent)
#' - 1.0: Rigid rod
#' Branched polymers show reduced Rg at same MW compared to linear.
#'
#' **eta-MW (Mark-Houwink):**
#' The relationship `[eta] = K * M^a` where:
#' - K and a are Mark-Houwink parameters
#' - a is approximately 0.5-0.8 for typical polymers
#' - Branched polymers show lower `[eta]` at same MW
#'
#' @family sec-visualization
#' @export
#'
#' @examples
#' # One row per sample: linear, branched and star polymers
#' samples <- unique(
#'   sec_branched[c("sample_id", "topology", "mw", "rg", "intrinsic_visc")]
#' )
#'
#' # Rg-MW plot, with a line for each topology
#' plot_sec_conformation(samples, type = "rg_mw", sample_id = "topology")
#'
#' # Mark-Houwink plot
#' plot_sec_conformation(samples, type = "eta_mw", sample_id = "topology")
#'
#' # Compare branched to linear reference
#' plot_sec_conformation(
#'   subset(samples, topology == "branched"),
#'   sample_id = "topology",
#'   compare_linear = subset(samples, topology == "linear")
#' )
plot_sec_conformation <- function(
  data,
  type = c("rg_mw", "eta_mw", "rh_mw"),
  mw_col = "mw",
  y_col = NULL,
  sample_id = NULL,
  show_fit = TRUE,
  show_exponent = TRUE,
  compare_linear = NULL,
  ...
) {
  check_ggplot2_available()

  type <- match.arg(type)

  # Auto-detect y column based on type
  if (is.null(y_col)) {
    y_col <- switch(
      type,
      "rg_mw" = "rg",
      "eta_mw" = "intrinsic_visc",
      "rh_mw" = "rh"
    )
  }

  # Set axis labels
  axis_labels <- list(
    "rg_mw" = list(
      x = expression(log[10](M)),
      y = expression(log[10](R[g] ~ "(nm)"))
    ),
    "eta_mw" = list(
      x = expression(log[10](M)),
      y = .sec_viscosity_label(
        if (is.data.frame(data)) data[[y_col]]
      )
    ),
    "rh_mw" = list(
      x = expression(log[10](M)),
      y = expression(log[10](R[h] ~ "(nm)"))
    )
  )

  # Check columns exist - try measure columns first, fall back to regular columns
  measure_cols <- find_measure_cols(data)
  has_measure_cols <- length(measure_cols) > 0

  if (has_measure_cols) {
    available <- measure_cols
  } else {
    available <- names(data)
  }

  if (!mw_col %in% available) {
    cli::cli_abort("MW column {.val {mw_col}} not found.")
  }
  if (!y_col %in% available) {
    cli::cli_abort("Y column {.val {y_col}} not found for type {.val {type}}.")
  }

  # Extract and prepare data based on format
  if (has_measure_cols) {
    # Data has measure columns - extract via slice table
    slice_data <- prepare_plot_data(
      data,
      measures = c(mw_col, y_col),
      sample_id = sample_id
    )
    # Pivot to wide format
    slice_data <- tidyr::pivot_wider(
      slice_data,
      names_from = "measure",
      values_from = "value"
    )
  } else {
    # Data has regular columns - use directly
    slice_data <- data
    # Handle sample_id column naming
    if (!is.null(sample_id)) {
      if (sample_id %in% names(slice_data)) {
        if (sample_id != "sample_id") {
          # Rename the specified column to sample_id, dropping existing if present
          slice_data <- slice_data |>
            dplyr::select(-dplyr::any_of("sample_id")) |>
            dplyr::rename(sample_id = !!rlang::sym(sample_id))
        }
      } else {
        cli::cli_warn(
          c(
            "Sample ID column {.val {sample_id}} not found.",
            "i" = "Using default sample identifier."
          )
        )
        slice_data <- dplyr::mutate(slice_data, sample_id = "Sample")
      }
    } else if (!"sample_id" %in% names(slice_data)) {
      # No sample_id column exists - create one
      slice_data <- dplyr::mutate(slice_data, sample_id = "Sample")
    }
  }

  # Filter valid data and compute log values
  mw_scale <- .sec_plot_mw_scale(data[[mw_col]])
  slice_data <- slice_data |>
    dplyr::filter(
      !is.na(.data[[mw_col]]) &
        .data[[mw_col]] > 0 &
        !is.na(.data[[y_col]]) &
        .data[[y_col]] > 0
    ) |>
    dplyr::mutate(
      log_mw = .sec_plot_log_mw(.data[[mw_col]], mw_scale),
      log_y = log10(.data[[y_col]]),
      source = "Sample"
    )

  # Add linear reference if provided
  if (!is.null(compare_linear)) {
    ref_measure_cols <- find_measure_cols(compare_linear)
    ref_has_measure <- length(ref_measure_cols) > 0

    if (ref_has_measure) {
      ref_data <- prepare_plot_data(
        compare_linear,
        measures = c(mw_col, y_col),
        sample_id = sample_id
      )
      ref_data <- tidyr::pivot_wider(
        ref_data,
        names_from = "measure",
        values_from = "value"
      )
    } else {
      ref_data <- compare_linear
      ref_data <- dplyr::mutate(ref_data, sample_id = "Linear Reference")
    }

    ref_scale <- .sec_plot_mw_scale(compare_linear[[mw_col]])
    ref_data <- ref_data |>
      dplyr::filter(
        !is.na(.data[[mw_col]]) &
          .data[[mw_col]] > 0 &
          !is.na(.data[[y_col]]) &
          .data[[y_col]] > 0
      ) |>
      dplyr::mutate(
        log_mw = .sec_plot_log_mw(.data[[mw_col]], ref_scale),
        log_y = log10(.data[[y_col]]),
        source = "Linear Reference"
      )
    slice_data <- dplyr::bind_rows(slice_data, ref_data)
  }

  # Build plot
  p <- ggplot2::ggplot(
    slice_data,
    ggplot2::aes(x = .data$log_mw, y = .data$log_y, color = .data$sample_id)
  ) +
    ggplot2::geom_point(alpha = 0.5, ...) +
    ggplot2::labs(
      x = axis_labels[[type]]$x,
      y = axis_labels[[type]]$y,
      color = "Sample"
    ) +
    ggplot2::theme_minimal()

  # Add fit line
  if (show_fit) {
    p <- p +
      ggplot2::geom_smooth(
        method = "lm",
        formula = y ~ x,
        se = FALSE,
        linetype = "dashed"
      )

    # Add exponent annotation
    if (show_exponent) {
      # Calculate slope for annotation with error handling
      fit_data <- slice_data |>
        dplyr::group_by(.data$sample_id) |>
        dplyr::summarise(
          slope = tryCatch(
            stats::coef(stats::lm(.data$log_y ~ .data$log_mw))[2],
            error = function(e) NA_real_
          ),
          max_x = max(.data$log_mw, na.rm = TRUE),
          max_y = max(.data$log_y, na.rm = TRUE),
          .groups = "drop"
        ) |>
        dplyr::filter(!is.na(.data$slope))

      p <- p +
        ggplot2::geom_text(
          data = fit_data,
          ggplot2::aes(
            x = .data$max_x,
            y = .data$max_y,
            label = sprintf("slope = %.2f", .data$slope),
            color = .data$sample_id
          ),
          inherit.aes = FALSE,
          hjust = 1,
          vjust = 0,
          size = 3
        )
    }
  }

  # Style for linear reference comparison
  if (!is.null(compare_linear)) {
    p <- p +
      ggplot2::aes(shape = .data$source) +
      ggplot2::scale_shape_manual(
        values = c("Sample" = 16, "Linear Reference" = 1)
      )
  }

  p
}

#' Plot SEC Calibration Curve
#'
#' Creates a calibration curve plot from SEC calibration data or a
#' prepped recipe with conventional calibration.
#'
#' @param data Either:
#'   - A data frame of calibration standards with retention and log_mw columns
#'   - A prepped recipe containing a conventional calibration step
#' @param retention_col Name of retention time/volume column.
#'   Default is `"retention_time"`.
#' @param mw_col Name of log MW column. Default is `"log_mp"`.
#' @param show_residuals Logical. Show residual plot below? Default is `FALSE`.
#' @param show_r_squared Logical. Show R-squared value? Default is `TRUE`.
#' @param ... Additional arguments passed to [ggplot2::geom_point()].
#'
#' @return A ggplot2 object (or patchwork of plots if show_residuals = TRUE).
#'
#' @family sec-visualization
#' @export
#'
#' @examples
#' \dontrun{
#' # Plot calibration from standards data
#' plot_sec_calibration(sec_ps_standards)
#'
#' # With residuals panel
#' plot_sec_calibration(sec_ps_standards, show_residuals = TRUE)
#' }
plot_sec_calibration <- function(
  data,
  retention_col = "retention_time",
  mw_col = "log_mp",
  show_residuals = FALSE,
  show_r_squared = TRUE,
  ...
) {
  check_ggplot2_available()

  # Handle recipe input
  if (inherits(data, "recipe")) {
    cli::cli_abort(
      "Recipe input not yet supported. Please provide standards data frame."
    )
  }

  # Check columns
  if (!retention_col %in% names(data)) {
    cli::cli_abort("Retention column {.val {retention_col}} not found.")
  }
  if (!mw_col %in% names(data)) {
    cli::cli_abort("MW column {.val {mw_col}} not found.")
  }

  # Validate sufficient data points for polynomial fit
  n_standards <- nrow(data)
  if (n_standards < 4) {
    cli::cli_abort(
      c(
        "Insufficient data for calibration curve.",
        "x" = "Found {n_standards} standard{?s}, need at least 4 for cubic fit.",
        "i" = "Provide more calibration standards or use a lower polynomial."
      )
    )
  }

  # Fit calibration
  fit <- stats::lm(
    stats::as.formula(paste(mw_col, "~ poly(", retention_col, ", 3)")),
    data = data
  )

  # Add predictions
  data$predicted <- stats::predict(fit)
  data$residual <- data[[mw_col]] - data$predicted

  # Main calibration plot
  p_main <- ggplot2::ggplot(
    data,
    ggplot2::aes(x = .data[[retention_col]], y = .data[[mw_col]])
  ) +
    ggplot2::geom_point(size = 3, ...) +
    ggplot2::geom_line(
      ggplot2::aes(y = .data$predicted),
      color = "blue",
      linewidth = 1
    ) +
    ggplot2::labs(
      x = "Retention Time (min)",
      y = expression(log[10](M[p])),
      title = "SEC Calibration Curve"
    ) +
    ggplot2::theme_minimal()

  # Add equation and R-squared annotations
  r_sq <- summary(fit)$r.squared
  annotations <- character()

  if (show_r_squared) {
    annotations <- c(annotations, sprintf("R\u00B2 = %.5f", r_sq))
  }

  if (length(annotations) > 0) {
    p_main <- p_main +
      ggplot2::annotate(
        "text",
        x = max(data[[retention_col]]),
        y = max(data[[mw_col]]),
        label = paste(annotations, collapse = "\n"),
        hjust = 1,
        vjust = 1,
        size = 3.5
      )
  }

  if (show_residuals) {
    p_resid <- ggplot2::ggplot(
      data,
      ggplot2::aes(x = .data[[retention_col]], y = .data$residual)
    ) +
      ggplot2::geom_hline(
        yintercept = 0,
        linetype = "dashed",
        color = "gray50"
      ) +
      ggplot2::geom_point(size = 2) +
      ggplot2::labs(x = "Retention Time (min)", y = "Residual (log M)") +
      ggplot2::theme_minimal()

    # Combine with patchwork if available
    if (requireNamespace("patchwork", quietly = TRUE)) {
      return(p_main / p_resid + patchwork::plot_layout(heights = c(3, 1)))
    } else {
      cli::cli_warn(
        c(
          "Install {.pkg patchwork} for combined residual plots.",
          "i" = "Returning main plot only.",
          "i" = "Install with {.code install.packages(\"patchwork\")}"
        )
      )
      return(p_main)
    }
  }

  p_main
}

#' Quick SEC Plot
#'
#' Creates an automatic plot appropriate for SEC analysis results.
#' Dispatches to the most appropriate plot type based on available data.
#'
#' @param data A data frame containing SEC results with measure columns.
#' @param type Type of plot to create. One of:
#'   - `"auto"`: Automatically detect (default)
#'   - `"chromatogram"`: Basic chromatogram
#'   - `"mwd"`: Molecular weight distribution
#'   - `"multidetector"`: Multi-detector overlay
#'   - `"conformation"`: Rg-MW or eta-MW plot
#' @param ... Additional arguments passed to the underlying plot function.
#'
#' @return A ggplot2 object.
#'
#' @details
#' When `type = "auto"` (default), the function chooses the plot type based on
#' available data:
#' - If MW column present: MWD plot
#' - If multiple detectors: Multi-detector overlay
#' - Otherwise: Basic chromatogram
#'
#' This is a convenience wrapper that dispatches to the specific plot
#' functions: [plot_sec_chromatogram()], [plot_sec_mwd()],
#' [plot_sec_multidetector()], or [plot_sec_conformation()].
#'
#' @family sec-visualization
#' @export
#'
#' @examples
#' library(recipes)
#' library(measure)
#'
#' # Two polystyrene samples
#' runs <- subset(sec_triple_detect, sample_id %in% c("PS-50K", "PS-100K"))
#' standards <- data.frame(
#'   retention = sec_ps_standards$retention_time,
#'   log_mw = sec_ps_standards$log_mp
#' )
#'
#' # Baseline, integration limits and a molecular weight for each reading
#' processed <- recipe(ri_signal + elution_time ~ sample_id, data = runs) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(elution_time),
#'     col_name = "ri"
#'   ) |>
#'   step_sec_baseline(measures = "ri") |>
#'   step_sec_integration_window(measures = "ri") |>
#'   step_sec_conventional_cal(standards = standards, extrapolation = "none") |>
#'   step_sec_mw_averages(measures = "ri") |>
#'   prep() |>
#'   bake(new_data = NULL)
#'
#' # Auto-detect plot type
#' plot_sec(processed, sample_id = "sample_id")
#'
#' # Specific plot type
#' plot_sec(processed, type = "mwd", sample_id = "sample_id")
plot_sec <- function(
  data,
  type = c("auto", "chromatogram", "mwd", "multidetector", "conformation"),
  ...
) {
  check_ggplot2_available()

  type <- match.arg(type)

  # Find available measure columns
  measure_cols <- find_measure_cols(data)

  if (length(measure_cols) == 0) {
    cli::cli_abort("No measure columns found in data for plotting.")
  }

  # Auto-detect appropriate plot type
  if (type == "auto") {
    if ("mw" %in% measure_cols) {
      type <- "mwd"
    } else if (length(measure_cols) >= 2) {
      type <- "multidetector"
    } else {
      type <- "chromatogram"
    }
  }

  # Dispatch to appropriate function
  switch(
    type,
    "chromatogram" = plot_sec_chromatogram(data, ...),
    "mwd" = plot_sec_mwd(data, ...),
    "multidetector" = plot_sec_multidetector(
      data,
      detectors = measure_cols,
      ...
    ),
    "conformation" = plot_sec_conformation(data, ...),
    cli::cli_abort("Unknown plot type: {.val {type}}")
  )
}

#' Plot SEC Composition Distribution
#'
#' Creates a composition plot showing copolymer or blend composition as a
#' function of molecular weight or elution time.
#'
#' @param data A data frame containing SEC results with composition data,
#'   typically from [step_sec_composition()].
#' @param composition_col Name of the composition measure column. Default is
#'   `"composition_a"`. Should contain values from 0 to 1.
#' @param x_axis Variable for x-axis: `"mw"` (molecular weight, default) or
#'   `"retention"` (elution time).
#' @param mw_col Name of molecular weight column. Default is `"mw"`.
#' @param sample_id Column name containing sample identifiers.
#' @param show_average Logical. Show average composition line? Default is `TRUE`.
#' @param component_names Named character vector with component labels.
#'   E.g., `c(a = "Styrene", b = "Acrylate")`. Default shows "Component A" and
#'   "Component B".
#' @param show_distribution Logical. Show composition distribution as lines?
#'   Default is `TRUE`.
#' @param show_points Logical. Show individual data points? Default is `FALSE`.
#' @param y_limits Numeric vector of length 2 for y-axis limits. Default is
#'   `c(0, 1)` for fraction scale.
#' @param log_mw Logical. Use log scale for MW on x-axis? Default is `TRUE`
#'   when `x_axis = "mw"`.
#' @param ... Additional arguments passed to [ggplot2::geom_line()].
#'
#' @return A ggplot2 object.
#'
#' @details
#' Composition plots are essential for characterizing copolymers and blends:
#'
#' **Uniform copolymers:** Horizontal line across all MW values indicates
#' consistent composition throughout the distribution.
#'
#' **Compositional drift:** Slope indicates composition varies with chain length,
#' common in batch polymerization where monomer ratios change over time.
#'
#' **Blend separation:** Multiple distinct compositions indicate blend separation
#' or block copolymer structure.
#'
#' The plot works with output from [step_sec_composition()] which calculates
#' weight fraction from UV/RI detector signals and known response factors.
#'
#' @family sec-visualization
#' @export
#'
#' @examples
#' library(recipes)
#' library(measure)
#'
#' # Two styrene-acrylate copolymers
#' runs <- subset(sec_copolymer, sample_id %in% c("Copoly-40S", "Copoly-80S"))
#'
#' # The response of each component is the top signal of its homopolymer. This
#' # works because every run here has the same top concentration
#' ps <- subset(sec_copolymer, sample_id == "PS-Homo")
#' pa <- subset(sec_copolymer, sample_id == "PA-Homo")
#' standards <- data.frame(
#'   retention = sec_ps_standards$retention_time,
#'   log_mw = sec_ps_standards$log_mp
#' )
#'
#' processed <- recipe(
#'   ri_signal + uv_254_signal + elution_time ~ sample_id,
#'   data = runs
#' ) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(elution_time),
#'     col_name = "ri"
#'   ) |>
#'   step_measure_input_long(
#'     uv_254_signal,
#'     location = vars(elution_time),
#'     col_name = "uv"
#'   ) |>
#'   step_sec_baseline(measures = c("ri", "uv")) |>
#'   step_sec_composition(
#'     uv_col = "uv",
#'     ri_col = "ri",
#'     component_a_uv = max(ps$uv_254_signal),
#'     component_a_ri = max(ps$ri_signal),
#'     component_b_uv = max(pa$uv_254_signal),
#'     component_b_ri = max(pa$ri_signal),
#'     min_signal = 0.1,
#'     output_col = "styrene"
#'   ) |>
#'   step_sec_conventional_cal(
#'     measures = "ri",
#'     standards = standards,
#'     extrapolation = "none"
#'   ) |>
#'   prep() |>
#'   bake(new_data = NULL)
#'
#' # Basic composition plot vs MW
#' plot_sec_composition(processed, composition_col = "styrene")
#'
#' # Composition vs retention time with custom component names
#' plot_sec_composition(
#'   processed,
#'   composition_col = "styrene",
#'   x_axis = "retention",
#'   component_names = c(a = "Styrene", b = "Acrylate")
#' )
#'
#' # Customize appearance
#' plot_sec_composition(processed, composition_col = "styrene") +
#'   ggplot2::theme_bw() +
#'   ggplot2::labs(title = "Styrene-Acrylate Copolymer Composition")
plot_sec_composition <- function(
  data,
  composition_col = "composition_a",
  x_axis = c("mw", "retention"),
  mw_col = "mw",
  sample_id = NULL,
  show_average = TRUE,
  component_names = NULL,
  show_distribution = TRUE,
  show_points = FALSE,
  y_limits = c(0, 1),
  log_mw = TRUE,
  ...
) {
  check_ggplot2_available()

  x_axis <- match.arg(x_axis)

  # Get measure columns
  measure_cols <- find_measure_cols(data)

  # Check composition column exists
  if (!composition_col %in% measure_cols) {
    cli::cli_abort(
      c(
        "Composition column {.val {composition_col}} not found.",
        "i" = "Available measure columns: {.val {measure_cols}}",
        "i" = "Use {.fn step_sec_composition} to calculate composition first."
      )
    )
  }

  # Check MW column if needed
  if (x_axis == "mw" && !mw_col %in% measure_cols) {
    cli::cli_warn(
      c(
        "MW column {.val {mw_col}} not found. Using retention time instead.",
        "i" = "Apply calibration with {.fn step_sec_conventional_cal} for MW axis."
      )
    )
    x_axis <- "retention"
  }

  # Set up component names
  if (is.null(component_names)) {
    component_names <- c(a = "Component A", b = "Component B")
  }

  # Auto-detect sample_id column
  if (is.null(sample_id)) {
    potential_ids <- c("sample_id", "sample", "id", "sample_name", "name")
    for (col in potential_ids) {
      if (col %in% names(data)) {
        sample_id <- col
        break
      }
    }
  }

  # Prepare slice data for composition
  slice_data <- prepare_plot_data(
    data,
    measures = composition_col,
    sample_id = sample_id
  )

  if (nrow(slice_data) == 0) {
    cli::cli_abort("No composition data to plot.")
  }

  # Add MW data if needed
  if (x_axis == "mw") {
    mw_data <- prepare_plot_data(
      data,
      measures = mw_col,
      sample_id = sample_id
    )
    mw_data$value <- 10^.sec_plot_log_mw(
      mw_data$value,
      .sec_plot_mw_scale(data[[mw_col]])
    )
    # Merge MW values by location and sample
    slice_data <- dplyr::left_join(
      slice_data,
      mw_data |>
        dplyr::select("sample_id", "location", mw_value = "value"),
      by = c("sample_id", "location")
    )
    # Filter out invalid MW values (0, negative, or NA)
    slice_data <- slice_data |>
      dplyr::filter(.data$mw_value > 0, !is.na(.data$mw_value))
    x_var <- "mw_value"
    x_label <- expression(M[w] ~ "(g/mol)")
  } else {
    x_var <- "location"
    x_label <- "Elution Time (min)"
  }

  # Filter out NA composition values
  slice_data <- slice_data |>
    dplyr::filter(!is.na(.data$value))

  if (nrow(slice_data) == 0) {
    cli::cli_abort("No valid composition data after filtering.")
  }

  # Calculate average composition per sample
  avg_comp <- slice_data |>
    dplyr::group_by(.data$sample_id) |>
    dplyr::summarize(
      avg_composition = mean(.data$value, na.rm = TRUE),
      .groups = "drop"
    )

  # Build y-axis label
  y_label <- paste0(component_names["a"], " Weight Fraction")

  # Build the plot
  p <- ggplot2::ggplot(
    slice_data,
    ggplot2::aes(
      x = .data[[x_var]],
      y = .data$value,
      color = .data$sample_id,
      group = .data$sample_id
    )
  )

  # Add distribution ribbon if requested
  if (show_distribution) {
    p <- p + ggplot2::geom_line(alpha = 0.8, ...)
  }

  # Add points if requested
  if (show_points) {
    p <- p + ggplot2::geom_point(alpha = 0.5, size = 1)
  }

  # Add average composition lines if requested
  if (show_average) {
    p <- p +
      ggplot2::geom_hline(
        data = avg_comp,
        ggplot2::aes(
          yintercept = .data$avg_composition,
          color = .data$sample_id
        ),
        linetype = "dashed",
        alpha = 0.7
      )
  }

  # Apply scales and labels
  p <- p +
    ggplot2::labs(
      x = x_label,
      y = y_label,
      color = "Sample"
    ) +
    ggplot2::theme_minimal()

  # Apply log scale for MW if requested
  if (x_axis == "mw" && log_mw) {
    if (rlang::is_installed("scales")) {
      p <- p +
        ggplot2::scale_x_log10(
          labels = scales::label_scientific()
        )
    } else {
      p <- p + ggplot2::scale_x_log10()
    }
  }

  # Add y-axis with secondary axis for component B
  component_b_label <- component_names["b"]
  if (!is.null(component_b_label)) {
    p <- p +
      ggplot2::scale_y_continuous(
        limits = y_limits,
        sec.axis = ggplot2::sec_axis(
          ~ 1 - .,
          name = paste0(component_b_label, " Weight Fraction")
        )
      )
  } else if (!is.null(y_limits)) {
    p <- p + ggplot2::scale_y_continuous(limits = y_limits)
  }

  p
}

# ==============================================================================
# Helper Functions
# ==============================================================================

#' Check if ggplot2 is available
#' @noRd
check_ggplot2_available <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort(
      c(
        "Package {.pkg ggplot2} is required for plotting.",
        "i" = "Install it with {.code install.packages(\"ggplot2\")}"
      )
    )
  }
}

#' Find measure columns in a data frame
#' @noRd
detect_measure_cols <- function(data) {
  # Use measure package function if available
  if (requireNamespace("measure", quietly = TRUE)) {
    return(measure::find_measure_cols(data))
  }

  # Warn about fallback behavior
  cli::cli_warn(
    c(
      "Package {.pkg measure} is not available.",
      "i" = "Using fallback detection which may produce different results.",
      "i" = "Install {.pkg measure} with {.code install.packages(\"measure\")}"
    )
  )

  # Fallback: look for list columns with specific structure
  list_cols <- names(data)[vapply(data, is.list, logical(1))]

  # Check each list column for measure_tbl structure
  measure_cols <- character()
  for (col in list_cols) {
    if (length(data[[col]]) == 0) {
      next
    }
    first_elem <- data[[col]][[1]]
    if (is.null(first_elem)) {
      next
    }
    if (
      is.list(first_elem) &&
        all(c("location", "value") %in% names(first_elem))
    ) {
      measure_cols <- c(measure_cols, col)
    }
  }

  measure_cols
}

# Alias for backwards compatibility within package
find_measure_cols <- detect_measure_cols

#' Prepare data for plotting
#'
#' Converts data with measure columns to long-format slice table suitable
#' for ggplot2.
#' @noRd
prepare_plot_data <- function(data, measures = NULL, sample_id = NULL) {
  # If already in slice table format, return as-is
  if (all(c("sample_id", "location", "value") %in% names(data))) {
    if (!is.null(measures) && "measure" %in% names(data)) {
      data <- dplyr::filter(data, .data$measure %in% measures)
    }
    return(data)
  }

  # Otherwise, extract from measure columns
  measure_sec_slice_table(
    data,
    measures = measures,
    sample_id = sample_id,
    include_location = TRUE,
    pivot = FALSE
  )
}

#' Add MW average vertical lines to a plot
#' @noRd
add_mw_average_lines <- function(p, data, sample_id, log_mw) {
  # Look for MW average columns
  mw_cols <- c("mw_mn", "mw_mw", "mw_mz", "Mn", "Mw", "Mz")
  available <- intersect(mw_cols, names(data))

  if (length(available) == 0) {
    cli::cli_warn(
      c(
        "Cannot add MW average lines.",
        "i" = "No MW average columns found. Expected one of: {.val {mw_cols}}"
      )
    )
    return(p)
  }

  # Determine sample ID column
  if (!is.null(sample_id) && sample_id %in% names(data)) {
    id_col <- sample_id
  } else {
    id_col <- NULL
  }

  # Create data for vertical lines
  line_data <- list()
  line_colors <- c(
    "mw_mn" = "#E69F00",
    "Mn" = "#E69F00",
    "mw_mw" = "#56B4E9",
    "Mw" = "#56B4E9",
    "mw_mz" = "#009E73",
    "Mz" = "#009E73"
  )
  line_labels <- c(
    "mw_mn" = "Mn",
    "Mn" = "Mn",
    "mw_mw" = "Mw",
    "Mw" = "Mw",
    "mw_mz" = "Mz",
    "Mz" = "Mz"
  )

  for (col in available) {
    vals <- data[[col]]
    if (all(is.na(vals))) {
      next
    }

    if (log_mw) {
      vals <- log10(vals)
    }

    for (i in seq_along(vals)) {
      if (!is.na(vals[i])) {
        line_data <- c(
          line_data,
          list(
            data.frame(
              xintercept = vals[i],
              average_type = line_labels[col],
              color = line_colors[col],
              sample_id = if (!is.null(id_col)) data[[id_col]][i] else i
            )
          )
        )
      }
    }
  }

  if (length(line_data) > 0) {
    line_df <- dplyr::bind_rows(line_data)
    p <- p +
      ggplot2::geom_vline(
        data = line_df,
        ggplot2::aes(
          xintercept = .data$xintercept,
          linetype = .data$average_type
        ),
        alpha = 0.7
      ) +
      ggplot2::scale_linetype_manual(
        values = c("Mn" = "dotted", "Mw" = "dashed", "Mz" = "dotdash"),
        name = "MW Average"
      )
  }

  p
}

#' Axis label that names a viscosity unit only when the data record one
#' @noRd
.sec_viscosity_label <- function(column) {
  unit <- attr(column, "sec_intrinsic_viscosity_unit", exact = TRUE)
  if (is.null(unit)) {
    return(expression(log[10](group("[", eta, "]"))))
  }
  bquote(log[10](group("[", eta, "]") ~ .(paste0("(", unit, ")"))))
}
