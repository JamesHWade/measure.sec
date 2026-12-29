# Shared inputs for plots with a molecular-weight axis.

#' Scale of a molecular-weight column
#'
#' Uses the scale recorded by the step that made the column. Binding rows drops
#' that record. Every value is then below 20 only for log10 values, because no
#' polymer has a molar mass under 20 g/mol.
#' @noRd
.sec_plot_mw_scale <- function(column) {
  tag <- attr(column, "sec_mw_curve", exact = TRUE)
  if (is.list(tag) && !is.null(tag$scale)) {
    return(tag$scale)
  }
  values <- if (is.list(column)) {
    unlist(lapply(column, function(m) m$value), use.names = FALSE)
  } else {
    column
  }
  values <- values[is.finite(values)]
  if (length(values) > 0 && max(values) < 20) "log10" else "absolute"
}

#' Convert molecular weights to log10, with `NA` for impossible values
#' @noRd
.sec_plot_log_mw <- function(value, scale) {
  if (identical(scale, "log10")) {
    value[!is.finite(value)] <- NA_real_
    return(value)
  }
  value[!is.finite(value) | value <= 0] <- NA_real_
  log10(value)
}

#' Find the signal that weights a molecular-weight curve
#'
#' Prefers the signal the curve was calculated from, then the first measure
#' column that is not itself a molecular-weight curve.
#' @return A column name, or `NULL` when the data hold no signal.
#' @noRd
.sec_plot_signal_col <- function(data, mw_col) {
  available <- setdiff(find_measure_cols(data), mw_col)
  tag <- attr(data[[mw_col]], "sec_mw_curve", exact = TRUE)
  if (is.list(tag) && isTRUE(tag$source %in% available)) {
    return(tag$source)
  }
  is_mw <- vapply(
    available,
    function(col) !is.null(attr(data[[col]], "sec_mw_curve", exact = TRUE)),
    logical(1)
  )
  signals <- available[!is_mw]
  if (length(signals) > 0) signals[[1]] else NULL
}

#' Weight distributions for plotting, one per row of `data`
#'
#' Applies the integration window and excluded regions recorded in `data`, so a
#' plot covers the same mass as [step_sec_mw_distribution()].
#' @return A tibble with `sample_id`, `curve`, `dist_type`, `log_mw` and `y`.
#' @noRd
.sec_plot_distributions <- function(data, mw_col, signal_col, sample_ids) {
  scale <- .sec_plot_mw_scale(data[[mw_col]])
  curves <- lapply(seq_len(nrow(data)), function(i) {
    signal <- data[[signal_col]][[i]]
    mw <- data[[mw_col]][[i]]
    if (is.null(signal$value) || is.null(mw$value)) {
      return(NULL)
    }
    metadata <- .sec_row_integration_metadata(data, i)
    parts <- .sec_plot_distribution(signal, mw, scale, metadata)
    parts <- parts[vapply(parts, nrow, integer(1)) > 0]
    if (length(parts) == 0) {
      return(NULL)
    }
    dplyr::bind_rows(lapply(names(parts), function(type) {
      tibble::tibble(
        sample_id = sample_ids[[i]],
        curve = i,
        dist_type = type,
        log_mw = parts[[type]]$location,
        y = parts[[type]]$value
      )
    }))
  })

  empty <- vapply(curves, is.null, logical(1))
  if (any(empty)) {
    cli::cli_warn(
      "No molecular weight distribution for {.val {as.character(sample_ids[empty])}}: signal or molecular weight is missing."
    )
  }
  dplyr::bind_rows(curves)
}

#' @noRd
.sec_plot_distribution <- function(signal, mw, scale, metadata) {
  empty <- list(
    differential = new_measure_tbl(numeric(0), numeric(0)),
    cumulative = new_measure_tbl(numeric(0), numeric(0))
  )
  log_mw <- .sec_plot_log_mw(mw$value, scale)
  if (length(log_mw) != length(signal$value)) {
    cli::cli_abort(
      "Molecular-weight and signal curves must have the same number of points."
    )
  }
  # The calculation steps already warn about clipped readings
  quietly <- function(expr) {
    suppressWarnings(expr, classes = "measure_sec_negative_clipped")
  }
  take_slices <- function(signal, mw) {
    quietly(.sec_mw_slices(
      signal,
      mw_curve = mw,
      mw_scale = scale,
      integration_range = metadata$integration_range,
      excluded_regions = metadata$excluded_regions
    ))
  }

  # Use the readings unchanged, as the calculation steps do. Where those steps
  # would stop at an unusable reading, a plot leaves the reading out instead.
  slices <- tryCatch(take_slices(signal, mw), error = function(e) NULL)
  if (is.null(slices) || !all(is.finite(slices$mw) & slices$mw > 0)) {
    keep <- is.finite(log_mw) & is.finite(signal$value)
    if (sum(keep) < 2) {
      return(empty)
    }
    signal <- list(
      location = signal$location[keep],
      value = signal$value[keep]
    )
    mw <- list(location = mw$location[keep], value = mw$value[keep])
    slices <- take_slices(signal, mw)
  }
  if (length(slices$location) < 2 || sum(slices$weight) <= 0) {
    return(empty)
  }
  step <- diff(log10(slices$mw))
  if (all(step > 0) || all(step < 0)) {
    return(
      quietly(.generate_mw_distribution(
        signal$location,
        signal$value,
        type = "both",
        calibration = NULL,
        n_points = NULL,
        mw_range = NULL,
        normalize = TRUE,
        mw_measure = mw,
        mw_scale = scale,
        integration_range = metadata$integration_range,
        excluded_regions = metadata$excluded_regions
      ))
    )
  }

  # Scattering gives noisy molecular weights that need not change steadily with
  # elution, so add up the mass on a fixed grid.
  mass <- tapply(slices$weight, log10(slices$mw), sum)
  at <- as.numeric(names(mass))
  if (length(at) < 2) {
    return(empty)
  }
  grid <- seq(min(at), max(at), length.out = 101)
  bin <- cut(at, grid, include.lowest = TRUE, labels = FALSE)
  binned <- vapply(
    seq_len(100),
    function(j) sum(mass[bin == j]),
    numeric(1)
  ) /
    sum(mass)
  # A line through the bin centers would leave out the outer half of the first
  # and last bins, so it starts and ends at zero one bin further out.
  width <- grid[2] - grid[1]
  list(
    differential = new_measure_tbl(
      seq(grid[1] - width / 2, by = width, length.out = 102),
      c(0, binned, 0) / width
    ),
    cumulative = new_measure_tbl(grid, c(0, cumsum(binned)))
  )
}
