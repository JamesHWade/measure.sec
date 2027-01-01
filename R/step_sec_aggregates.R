# ==============================================================================
# step_sec_aggregates
#
# Protein SEC aggregate and fragment quantitation
# ==============================================================================

#' Quantify Protein Aggregates and Fragments in SEC
#'
#' `step_sec_aggregates()` creates a *specification* of a recipe step that
#' quantifies high molecular weight species (HMWS/aggregates), monomers, and
#' low molecular weight species (LMWS/fragments) from protein SEC chromatograms.
#'
#' @param recipe A recipe object.
#' @param measures Character vector of measure columns to analyze. If `NULL`,
#'   analyzes all measure columns.
#' @param monomer_start Start of the monomer peak region (in location units,
#'   typically minutes). If `NULL`, automatically determined.
#' @param monomer_end End of the monomer peak region. If `NULL`, automatically
#'   determined.
#' @param method Method for peak boundary detection when `monomer_start` or
#'   `monomer_end` is `NULL`:
#'   \itemize{
#'     \item `"tallest"` (default): Uses the tallest peak as monomer. See
#'       Details for where it puts the limits
#'     \item `"manual"`: Requires explicit boundaries
#'   }
#' @param hmws_threshold Minimum fraction of monomer height to consider as
#'   HMWS signal. Default is 0.001 (0.1%). Signal before the monomer region that
#'   is lower than this, or that cannot be told from noise, is treated as
#'   baseline and adds no area.
#' @param include_main_peak Logical. Include the main peak boundaries in output?
#'   Default is TRUE.
#' @param output_prefix Prefix for output columns. Default is `"purity_"`.
#'   Creates columns: `{prefix}hmws`, `{prefix}monomer`, `{prefix}lmws`.
#' @param role Role for generated columns.
#' @param trained Logical indicating if the step has been trained.
#' @param skip Logical. Should the step be skipped when baking?
#' @param id Unique step identifier.
#'
#' @return An updated recipe with new columns containing aggregate percentages:
#' \describe{
#'   \item{purity_hmws}{Percent high molecular weight species (aggregates)}
#'   \item{purity_monomer}{Percent monomer (main peak)}
#'   \item{purity_lmws}{Percent low molecular weight species (fragments)}
#'   \item{purity_main_start}{Start of main peak region (if include_main_peak)}
#'   \item{purity_main_end}{End of main peak region (if include_main_peak)}
#' }
#'
#' @details
#' Aggregate analysis is critical for biopharmaceutical characterization:
#'
#' \itemize{
#'   \item HMWS (High Molecular Weight Species): Elute before the monomer peak.
#'     Includes dimers, trimers, and higher-order aggregates.
#'   \item Monomer: The main therapeutic protein peak.
#'   \item LMWS (Low Molecular Weight Species): Elute after the monomer peak.
#'     Includes fragments, clips, and degradation products.
#' }
#'
#' **Calculation Method:**
#' \deqn{\% HMWS = \frac{A_{HMWS}}{A_{total}} \times 100}
#' \deqn{\% Monomer = \frac{A_{monomer}}{A_{total}} \times 100}
#' \deqn{\% LMWS = \frac{A_{LMWS}}{A_{total}} \times 100}
#'
#' where A represents integrated peak areas. Baseline noise keeps its sign, so it
#' cancels instead of adding area. Dips that stand out from the noise count as
#' zero. A chromatogram without any area gives `NA` with a warning.
#'
#' **Automatic monomer limits:**
#' Going out from the top of the tallest peak, each limit is where the signal
#' reaches the baseline, or the valley before the signal rises again. The baseline
#' is 0.1% of the peak height, or the noise if that is higher.
#'
#' A species that only shows as a shoulder has no valley, so it counts as monomer.
#' The step warns when the base of the peak is wider than one peak would be, which
#' a shoulder or a slow tail can cause. It gives no warning when two species are so
#' close that they look like one wide peak. A small species that touches the main
#' peak can also count as monomer without a warning when it is close to the noise.
#' Set `monomer_start` and `monomer_end` if you know where to divide them.
#'
#' **Regulatory Importance:**
#' \itemize{
#'   \item ICH Q6B requires aggregate content specification
#'   \item USP <129> provides guidance on aggregate testing
#'   \item Typical acceptance: HMWS < 5%, Monomer > 95%
#' }
#'
#' @note
#' For accurate results:
#' \itemize{
#'   \item Baseline correct the chromatogram first
#'   \item Ensure proper column resolution (especially for dimer separation)
#'   \item Use UV detection at 280 nm (or 214 nm for higher sensitivity)
#' }
#'
#' @family sec-protein
#' @export
#'
#' @examples
#' library(recipes)
#' library(measure)
#'
#' # An antibody after heat stress: 94% monomer, 5% larger and 1% smaller species
#' run <- subset(sec_protein, sample_id == "mAb-Stressed-1")
#'
#' rec <- recipe(uv_280_signal + elution_time ~ sample_id, data = run) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     uv_280_signal,
#'     location = vars(elution_time),
#'     col_name = "uv"
#'   ) |>
#'   step_sec_baseline()
#'
#' # Known limits of the monomer peak
#' rec |>
#'   step_sec_aggregates(monomer_start = 15.1, monomer_end = 17.4) |>
#'   prep() |>
#'   bake(new_data = NULL) |>
#'   dplyr::select(dplyr::starts_with("purity_"))
#'
#' # Automatic peak detection
#' rec |>
#'   step_sec_aggregates(method = "tallest") |>
#'   prep() |>
#'   bake(new_data = NULL) |>
#'   dplyr::select(dplyr::starts_with("purity_"))
step_sec_aggregates <- function(
  recipe,
  measures = NULL,
  monomer_start = NULL,
  monomer_end = NULL,
  method = c("tallest", "manual"),
  hmws_threshold = 0.001,
  include_main_peak = TRUE,
  output_prefix = "purity_",
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_aggregates")
) {
  method <- match.arg(method)

  # Validate manual method requires boundaries
  if (method == "manual" && (is.null(monomer_start) || is.null(monomer_end))) {
    cli::cli_abort(
      "Method {.val manual} requires both {.arg monomer_start} and {.arg monomer_end}."
    )
  }

  if (!is.numeric(hmws_threshold) || hmws_threshold < 0 || hmws_threshold > 1) {
    cli::cli_abort("{.arg hmws_threshold} must be between 0 and 1.")
  }

  recipes::add_step(
    recipe,
    step_sec_aggregates_new(
      measures = measures,
      monomer_start = monomer_start,
      monomer_end = monomer_end,
      method = method,
      hmws_threshold = hmws_threshold,
      include_main_peak = include_main_peak,
      output_prefix = output_prefix,
      role = role,
      trained = trained,
      skip = skip,
      id = id
    )
  )
}

step_sec_aggregates_new <- function(
  measures,
  monomer_start,
  monomer_end,
  method,
  hmws_threshold,
  include_main_peak,
  output_prefix,
  role,
  trained,
  skip,
  id
) {
  recipes::step(
    subclass = "sec_aggregates",
    measures = measures,
    monomer_start = monomer_start,
    monomer_end = monomer_end,
    method = method,
    hmws_threshold = hmws_threshold,
    include_main_peak = include_main_peak,
    output_prefix = output_prefix,
    role = role,
    trained = trained,
    skip = skip,
    id = id
  )
}

#' @export
prep.step_sec_aggregates <- function(x, training, info = NULL, ...) {
  check_for_measure(training)

  # Find measure columns if not specified
  if (is.null(x$measures)) {
    measures <- find_measure_cols(training)
  } else {
    measures <- x$measures
  }

  step_sec_aggregates_new(
    measures = measures,
    monomer_start = x$monomer_start,
    monomer_end = x$monomer_end,
    method = x$method,
    hmws_threshold = x$hmws_threshold,
    include_main_peak = x$include_main_peak,
    output_prefix = x$output_prefix,
    role = x$role,
    trained = TRUE,
    skip = x$skip,
    id = x$id
  )
}

#' Find the limits of the tallest peak
#'
#' Going out from the top, a limit is where the signal reaches the baseline, or
#' the valley before it rises again. Stopping at a fraction of the peak height
#' would count the peak's own tails as aggregate and fragment.
#'
#' @return A list with `start`, `end`, and `hidden`, which says for each side
#'   whether the base of the peak spreads as an unresolved species would make it.
#' @noRd
.find_main_peak <- function(location, value) {
  noise <- .sec_effective_noise(value)
  top <- which.max(value)
  # Readings above half height on the side that drops first. A neighbor can raise
  # the other side, and must not set how much is averaged.
  low <- which(value < max(value) / 2 - 3 * noise)
  half_width <- min(abs(low - top) - 1, floor(length(value) / 2))
  # Average over about half the width of the peak at half height.
  local <- .sec_running_mean(value, floor(half_width / 2))
  smooth <- local$mean
  error <- noise / sqrt(stats::median(local$count))
  # Averaging lowers a narrow peak more than a broad one, so look for the top of
  # the averaged signal only within the tallest peak.
  near <- which(abs(seq_along(value) - top) <= half_width)
  apex <- near[which.max(smooth[near])]
  height <- smooth[apex]
  baseline <- max(0.001 * height, error)
  # Noise can grow with the signal, so a rise has to stand out from the readings
  # around it. Second differences leave out the slope of the peak.
  ripple <- c(0, diff(value, differences = 2)^2 / 6, 0)
  ripple <- .sec_running_mean(ripple, half_width)$mean / local$count
  rise <- pmax(3 * sqrt(pmax(ripple, error^2)), 1e-4 * height)

  find_side <- function(outward) {
    level <- smooth[outward]
    lowest <- cummin(level)
    needed <- pmax(rise[outward], rise[outward][match(lowest, level)])
    stop <- which(level < baseline | level > lowest + needed)[1]
    if (is.na(stop)) {
      stop <- length(level)
    }
    flank <- seq_len(which.min(level[seq_len(stop)]))
    list(
      limit = location[outward[length(flank)]],
      hidden = .sec_flank_spreads(
        abs(location[outward[flank]] - location[apex]),
        level[flank] / height,
        error / height
      )
    )
  }
  early <- find_side(seq(apex, 1))
  late <- find_side(seq(apex, length(value)))

  list(
    start = early$limit,
    end = late$limit,
    hidden = c(early = early$hidden, late = late$hidden)
  )
}

#' Does a peak flank spread out toward its base?
#'
#' On a log scale, the flank of a Gaussian peak gets steeper toward the base, and
#' that of an exponential tail keeps its slope. A flank that gets flatter holds a
#' second species or a slower tail.
#' @param distance,level Distance from the top and fraction of its height.
#' @noRd
.sec_flank_spreads <- function(distance, level, error) {
  marks <- c(0.5, 0.2, 0.05, 0.02, 0.005)
  # Close to the noise, or to a valley, the slope says nothing about the peak.
  marks <- marks[marks > 10 * error & marks > 3 * min(level)]
  if (length(marks) < 3) {
    return(FALSE)
  }
  reached <- vapply(
    marks,
    function(mark) {
      i <- which(level < mark)[1]
      step <- log(level[i - 1] / mark) / log(level[i - 1] / max(level[i], 1e-9))
      distance[i - 1] + step * (distance[i] - distance[i - 1])
    },
    numeric(1)
  )
  width <- diff(reached) / -diff(log(marks))
  any(width[-1] > 1.25 * width[-length(width)])
}

#' Use the given monomer limits, and find the ones that are missing
#' @noRd
.sec_monomer_limits <- function(location, value, start, end) {
  if (!is.null(start) && !is.null(end)) {
    return(list(start = start, end = end, hidden = FALSE))
  }
  peak <- .find_main_peak(location, value)
  automatic <- c(is.null(start), is.null(end))
  list(
    start = start %||% peak$start,
    end = end %||% peak$end,
    hidden = any(peak$hidden & automatic)
  )
}

#' Warn about main peaks that may hold another species
#' @noRd
.sec_warn_hidden_species <- function(rows) {
  if (length(rows) == 0) {
    return(invisible())
  }
  cli::cli_warn(
    c(
      "The main peak may hold an unresolved species in row{?s} {rows}.",
      "i" = "Its base is wider than one peak would be, and there is no valley to
        divide it at. All of it is counted as monomer.",
      "i" = "To divide it, set {.arg monomer_start} or {.arg monomer_end}."
    ),
    class = "measure_sec_hidden_species"
  )
}

#' Treat weak signal ahead of the monomer as baseline
#'
#' Compares a running mean with the threshold, because single readings of a
#' noisy baseline cross it at random. An early peak must also stand out from the
#' noise. It then keeps its flanks down to the threshold.
#' @noRd
.sec_drop_weak_early_signal <- function(
  location,
  value,
  start,
  end,
  threshold
) {
  inside <- location >= start & location <= end
  if (!any(inside) || threshold <= 0) {
    return(value)
  }
  if (.sec_noise_sd(value) <= 1e-6 * max(abs(value))) {
    strong <- value >= threshold * max(value[inside])
  } else {
    local <- .sec_local_mean(value)
    height <- threshold * max(local$mean[inside])
    error <- .sec_effective_noise(value) / sqrt(local$count)
    strong <- .sec_grow_runs(
      local$mean > pmax(height, 3 * error),
      local$mean > height
    )
  }
  value[location < start & !strong] <- 0
  value
}

#' @export
bake.step_sec_aggregates <- function(object, new_data, ...) {
  measures <- object$measures
  monomer_start <- object$monomer_start
  monomer_end <- object$monomer_end
  hmws_threshold <- object$hmws_threshold
  include_main_peak <- object$include_main_peak
  output_prefix <- object$output_prefix

  # Initialize output columns
  n_rows <- nrow(new_data)
  hmws_pct <- numeric(n_rows)
  monomer_pct <- numeric(n_rows)
  lmws_pct <- numeric(n_rows)
  main_start <- numeric(n_rows)
  main_end <- numeric(n_rows)

  no_area <- integer()
  hidden <- integer()

  # Use first measure column for analysis
  measure_col <- measures[1]

  for (i in seq_len(n_rows)) {
    m <- new_data[[measure_col]][[i]]
    location <- m$location
    value <- m$value

    # Early species have the lower elution position, whichever way it is stored
    ascending <- order(location)
    location <- location[ascending]
    value <- .sec_integrable_signal(value[ascending])

    limits <- .sec_monomer_limits(location, value, monomer_start, monomer_end)
    m_start <- limits$start
    m_end <- limits$end

    value <- .sec_drop_weak_early_signal(
      location,
      value,
      m_start,
      m_end,
      hmws_threshold
    )
    areas <- .sec_region_areas(location, value, m_start, m_end)
    total_area <- sum(areas)
    if (total_area <= 0) {
      no_area <- c(no_area, i)
      hmws_pct[i] <- monomer_pct[i] <- lmws_pct[i] <- NA_real_
      main_start[i] <- main_end[i] <- NA_real_
      next
    }
    hmws_pct[i] <- 100 * areas[["hmws"]] / total_area
    monomer_pct[i] <- 100 * areas[["monomer"]] / total_area
    lmws_pct[i] <- 100 * areas[["lmws"]] / total_area

    main_start[i] <- m_start
    main_end[i] <- m_end
    if (limits$hidden) {
      hidden <- c(hidden, i)
    }
  }
  .sec_warn_hidden_species(hidden)

  # Add output columns
  if (length(no_area) > 0) {
    cli::cli_warn(
      "No signal area in row{?s} {no_area}; percentages are {.code NA}."
    )
  }

  new_data[[paste0(output_prefix, "hmws")]] <- hmws_pct
  new_data[[paste0(output_prefix, "monomer")]] <- monomer_pct
  new_data[[paste0(output_prefix, "lmws")]] <- lmws_pct

  if (include_main_peak) {
    new_data[[paste0(output_prefix, "main_start")]] <- main_start
    new_data[[paste0(output_prefix, "main_end")]] <- main_end
  }

  tibble::as_tibble(new_data)
}

#' @export
print.step_sec_aggregates <- function(
  x,
  width = max(20, options()$width - 30),
  ...
) {
  title <- "SEC aggregate quantitation"
  if (x$trained) {
    cols_str <- paste(x$measures, collapse = ", ")
    cat(title, " on ", cols_str, sep = "")
  } else {
    cat(title)
  }
  cat("\n")
  invisible(x)
}

#' @rdname tidy.step_sec
#' @export
#' @keywords internal
tidy.step_sec_aggregates <- function(x, ...) {
  tibble::tibble(
    measures = list(x$measures),
    monomer_start = x$monomer_start %||% NA_real_,
    monomer_end = x$monomer_end %||% NA_real_,
    method = x$method,
    id = x$id
  )
}

#' @rdname required_pkgs.step_sec
#' @export
#' @keywords internal
required_pkgs.step_sec_aggregates <- function(x, ...) {
  c("measure.sec", "measure")
}
