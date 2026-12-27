# ==============================================================================
# SEC Quality Control Functions
#
# System suitability, column performance, and quality metrics
# ==============================================================================

#' Calculate Peak Resolution
#'
#' Calculates the resolution between two chromatographic peaks using the
#' USP or EP formula.
#'
#' @param retention_1 Retention time of the first peak (earlier eluting).
#' @param retention_2 Retention time of the second peak (later eluting).
#' @param width_1 Peak width of the first peak. See `width_type` for units.
#' @param width_2 Peak width of the second peak.
#' @param width_type Type of peak width measurement:
#'   \itemize{
#'     \item `"baseline"` (default): Width at baseline (Wb)
#'     \item `"half_height"`: Width at half height (W0.5h)
#'     \item `"tangent"`: Width from tangent lines at inflection points
#'   }
#' @param method Resolution formula to use:
#'   \itemize{
#'     \item `"usp"` (default): Rs = 2(t2 - t1) / (w1 + w2)
#'     \item `"ep"`: Rs = 1.18(t2 - t1) / (w1_0.5h + w2_0.5h)
#'   }
#'
#' @return Numeric resolution value. Rs > 1.5 indicates baseline separation.
#'
#' @details
#' Resolution quantifies the degree of separation between adjacent peaks:
#'
#' **USP Formula (baseline width):**
#' \deqn{R_s = \frac{2(t_2 - t_1)}{W_{b1} + W_{b2}}}
#'
#' **EP Formula (half-height width):**
#' \deqn{R_s = \frac{1.18(t_2 - t_1)}{W_{0.5h,1} + W_{0.5h,2}}}
#'
#' **Interpretation:**
#' \itemize{
#'   \item Rs < 1.0: Peaks overlap significantly
#'   \item Rs = 1.0: ~94% separation (4 sigma)
#'   \item Rs = 1.5: Baseline separation (~99.7%)
#'   \item Rs > 2.0: Complete separation with gap
#' }
#'
#' @family sec-qc
#' @export
#'
#' @examples
#' # Calculate resolution between monomer and dimer
#' measure_sec_resolution(
#'   retention_1 = 8.2,   # dimer (elutes first in SEC)
#'   retention_2 = 9.5,   # monomer
#'   width_1 = 0.4,
#'   width_2 = 0.5
#' )
measure_sec_resolution <- function(
  retention_1,
  retention_2,
  width_1,
  width_2,
  width_type = c("baseline", "half_height", "tangent"),
  method = c("usp", "ep")
) {
  width_type <- match.arg(width_type)
  method <- match.arg(method)

  # Validate inputs
  if (!is.numeric(retention_1) || !is.numeric(retention_2)) {
    cli::cli_abort("Retention times must be numeric.")
  }
  if (!is.numeric(width_1) || !is.numeric(width_2)) {
    cli::cli_abort("Peak widths must be numeric.")
  }
  if (width_1 <= 0 || width_2 <= 0) {
    cli::cli_abort("Peak widths must be positive.")
  }

  # Ensure proper order (peak 1 should elute before peak 2)
  if (retention_1 > retention_2) {
    temp <- retention_1
    retention_1 <- retention_2
    retention_2 <- temp
    temp <- width_1
    width_1 <- width_2
    width_2 <- temp
  }

  delta_t <- retention_2 - retention_1

  if (method == "ep" || identical(width_type, "half_height")) {
    # Harmonized USP <621> / EP 2.2.46 half-height resolution: Rs = 1.18*(t2 - t1)/(W0.5_1 + W0.5_2)
    Rs <- 1.18 * delta_t / (width_1 + width_2)
  } else {
    # Classical baseline/tangent width resolution: Rs = 2*(t2 - t1)/(Wb1 + Wb2)
    Rs <- 2 * delta_t / (width_1 + width_2)
  }

  Rs
}

#' Calculate Theoretical Plate Count
#'
#' Calculates the number of theoretical plates (N) for a chromatographic peak,
#' a measure of column efficiency.
#'
#' @param retention Retention time of the peak.
#' @param width Peak width. See `width_type` for measurement method.
#' @param width_type Type of peak width measurement:
#'   \itemize{
#'     \item `"half_height"` (default): Width at 50% height (W0.5h)
#'     \item `"baseline"`: Width at baseline from tangent lines (Wb)
#'     \item `"inflection"`: Width at inflection points (Wi)
#'   }
#' @param dead_time Column dead time (t0). If provided, calculates effective
#'   plates (N_eff) using adjusted retention time.
#'
#' @return Numeric plate count. Higher values indicate better efficiency.
#'
#' @details
#' Theoretical plate count measures column efficiency:
#'
#' **Half-height width (most common):**
#' \deqn{N = 5.54 \left(\frac{t_R}{W_{0.5h}}\right)^2}
#'
#' **Baseline width:**
#' \deqn{N = 16 \left(\frac{t_R}{W_b}\right)^2}
#'
#' **With dead time correction (effective plates):**
#' \deqn{N_{eff} = 5.54 \left(\frac{t_R - t_0}{W_{0.5h}}\right)^2}
#'
#' **Typical SEC Performance:**
#' \itemize{
#'   \item Analytical SEC columns: 10,000-40,000 plates/meter
#'   \item Preparative columns: 5,000-15,000 plates/meter
#'   \item UHPLC SEC: 50,000+ plates/meter
#' }
#'
#' @family sec-qc
#' @export
#'
#' @examples
#' # Calculate plate count for a monomer peak
#' measure_sec_plate_count(
#'   retention = 9.5,
#'   width = 0.25,
#'   width_type = "half_height"
#' )
#'
#' # With dead time for effective plates
#' measure_sec_plate_count(
#'   retention = 9.5,
#'   width = 0.25,
#'   dead_time = 3.0
#' )
measure_sec_plate_count <- function(
  retention,
  width,
  width_type = c("half_height", "baseline", "inflection"),
  dead_time = NULL
) {
  width_type <- match.arg(width_type)

  if (!is.numeric(retention) || retention <= 0) {
    cli::cli_abort("Retention time must be a positive number.")
  }
  if (!is.numeric(width) || width <= 0) {
    cli::cli_abort("Peak width must be a positive number.")
  }

  # Adjust retention if dead time provided
  if (!is.null(dead_time)) {
    if (!is.numeric(dead_time) || dead_time < 0) {
      cli::cli_abort("Dead time must be a non-negative number.")
    }
    if (dead_time >= retention) {
      cli::cli_abort("Dead time must be less than retention time.")
    }
    retention <- retention - dead_time
  }

  # Calculate N based on width type
  ratio <- retention / width

  N <- switch(
    width_type,
    "half_height" = 5.54 * ratio^2,
    "baseline" = 16 * ratio^2,
    "inflection" = 4 * ratio^2
  )

  N
}

#' Calculate Peak Asymmetry Factor
#'
#' Calculates the asymmetry factor (As) or tailing factor (Tf) for a
#' chromatographic peak.
#'
#' @param leading Width of the leading (front) half of the peak at the
#'   measurement height.
#' @param tailing Width of the tailing (back) half of the peak at the
#'   measurement height.
#' @param method Asymmetry calculation method:
#'   \itemize{
#'     \item `"usp"` (default): Tailing factor at 5% height
#'     \item `"ep"`: Asymmetry factor at 10% height
#'   }
#'
#' @return Numeric asymmetry value. Values > 1 indicate tailing, < 1 indicate
#'   fronting. Ideal value is 1.0.
#'
#' @details
#' Peak asymmetry indicates deviation from ideal Gaussian peak shape:
#'
#' **USP Tailing Factor (at 5% height):**
#' \deqn{T_f = \frac{W_{0.05}}{2f}}
#'
#' where W_0.05 is the width at 5% height and f is the leading half-width.
#'
#' **EP Asymmetry Factor (at 10% height):**
#' \deqn{A_s = \frac{b}{a}}
#'
#' where b is the tailing half-width and a is the leading half-width.
#'
#' **Interpretation:**
#' \itemize{
#'   \item As = 1.0: Symmetric (ideal)
#'   \item As < 0.9 or > 1.2: Slight asymmetry (acceptable)
#'   \item As < 0.8 or > 1.5: Significant asymmetry (investigate)
#'   \item As > 2.0: Severe tailing (column/sample issue)
#' }
#'
#' @family sec-qc
#' @export
#'
#' @examples
#' # Calculate USP tailing factor
#' measure_sec_asymmetry(
#'   leading = 0.12,
#'   tailing = 0.15,
#'   method = "usp"
#' )
measure_sec_asymmetry <- function(
  leading,
  tailing,
  method = c("usp", "ep")
) {
  method <- match.arg(method)

  if (!is.numeric(leading) || leading <= 0) {
    cli::cli_abort("Leading width must be a positive number.")
  }
  if (!is.numeric(tailing) || tailing <= 0) {
    cli::cli_abort("Tailing width must be a positive number.")
  }

  if (method == "usp") {
    # USP Tailing Factor: Tf = (a + b) / 2a
    # where a = leading half-width, b = tailing half-width
    Tf <- (leading + tailing) / (2 * leading)
    return(Tf)
  } else {
    # EP Asymmetry Factor: As = b / a
    As <- tailing / leading
    return(As)
  }
}

#' Calculate Mass Recovery
#'
#' Calculates the mass recovery (percent of injected mass detected) for
#' SEC analysis.
#'
#' @param detected_mass Mass detected by integration of the chromatogram.
#' @param injected_mass Mass injected onto the column.
#' @param units Units for mass values. Both must be in the same units.
#'
#' @return Numeric recovery percentage (0-100+).
#'
#' @details
#' Mass recovery verifies that the analytical system is detecting all of the
#' injected sample:
#'
#' \deqn{\% Recovery = \frac{m_{detected}}{m_{injected}} \times 100}
#'
#' **Interpretation:**
#' \itemize{
#'   \item 95-105%: Excellent recovery (typical acceptance)
#'   \item 90-95% or 105-110%: Acceptable (investigate if persistent)
#'   \item < 90%: Low recovery - possible column adsorption, precipitation
#'   \item > 110%: High recovery - calibration issue, interference
#' }
#'
#' **Common Causes of Low Recovery:**
#' \itemize{
#'   \item Sample adsorption to column packing
#'   \item Sample precipitation or aggregation on-column
#'   \item Detector calibration drift
#'   \item Integration baseline errors
#'   \item Sample degradation
#' }
#'
#' @family sec-qc
#' @export
#'
#' @examples
#' # Calculate recovery
#' measure_sec_recovery(
#'   detected_mass = 0.195,
#'   injected_mass = 0.200
#' )
#' # Returns 97.5%
measure_sec_recovery <- function(
  detected_mass,
  injected_mass,
  units = "mg"
) {
  if (
    !is.numeric(detected_mass) ||
      length(detected_mass) != 1L ||
      !is.finite(detected_mass) ||
      detected_mass < 0
  ) {
    cli::cli_abort("Detected mass must be a non-negative number.")
  }
  if (
    !is.numeric(injected_mass) ||
      length(injected_mass) != 1L ||
      !is.finite(injected_mass) ||
      injected_mass <= 0
  ) {
    cli::cli_abort("Injected mass must be a positive number.")
  }

  recovery <- 100 * detected_mass / injected_mass

  recovery
}

#' System Suitability Test for SEC
#'
#' Performs comprehensive system suitability testing for SEC analysis,
#' evaluating resolution, plate count, asymmetry, and other quality metrics.
#'
#' @param data A data frame or tibble containing chromatogram data with at
#'   minimum retention times and peak parameters.
#' @param peaks A data frame with peak information. Must contain columns:
#'   \itemize{
#'     \item `retention`: Peak retention time
#'     \item `width`: Peak width at half height
#'     \item `area`: Peak area, required for replicate area precision
#'     \item `name`: Peak identity for resolution and replicate checks
#'     \item `replicate`: Injection ID. Supplying this column requests
#'       retention and area RSD for every peak across all injections.
#'   }
#' @param reference_peaks Two distinct peak names. Reports the lowest resolution
#'   across injections. Each peak must occur exactly once in each injection.
#' @param injected_mass,detected_mass Injected and independently measured
#'   recovered mass in the same units (for example, mg). Supplying either
#'   requests recovery. Normalized peak areas cannot replace measured mass.
#' @param criteria Named numeric limits overriding the defaults. Omitted
#'   limits keep their default values.
#' @param column_length Column length in cm (for plates per meter calculation).
#'
#' @return A list of class `sec_suitability` containing:
#'   \describe{
#'     \item{results}{Metrics with limits and decisions. Missing evidence
#'       gives an incomplete result and prevents an overall pass.}
#'     \item{status}{PASSED, FAILED or INCOMPLETE. A known failure takes precedence.}
#'     \item{passed}{Logical indicating if all criteria passed}
#'     \item{summary}{Character summary of results}
#'     \item{criteria}{Criteria used for evaluation}
#'   }
#'
#' @details
#' System suitability testing (SST) verifies that the chromatographic system
#' is performing adequately before, during, and after sample analysis.
#'
#' **Standard SEC SST Parameters:**
#' \itemize{
#'   \item Resolution: Rs >= 1.5 between critical pair
#'   \item Plate count: N >= specified minimum
#'   \item Tailing factor: 0.8 <= Tf <= 1.5
#'   \item Mass recovery: 95-105%
#'   \item Retention time RSD: <= 1.0%
#'   \item Peak area RSD: <= 2.0%
#' }
#'
#' **Regulatory References:**
#' \itemize{
#'   \item USP <621> Chromatography
#'   \item ICH Q2(R1) Validation
#'   \item EP 2.2.46 Chromatographic Separation Techniques
#' }
#'
#' @family sec-qc
#' @export
#'
#' @examples
#' \dontrun{
#' # Define peaks from integration results
#' peaks <- data.frame(
#'   name = c("aggregate", "dimer", "monomer", "fragment"),
#'   retention = c(7.2, 8.5, 9.8, 11.5),
#'   width = c(0.3, 0.25, 0.28, 0.35),
#'   area = c(2.1, 5.3, 89.2, 3.4)
#' )
#'
#' # Run system suitability
#' sst <- measure_sec_suitability(
#'   peaks = peaks,
#'   reference_peaks = c("dimer", "monomer"),
#'   injected_mass = 0.200, # mg
#'   detected_mass = 0.195, # mg from an independent calibration
#'   column_length = 30
#' )
#'
#' print(sst)
#' }
measure_sec_suitability <- function(
  data = NULL,
  peaks,
  reference_peaks = NULL,
  injected_mass = NULL,
  criteria = NULL,
  column_length = NULL,
  detected_mass = NULL
) {
  # Default criteria (typical biopharmaceutical)
  defaults <- list(
    resolution_min = 1.5,
    plate_count_min = 5000,
    tailing_min = 0.8,
    tailing_max = 1.5,
    recovery_min = 95,
    recovery_max = 105,
    retention_rsd_max = 1.0,
    area_rsd_max = 2.0
  )
  if (is.null(criteria)) {
    criteria <- defaults
  } else {
    valid_limit <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
    if (
      !is.list(criteria) ||
        is.null(names(criteria)) ||
        anyDuplicated(names(criteria)) ||
        !all(names(criteria) %in% names(defaults)) ||
        !all(vapply(criteria, valid_limit, logical(1)))
    ) {
      cli::cli_abort(
        "Supply a named list of finite numeric suitability criteria."
      )
    }
    defaults[names(criteria)] <- criteria
    criteria <- defaults
  }

  # Initialize results
  results <- list()
  incomplete <- function(criterion, reason) {
    list(value = NA_real_, criterion = criterion, passed = NA, reason = reason)
  }

  # Validate peaks input
  if (!is.data.frame(peaks)) {
    cli::cli_abort("{.arg peaks} must be a data frame.")
  }

  required_cols <- c("retention", "width")
  missing_cols <- setdiff(required_cols, names(peaks))
  if (length(missing_cols) > 0) {
    cli::cli_abort(
      "Missing required columns in {.arg peaks}: {.val {missing_cols}}."
    )
  }

  if (
    !nrow(peaks) ||
      !is.numeric(peaks$retention) ||
      !is.numeric(peaks$width) ||
      any(!is.finite(peaks$retention) | peaks$retention <= 0) ||
      any(!is.finite(peaks$width) | peaks$width <= 0)
  ) {
    cli::cli_abort(
      "Supply peaks with positive finite retention times and widths."
    )
  }
  replicated <- "replicate" %in% names(peaks)
  ids <- if (replicated) {
    as.character(peaks$replicate)
  } else {
    rep("1", nrow(peaks))
  }
  ids[!nzchar(trimws(ids))] <- NA_character_
  injections <- unique(ids[!is.na(ids)])
  peak_names <- as.character(
    peaks[["name"]] %||% rep(NA_character_, nrow(peaks))
  )
  peak_names[!nzchar(trimws(peak_names))] <- NA_character_

  if (!is.null(reference_peaks)) {
    if (
      !is.character(reference_peaks) ||
        length(reference_peaks) != 2L ||
        anyNA(reference_peaks) ||
        !all(nzchar(trimws(reference_peaks))) ||
        anyDuplicated(reference_peaks)
    ) {
      cli::cli_abort("Supply two distinct names in {.arg reference_peaks}.")
    }
    limit <- paste0(">= ", criteria$resolution_min)
    pair <- paste(reference_peaks, collapse = " / ")
    results$resolution <- incomplete(
      limit,
      paste("Need one of each peak per injection for", pair)
    )
    reference <- peak_names %in% reference_peaks
    if (any(reference) && length(injections)) {
      rs <- vapply(
        injections,
        function(id) {
          rows <- which(ids == id & reference)
          if (length(rows) != 2L || anyDuplicated(peak_names[rows])) {
            return(NA_real_)
          }
          measure_sec_resolution(
            peaks$retention[rows[1]],
            peaks$retention[rows[2]],
            peaks$width[rows[1]],
            peaks$width[rows[2]],
            width_type = "half_height"
          )
        },
        numeric(1)
      )
      observed <- rs[is.finite(rs)]
      unavailable <- injections[!is.finite(rs)]
      if (anyNA(ids[reference])) {
        unavailable <- c(unavailable, "unknown injection")
      }
      if (any(observed < criteria$resolution_min) || !length(unavailable)) {
        results$resolution <- list(
          value = min(observed),
          criterion = limit,
          passed = min(observed) >= criteria$resolution_min,
          peaks = pair,
          incomplete_injections = unavailable
        )
      }
    }
  }

  # Use the largest measured area for both plate count and tailing.
  areas <- peaks[["area"]]
  usable <- if (is.numeric(areas)) which(is.finite(areas)) else integer()
  main_peak_idx <- if (length(usable) > 0L) {
    usable[which.max(areas[usable])]
  } else {
    1L
  }

  N <- measure_sec_plate_count(
    retention = peaks$retention[main_peak_idx],
    width = peaks$width[main_peak_idx]
  )

  N_pass <- N >= criteria$plate_count_min

  results$plate_count <- list(
    value = round(N),
    criterion = paste0(">= ", criteria$plate_count_min),
    passed = N_pass
  )

  # Plates per meter (if column length provided)
  if (!is.null(column_length) && column_length > 0) {
    plates_per_m <- N / (column_length / 100)
    results$plates_per_meter <- list(
      value = round(plates_per_m),
      criterion = "informational",
      passed = NA
    )
  }

  # Tailing factor (if leading/tailing widths available, otherwise skip)
  if ("leading" %in% names(peaks) && "tailing" %in% names(peaks)) {
    Tf <- measure_sec_asymmetry(
      leading = peaks$leading[main_peak_idx],
      tailing = peaks$tailing[main_peak_idx]
    )

    Tf_pass <- Tf >= criteria$tailing_min && Tf <= criteria$tailing_max

    results$tailing_factor <- list(
      value = round(Tf, 2),
      criterion = paste0(criteria$tailing_min, "-", criteria$tailing_max),
      passed = Tf_pass
    )
  }

  if (!is.null(injected_mass) || !is.null(detected_mass)) {
    limit <- paste0(criteria$recovery_min, "-", criteria$recovery_max, "%")
    if (is.null(injected_mass) || is.null(detected_mass)) {
      results$recovery <- incomplete(
        limit,
        "Supply both injected and detected mass in the same units"
      )
    } else {
      recovery <- measure_sec_recovery(detected_mass, injected_mass)
      results$recovery <- list(
        value = round(recovery, 1),
        criterion = limit,
        passed = recovery >= criteria$recovery_min &&
          recovery <= criteria$recovery_max
      )
    }
  }

  if (replicated) {
    # Split drops missing labels. They prevent a precision pass but do not
    # erase a measured failure for a different, identified peak.
    groups <- split(seq_len(nrow(peaks)), peak_names)
    precision <- function(values, maximum) {
      limit <- paste0("<= ", maximum, "%")
      if (length(injections) < 2L || !length(groups)) {
        return(incomplete(limit, "Need named peaks in at least two injections"))
      }
      if (!is.numeric(values)) {
        return(incomplete(limit, "Need numeric values for every peak"))
      }

      rsd <- vapply(
        groups,
        function(i) {
          x <- values[i]
          if (
            anyNA(ids[i]) ||
              length(i) != length(injections) ||
              anyDuplicated(ids[i]) ||
              !all(is.finite(x)) ||
              any(x < 0) ||
              mean(x) <= 0
          ) {
            return(NA_real_)
          }
          100 * stats::sd(x) / mean(x)
        },
        numeric(1)
      )
      observed <- rsd[is.finite(rsd)]
      unavailable <- names(rsd)[!is.finite(rsd)]
      if (anyNA(peak_names)) {
        unavailable <- c(unavailable, "unnamed peak")
      }
      if (!any(observed > maximum) && length(unavailable)) {
        return(incomplete(
          limit,
          "Need one finite non-negative value per peak and injection and positive means"
        ))
      }
      list(
        value = round(max(observed), 2),
        criterion = limit,
        passed = max(observed) <= maximum,
        incomplete_peaks = unavailable
      )
    }
    results$retention_rsd <- precision(
      peaks$retention,
      criteria$retention_rsd_max
    )
    results$area_rsd <- precision(areas, criteria$area_rsd_max)
  }

  statuses <- vapply(results, .suitability_status, character(1))
  overall <- if ("FAIL" %in% statuses) {
    "FAILED"
  } else if ("INCOMPLETE" %in% statuses) {
    "INCOMPLETE"
  } else {
    "PASSED"
  }

  summary_lines <- character()
  for (metric in names(results)) {
    r <- results[[metric]]
    status <- statuses[[metric]]
    detail <- r$reason %||% format(r$value, nsmall = 1)
    if (length(r$incomplete_injections)) {
      detail <- paste(
        detail,
        "incomplete injections",
        paste(r$incomplete_injections, collapse = ", ")
      )
    }
    if (length(r$incomplete_peaks)) {
      detail <- paste(
        detail,
        "incomplete peaks",
        paste(r$incomplete_peaks, collapse = ", ")
      )
    }
    summary_lines <- c(
      summary_lines,
      sprintf(
        "%-20s: %s (%s) [%s]",
        gsub("_", " ", metric, fixed = TRUE),
        detail,
        r$criterion,
        status
      )
    )
  }

  # Create output object
  output <- list(
    results = results,
    passed = identical(overall, "PASSED"),
    status = overall,
    summary = paste(summary_lines, collapse = "\n"),
    criteria = criteria,
    n_peaks = nrow(peaks)
  )

  class(output) <- c("sec_suitability", "list")

  output
}

.suitability_status <- function(result) {
  if (!is.null(result$reason)) {
    return("INCOMPLETE")
  }
  if (identical(result$criterion, "informational")) {
    return("INFO")
  }
  if (isTRUE(result$passed)) "PASS" else "FAIL"
}

#' @export
print.sec_suitability <- function(x, ...) {
  cat("SEC System Suitability Test\n")
  cat(strrep("=", 50), "\n\n")

  cat("Overall Status: ")
  cat(x$status %||% if (x$passed) "PASSED" else "FAILED", "\n\n")

  cat("Results:\n")
  cat(strrep("-", 50), "\n")
  cat(x$summary, "\n")
  cat(strrep("-", 50), "\n")

  invisible(x)
}

#' @export
summary.sec_suitability <- function(object, ...) {
  cat("SEC System Suitability Summary\n\n")

  statuses <- vapply(object$results, .suitability_status, character(1))
  cat("Metrics evaluated:", length(statuses), "\n")
  cat("  Passed:", sum(statuses == "PASS"), "\n")
  cat("  Failed:", sum(statuses == "FAIL"), "\n")
  if ("INCOMPLETE" %in% statuses) {
    cat("  Incomplete:", sum(statuses == "INCOMPLETE"), "\n")
  }
  if ("INFO" %in% statuses) {
    cat("  Informational:", sum(statuses == "INFO"), "\n")
  }

  cat(
    "\nOverall:",
    object$status %||% if (object$passed) "PASSED" else "FAILED",
    "\n"
  )

  invisible(object)
}
