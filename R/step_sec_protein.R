# ==============================================================================
# step_sec_protein
#
# Convenience workflow wrapper for protein SEC analysis
# ==============================================================================

#' Protein SEC Analysis Workflow
#'
#' `step_sec_protein()` creates a *specification* of a recipe step that
#' provides a streamlined workflow for protein SEC analysis, combining
#' baseline correction, aggregate quantitation, and optionally oligomer
#' analysis in a single step.
#'
#' @param recipe A recipe object.
#' @param measures Character vector of measure columns to analyze. If `NULL`,
#'   analyzes all measure columns.
#' @param type Analysis type:
#'   - `"native"` (default): Native conditions (aqueous buffer, non-denaturing)
#'   - `"denaturing"`: Denaturing conditions (e.g., with SDS or guanidine)
#' @param monomer_mw Expected monomer molecular weight in Da. Required for
#'   oligomer analysis if `include_oligomer = TRUE`.
#' @param monomer_start Start of the monomer peak region (in location units).
#'   If `NULL`, automatically determined, as described in [step_sec_aggregates()].
#' @param monomer_end End of the monomer peak region. If `NULL`, automatically
#'   determined.
#' @param extinction_coef Extinction coefficient for UV-based concentration.
#'   If `NULL`, signal remains in raw units.
#' @param aggregate_threshold Minimum fraction of the total peak area to report
#'   as aggregate or fragment. Default is 0.001 (0.1%). A smaller aggregate or
#'   fragment area is reported as 0 and left out of the total.
#' @param baseline_method Method for baseline correction. One of `"linear"`
#'   (default), `"median"`, or `"spline"`.
#' @param baseline_left_frac Fraction of chromatogram start for baseline.
#'   Default is 0.05.
#' @param baseline_right_frac Fraction of chromatogram end for baseline.
#'   Default is 0.05.
#' @param include_oligomer Logical. Include detailed oligomer analysis?
#'   Default is `TRUE` if `monomer_mw` is provided.
#' @param output_prefix Prefix for output columns. Default is `"protein_"`.
#' @param role Role for generated columns.
#' @param trained Logical indicating if the step has been trained.
#' @param skip Logical. Should the step be skipped when baking?
#' @param id Unique step identifier.
#'
#' @return An updated recipe with new columns:
#' \describe{
#'   \item{protein_hmws_pct}{Percent high molecular weight species}
#'   \item{protein_monomer_pct}{Percent monomer}
#'   \item{protein_lmws_pct}{Percent low molecular weight species}
#'   \item{protein_main_start}{Start of main peak region}
#'   \item{protein_main_end}{End of main peak region}
#' }
#'
#' If `include_oligomer = TRUE` and `monomer_mw` is provided:
#' \describe{
#'   \item{protein_monomer_oligo_pct}{Percent monomer (from oligomer analysis)}
#'   \item{protein_dimer_pct}{Percent dimer; see Details}
#'   \item{protein_trimer_pct}{Percent trimer; see Details}
#'   \item{protein_hmw_oligo_pct}{Percent in all peaks before the monomer,
#'     including any dimer and trimer}
#'   \item{protein_lmw_oligo_pct}{Percent fragments}
#'   \item{protein_species_count}{Number of detected species}
#' }
#'
#' @details
#' This step provides a convenient "one-stop" workflow for protein SEC analysis,
#' suitable for biopharmaceutical characterization. It combines:
#'
#' 1. **Baseline correction**: SEC-optimized linear or median baseline
#' 2. **Aggregate quantitation**: HMWS/monomer/LMWS percentages
#' 3. **Oligomer analysis** (optional): Detailed species identification
#'
#' Baseline noise keeps its sign, so it cancels instead of adding area. A
#' chromatogram without any area gives `NA` with a warning.
#'
#' **Dimer and trimer:** This step has no molecular weight data, so it cannot
#' tell which early peak is a dimer or a trimer. When peaks elute before the
#' monomer, `protein_dimer_pct` and `protein_trimer_pct` are `NA`, with a
#' warning, and those peaks are counted in `protein_hmw_oligo_pct`. To identify
#' them, use [step_sec_oligomer()] with a molecular weight column.
#'
#' **Native vs Denaturing:**
#' \itemize{
#'   \item **Native**: Preserves quaternary structure; use for oligomer analysis
#'   \item **Denaturing**: Disrupts non-covalent interactions; use for
#'     covalent aggregate detection
#' }
#'
#' **Regulatory Context:**
#' Aggregate analysis is critical for biopharmaceutical characterization:
#' \itemize{
#'   \item ICH Q6B requires aggregate content specification
#'   \item USP <129> provides guidance on aggregate testing
#'   \item Typical specifications: HMWS < 5%, Monomer > 95%
#' }
#'
#' **For More Control:**
#' For advanced analysis or custom workflows, use the individual steps:
#' - [step_sec_baseline()] for baseline correction
#' - [step_sec_uv()] for UV signal processing
#' - [step_sec_aggregates()] for HMWS/monomer/LMWS
#' - [step_sec_oligomer()] for detailed species analysis
#'
#' @family sec-protein
#' @seealso [step_sec_aggregates()], [step_sec_oligomer()]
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
#'   )
#'
#' # Basic protein SEC workflow
#' rec |>
#'   step_sec_protein(monomer_mw = 150000, include_oligomer = FALSE) |>
#'   prep() |>
#'   bake(new_data = NULL) |>
#'   dplyr::select(dplyr::starts_with("protein_"))
#'
#' # Native mAb analysis with oligomer detection
#' result <- rec |>
#'   step_sec_protein(
#'     type = "native",
#'     monomer_mw = 150000,
#'     extinction_coef = 1.4,
#'     include_oligomer = TRUE
#'   ) |>
#'   prep() |>
#'   bake(new_data = NULL)
#' result$protein_species_count
#'
#' # Denaturing conditions (SDS-SEC)
#' rec |>
#'   step_sec_protein(type = "denaturing", monomer_mw = 150000) |>
#'   prep() |>
#'   bake(new_data = NULL) |>
#'   dplyr::select(dplyr::starts_with("protein_"))
step_sec_protein <- function(
  recipe,
  measures = NULL,
  type = c("native", "denaturing"),
  monomer_mw = NULL,
  monomer_start = NULL,
  monomer_end = NULL,
  extinction_coef = NULL,
  aggregate_threshold = 0.001,
  baseline_method = c("linear", "median", "spline"),
  baseline_left_frac = 0.05,
  baseline_right_frac = 0.05,
  include_oligomer = NULL,
  output_prefix = "protein_",
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_protein")
) {
  type <- match.arg(type)
  baseline_method <- match.arg(baseline_method)

  # Auto-determine oligomer inclusion
  if (is.null(include_oligomer)) {
    include_oligomer <- !is.null(monomer_mw)
  }

  # Validate oligomer requires monomer_mw
  if (include_oligomer && is.null(monomer_mw)) {
    cli::cli_abort(
      c(
        "Oligomer analysis requires {.arg monomer_mw}.",
        "i" = "Either provide {.arg monomer_mw} or set {.arg include_oligomer = FALSE}."
      )
    )
  }

  # Validate monomer_mw if provided
  if (!is.null(monomer_mw)) {
    if (!is.numeric(monomer_mw) || monomer_mw <= 0) {
      cli::cli_abort("{.arg monomer_mw} must be a positive number.")
    }
    if (monomer_mw < 10000 || monomer_mw > 1000000) {
      cli::cli_warn(
        c(
          "Monomer MW ({monomer_mw} Da) is outside typical protein range (10-1000 kDa).",
          "i" = "Verify the molecular weight is correct."
        )
      )
    }
  }

  # Validate aggregate_threshold
  if (
    !is.numeric(aggregate_threshold) ||
      aggregate_threshold < 0 ||
      aggregate_threshold > 1
  ) {
    cli::cli_abort("{.arg aggregate_threshold} must be between 0 and 1.")
  }

  recipes::add_step(
    recipe,
    step_sec_protein_new(
      measures = measures,
      type = type,
      monomer_mw = monomer_mw,
      monomer_start = monomer_start,
      monomer_end = monomer_end,
      extinction_coef = extinction_coef,
      aggregate_threshold = aggregate_threshold,
      baseline_method = baseline_method,
      baseline_left_frac = baseline_left_frac,
      baseline_right_frac = baseline_right_frac,
      include_oligomer = include_oligomer,
      output_prefix = output_prefix,
      role = role,
      trained = trained,
      skip = skip,
      id = id
    )
  )
}

step_sec_protein_new <- function(
  measures,
  type,
  monomer_mw,
  monomer_start,
  monomer_end,
  extinction_coef,
  aggregate_threshold,
  baseline_method,
  baseline_left_frac,
  baseline_right_frac,
  include_oligomer,
  output_prefix,
  role,
  trained,
  skip,
  id
) {
  recipes::step(
    subclass = "sec_protein",
    measures = measures,
    type = type,
    monomer_mw = monomer_mw,
    monomer_start = monomer_start,
    monomer_end = monomer_end,
    extinction_coef = extinction_coef,
    aggregate_threshold = aggregate_threshold,
    baseline_method = baseline_method,
    baseline_left_frac = baseline_left_frac,
    baseline_right_frac = baseline_right_frac,
    include_oligomer = include_oligomer,
    output_prefix = output_prefix,
    role = role,
    trained = trained,
    skip = skip,
    id = id
  )
}

#' @export
prep.step_sec_protein <- function(x, training, info = NULL, ...) {
  check_for_measure(training)

  # Find measure columns if not specified
  if (is.null(x$measures)) {
    measures <- find_measure_cols(training)
  } else {
    measures <- x$measures
  }

  step_sec_protein_new(
    measures = measures,
    type = x$type,
    monomer_mw = x$monomer_mw,
    monomer_start = x$monomer_start,
    monomer_end = x$monomer_end,
    extinction_coef = x$extinction_coef,
    aggregate_threshold = x$aggregate_threshold,
    baseline_method = x$baseline_method,
    baseline_left_frac = x$baseline_left_frac,
    baseline_right_frac = x$baseline_right_frac,
    include_oligomer = x$include_oligomer,
    output_prefix = x$output_prefix,
    role = x$role,
    trained = TRUE,
    skip = x$skip,
    id = x$id
  )
}

#' @export
bake.step_sec_protein <- function(object, new_data, ...) {
  measures <- object$measures
  type <- object$type
  monomer_mw <- object$monomer_mw
  monomer_start <- object$monomer_start
  monomer_end <- object$monomer_end
  extinction_coef <- object$extinction_coef
  aggregate_threshold <- object$aggregate_threshold
  baseline_method <- object$baseline_method
  baseline_left_frac <- object$baseline_left_frac
  baseline_right_frac <- object$baseline_right_frac
  include_oligomer <- object$include_oligomer
  output_prefix <- object$output_prefix

  # Validate measures is not empty
  if (length(measures) == 0) {
    cli::cli_abort(
      c(
        "No measure columns available for protein SEC analysis.",
        "i" = "Ensure your recipe includes step_measure_input_*() before this step."
      )
    )
  }

  n_rows <- nrow(new_data)
  measure_col <- measures[1]

  # Inform user about analysis type
  if (type == "denaturing") {
    cli::cli_inform(
      c(
        "i" = "Running denaturing SEC analysis.",
        "*" = "HMW species represent covalent aggregates (non-reducible).",
        "*" = "Native oligomers are disrupted under these conditions."
      )
    )
  }

  # Initialize output columns
  hmws_pct <- numeric(n_rows)
  monomer_pct <- numeric(n_rows)
  lmws_pct <- numeric(n_rows)
  main_start <- numeric(n_rows)
  main_end <- numeric(n_rows)

  # Oligomer columns (if requested)
  if (include_oligomer) {
    oligo_species <- c("monomer", "dimer", "trimer", "hmw", "lmw")
    oligo_pct <- list()
    for (sp in oligo_species) {
      oligo_pct[[sp]] <- numeric(n_rows)
    }
    species_count <- integer(n_rows)
  }

  unidentified_rows <- integer()
  hidden_rows <- integer()

  for (i in seq_len(n_rows)) {
    m <- new_data[[measure_col]][[i]]
    # Early species have the lower elution position, whichever way it is stored
    ascending <- order(m$location)
    location <- m$location[ascending]
    value <- m$value[ascending]

    # 1. Baseline correction
    value <- .apply_protein_baseline(
      location,
      value,
      left_frac = baseline_left_frac,
      right_frac = baseline_right_frac,
      method = baseline_method
    )
    value <- .sec_integrable_signal(value)

    # 2. Apply extinction coefficient (if provided)
    if (!is.null(extinction_coef)) {
      value <- value / extinction_coef
    }

    # 3. Aggregate analysis
    agg_result <- .calculate_aggregates(
      location,
      value,
      monomer_start = monomer_start,
      monomer_end = monomer_end,
      threshold = aggregate_threshold
    )

    hmws_pct[i] <- agg_result$hmws_pct
    monomer_pct[i] <- agg_result$monomer_pct
    lmws_pct[i] <- agg_result$lmws_pct
    main_start[i] <- agg_result$main_start
    main_end[i] <- agg_result$main_end
    if (agg_result$hidden) {
      hidden_rows <- c(hidden_rows, i)
    }

    # 4. Oligomer analysis (if requested)
    if (include_oligomer) {
      oligo_result <- .calculate_oligomers(
        location,
        value,
        monomer_mw = monomer_mw,
        mw_tolerance = 0.15
      )

      if (isTRUE(oligo_result$analysis_failed)) {
        cli::cli_warn(
          c(
            "Oligomer analysis failed for row {i}.",
            "i" = "No peaks detected or zero signal area.",
            "i" = "Check chromatogram quality for this sample."
          )
        )
      }

      if (isTRUE(oligo_result$hmw_pct > 0)) {
        unidentified_rows <- c(unidentified_rows, i)
      }

      for (sp in oligo_species) {
        oligo_pct[[sp]][i] <- oligo_result[[paste0(sp, "_pct")]] %||% NA_real_
      }
      species_count[i] <- oligo_result$species_count
    }
  }

  .sec_warn_hidden_species(hidden_rows)

  if (anyNA(monomer_pct)) {
    cli::cli_warn(
      "No signal area in row{?s} {which(is.na(monomer_pct))}; percentages are {.code NA}."
    )
  }

  if (length(unidentified_rows) > 0) {
    cli::cli_warn(
      c(
        "Cannot tell dimer from trimer or larger species without molecular weight data.",
        "i" = "Peaks elute before the monomer in {length(unidentified_rows)} row{?s}; dimer and trimer are {.val {NA}} there.",
        "i" = "Use {.fn step_sec_oligomer} with {.arg mw_column} to identify them."
      ),
      class = "measure_sec_unidentified_oligomers"
    )
  }

  # Add output columns
  new_data[[paste0(output_prefix, "hmws_pct")]] <- hmws_pct
  new_data[[paste0(output_prefix, "monomer_pct")]] <- monomer_pct
  new_data[[paste0(output_prefix, "lmws_pct")]] <- lmws_pct
  new_data[[paste0(output_prefix, "main_start")]] <- main_start
  new_data[[paste0(output_prefix, "main_end")]] <- main_end

  if (include_oligomer) {
    for (sp in oligo_species) {
      col_name <- if (sp == "monomer") {
        paste0(output_prefix, "monomer_oligo_pct")
      } else if (sp == "hmw") {
        paste0(output_prefix, "hmw_oligo_pct")
      } else if (sp == "lmw") {
        paste0(output_prefix, "lmw_oligo_pct")
      } else {
        paste0(output_prefix, sp, "_pct")
      }
      new_data[[col_name]] <- oligo_pct[[sp]]
    }
    new_data[[paste0(output_prefix, "species_count")]] <- species_count
  }

  tibble::as_tibble(new_data)
}

#' Apply baseline correction for protein SEC
#' @noRd
.apply_protein_baseline <- function(
  location,
  value,
  left_frac,
  right_frac,
  method
) {
  n <- length(value)
  value[is.na(value)] <- 0

  left_n <- max(1, floor(n * left_frac))
  right_n <- max(1, floor(n * right_frac))

  left_idx <- seq_len(left_n)
  right_idx <- seq(n - right_n + 1, n)

  if (method == "median") {
    left_val <- stats::median(value[left_idx], na.rm = TRUE)
    right_val <- stats::median(value[right_idx], na.rm = TRUE)
  } else {
    left_val <- mean(value[left_idx], na.rm = TRUE)
    right_val <- mean(value[right_idx], na.rm = TRUE)
  }

  if (method == "spline" && n > 10) {
    # Use spline through baseline regions
    baseline_x <- c(location[left_idx], location[right_idx])
    baseline_y <- c(value[left_idx], value[right_idx])
    spline_fit <- tryCatch(
      stats::smooth.spline(baseline_x, baseline_y, df = 4),
      error = function(e) NULL
    )
    if (is.null(spline_fit)) {
      cli::cli_warn(
        "Spline baseline fit failed; using linear interpolation."
      )
      baseline <- seq(left_val, right_val, length.out = n)
    } else {
      baseline <- stats::predict(spline_fit, location)$y
    }
  } else if (method == "spline" && n <= 10) {
    cli::cli_warn(
      "Spline baseline requires > 10 points; using linear interpolation."
    )
    baseline <- seq(left_val, right_val, length.out = n)
  } else {
    # Linear interpolation
    baseline <- seq(left_val, right_val, length.out = n)
  }

  value - baseline
}

#' Calculate aggregate percentages
#' @noRd
.calculate_aggregates <- function(
  location,
  value,
  monomer_start,
  monomer_end,
  threshold
) {
  limits <- .sec_monomer_limits(location, value, monomer_start, monomer_end)
  m_start <- limits$start
  m_end <- limits$end

  areas <- .sec_region_areas(location, value, m_start, m_end)
  total_area <- sum(areas)

  if (total_area <= 0) {
    return(
      list(
        hmws_pct = NA_real_,
        monomer_pct = NA_real_,
        lmws_pct = NA_real_,
        main_start = NA_real_,
        main_end = NA_real_,
        hidden = FALSE
      )
    )
  }

  hmws_area <- areas[["hmws"]]
  mono_area <- areas[["monomer"]]
  lmws_area <- areas[["lmws"]]

  min_area <- threshold * total_area
  if (hmws_area < min_area) {
    total_area <- total_area - hmws_area
    hmws_area <- 0
  }
  if (lmws_area < min_area) {
    total_area <- total_area - lmws_area
    lmws_area <- 0
  }

  list(
    hmws_pct = 100 * hmws_area / total_area,
    monomer_pct = 100 * mono_area / total_area,
    lmws_pct = 100 * lmws_area / total_area,
    main_start = m_start,
    main_end = m_end,
    hidden = limits$hidden
  )
}

#' Calculate oligomer percentages
#' @noRd
.calculate_oligomers <- function(location, value, monomer_mw, mw_tolerance) {
  # Detect peaks
  peaks <- .detect_peaks(location, value)

  if (length(peaks) == 0) {
    return(
      list(
        monomer_pct = NA_real_,
        dimer_pct = NA_real_,
        trimer_pct = NA_real_,
        hmw_pct = NA_real_,
        lmw_pct = NA_real_,
        species_count = 0,
        analysis_failed = TRUE
      )
    )
  }

  total_area <- .sec_total_area(location, value, peaks)
  if (total_area <= 0) {
    return(
      list(
        monomer_pct = NA_real_,
        dimer_pct = NA_real_,
        trimer_pct = NA_real_,
        hmw_pct = NA_real_,
        lmw_pct = NA_real_,
        species_count = 0,
        analysis_failed = TRUE
      )
    )
  }

  # Calculate peak areas and find largest (assumed monomer)
  peak_areas <- sapply(peaks, function(p) {
    .peak_area(location, value, p$start_idx, p$end_idx)
  })

  monomer_idx <- which.max(peak_areas)
  monomer_rt <- peaks[[monomer_idx]]$apex_location

  # Assign species by retention time (no MW data). Early peaks cannot be told
  # apart, so dimer and trimer are only known when there are none.
  species_pct <- list(
    monomer_pct = 0,
    dimer_pct = 0,
    trimer_pct = 0,
    hmw_pct = 0,
    lmw_pct = 0
  )

  for (j in seq_along(peaks)) {
    pct <- 100 * peak_areas[j] / total_area
    rt <- peaks[[j]]$apex_location

    if (j == monomer_idx) {
      species_pct$monomer_pct <- species_pct$monomer_pct + pct
    } else if (rt < monomer_rt) {
      # Earlier elution = higher MW (aggregate)
      species_pct$hmw_pct <- species_pct$hmw_pct + pct
      species_pct$dimer_pct <- NA_real_
      species_pct$trimer_pct <- NA_real_
    } else {
      # Later elution = lower MW (fragment)
      species_pct$lmw_pct <- species_pct$lmw_pct + pct
    }
  }

  species_pct$species_count <- length(peaks)
  species_pct$analysis_failed <- FALSE

  species_pct
}

#' @export
print.step_sec_protein <- function(
  x,
  width = max(20, options()$width - 30),
  ...
) {
  title <- paste0("SEC protein analysis (", x$type, ")")
  if (x$trained) {
    if (!is.null(x$monomer_mw)) {
      cat(
        title,
        ", monomer MW = ",
        format(x$monomer_mw, big.mark = ","),
        " Da",
        sep = ""
      )
    } else {
      cat(title)
    }
  } else {
    cat(title)
  }
  cat("\n")
  invisible(x)
}

#' @rdname tidy.step_sec
#' @export
#' @keywords internal
tidy.step_sec_protein <- function(x, ...) {
  tibble::tibble(
    type = x$type,
    monomer_mw = x$monomer_mw %||% NA_real_,
    include_oligomer = x$include_oligomer,
    baseline_method = x$baseline_method,
    aggregate_threshold = x$aggregate_threshold,
    id = x$id
  )
}

#' @rdname required_pkgs.step_sec
#' @export
#' @keywords internal
required_pkgs.step_sec_protein <- function(x, ...) {
  c("measure.sec", "measure")
}
