# ==============================================================================
# step_sec_universal_cal
#
# Universal calibration for SEC using hydrodynamic volume
# ==============================================================================

#' Universal Calibration for SEC
#'
#' `step_sec_universal_cal()` creates a *specification* of a recipe step that
#' applies universal calibration to determine molecular weight from retention
#' data and either Mark-Houwink parameters or a measured intrinsic viscosity.
#'
#' @param recipe A recipe object.
#' @param measures Character vector of measure columns. The first one supplies
#'   the elution axis. If `NULL`, uses all measure columns.
#' @param calibration The calibration curve, as one of:
#'   \itemize{
#'     \item a data frame with a `retention` column and one of `log_mw`
#'       (log10 molecular weight of the standards), `mw`, or `log_eta_m`
#'       (log10 of \[eta\]M). A cubic is fitted, so at least four different
#'       retention values are needed. If several of these columns are present,
#'       the first in this order is used.
#'     \item an `lm` model that predicts the log10 molecular weight of the
#'       standards from `retention`.
#'   }
#' @param calibration_col Name of a list column holding one calibration per
#'   sample, in either form above. Supply this or `calibration`, not both.
#' @param intrinsic_visc_col Optional measure column with the sample's intrinsic
#'   viscosity at each slice, from [step_sec_intrinsic_visc()] or
#'   [step_sec_triple_detection()]. When supplied, molecular weight comes from
#'   this measured viscosity, and `K_sample` and `a_sample` are not used.
#' @param K_sample,a_sample Mark-Houwink K and a (alpha) for the sample polymer.
#'   Required unless `intrinsic_visc_col` is supplied.
#' @param K_standard Mark-Houwink K for the calibration standard polymer.
#'   Default is 0.000114 (polystyrene in THF, dL/g). Not used with `log_eta_m`.
#' @param a_standard Mark-Houwink a for the calibration standard.
#'   Default is 0.716 (polystyrene in THF). Not used with `log_eta_m`.
#' @param output_col Name for the output molecular weight column.
#'   Default is `"mw_universal"`. The step stops with an error if the data
#'   already have a column with this name.
#' @param viscosity_units Unit shared by `K_standard`, `K_sample`, `log_eta_m` and
#'   the intrinsic viscosity curve: `"dL/g"` (default) or `"mL/g"`. The step
#'   stops with an error if the curve was recorded in the other unit.
#' @param role Role for generated columns.
#' @param trained Logical indicating if the step has been trained.
#' @param skip Logical. Should the step be skipped when baking?
#' @param id Unique step identifier.
#'
#' @return An updated recipe with molecular weight calculated via universal
#'   calibration.
#'
#' @details
#' Universal calibration is based on the principle that polymers with the
#' same hydrodynamic volume elute at the same retention time, regardless of
#' chemical structure. The hydrodynamic volume is proportional to \[eta\]M:
#'
#' \deqn{V_h \propto [\eta] \cdot M}
#'
#' **The Universal Calibration Curve:**
#' \deqn{\log([\eta] \cdot M)_{sample} = \log([\eta] \cdot M)_{standard}}
#'
#' At the same retention volume, using Mark-Houwink equations:
#' \deqn{[\eta] = K \cdot M^a}
#'
#' We can solve for sample MW:
#' \deqn{M_{sample} = \left(\frac{K_{std} \cdot M_{std}^{1+a_{std}}}{K_{sample}}\right)^{\frac{1}{1+a_{sample}}}}
#'
#' With a measured intrinsic viscosity, the sample's Mark-Houwink parameters are
#' not needed:
#' \deqn{M_{sample} = \frac{([\eta] \cdot M)_{standard}}{[\eta]_{sample}}}
#'
#' Slices without a positive intrinsic viscosity are `NA`.
#'
#' **Mark-Houwink Parameters (THF, 25C, K in dL/g):**
#' \itemize{
#'   \item Polystyrene: K = 0.000114, a = 0.716
#'   \item PMMA: K = 0.000128, a = 0.690
#'   \item Polyisoprene: K = 0.000251, a = 0.728
#'   \item Polybutadiene: K = 0.000457, a = 0.693
#' }
#'
#' @note
#' Universal calibration requires:
#' \itemize{
#'   \item Known Mark-Houwink parameters for the standard, and for the sample
#'     unless its intrinsic viscosity is measured
#'   \item Calibration with narrow standards (typically polystyrene)
#'   \item Same solvent and temperature for all measurements
#' }
#'
#' For absolute MW determination, consider using MALS detection instead.
#'
#' @family sec-calibration
#' @export
#'
#' @examples
#' library(recipes)
#' library(measure)
#'
#' # Polystyrene standards
#' standards <- data.frame(
#'   retention = 10:16,
#'   log_mw = seq(7, 4, by = -0.5)
#' )
#'
#' # PMMA elutes together with polystyrene of the same hydrodynamic volume
#' volume <- seq(12, 15, by = 0.05)
#' mw_ps <- 10^(12 - 0.5 * volume)
#' mw_pmma <- (0.000114 * mw_ps^1.716 / 0.000128)^(1 / 1.690)
#' run <- data.frame(
#'   sample_id = "PMMA",
#'   volume = volume,
#'   ri_signal = exp(-(volume - 13.5)^2 / (2 * 0.3^2)),
#'   visc_dl_g = 0.000128 * mw_pmma^0.690
#' )
#'
#' rec <- recipe(ri_signal + visc_dl_g + volume ~ sample_id, data = run) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(volume),
#'     col_name = "ri"
#'   ) |>
#'   step_measure_input_long(
#'     visc_dl_g,
#'     location = vars(volume),
#'     col_name = "intrinsic_visc"
#'   )
#'
#' # Convert the polystyrene calibration to PMMA
#' result <- rec |>
#'   step_sec_universal_cal(
#'     measures = "ri",
#'     calibration = standards,
#'     K_sample = 0.000128, # PMMA
#'     a_sample = 0.690,
#'     K_standard = 0.000114, # PS (default)
#'     a_standard = 0.716
#'   ) |>
#'   prep() |>
#'   bake(new_data = NULL)
#' all.equal(result$mw_universal[[1]]$value, mw_pmma)
#'
#' # Use the measured intrinsic viscosity instead of K_sample and a_sample
#' result <- rec |>
#'   step_sec_universal_cal(
#'     measures = "ri",
#'     calibration = standards,
#'     intrinsic_visc_col = "intrinsic_visc"
#'   ) |>
#'   prep() |>
#'   bake(new_data = NULL)
#' all.equal(result$mw_universal[[1]]$value, mw_pmma)
step_sec_universal_cal <- function(
  recipe,
  measures = NULL,
  calibration = NULL,
  calibration_col = NULL,
  intrinsic_visc_col = NULL,
  K_sample = NULL,
  a_sample = NULL,
  K_standard = 0.000114,
  a_standard = 0.716,
  output_col = "mw_universal",
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_universal_cal"),
  viscosity_units = c("dL/g", "mL/g")
) {
  viscosity_units <- rlang::arg_match(viscosity_units)

  # Validate Mark-Houwink parameters
  if (is.null(intrinsic_visc_col) && (is.null(K_sample) || is.null(a_sample))) {
    cli::cli_abort(
      "Mark-Houwink parameters {.arg K_sample} and {.arg a_sample} are required without {.arg intrinsic_visc_col}."
    )
  }

  if (!is.null(K_sample) && (!is.numeric(K_sample) || K_sample <= 0)) {
    cli::cli_abort("{.arg K_sample} must be a positive number.")
  }
  if (
    !is.null(a_sample) &&
      (!is.numeric(a_sample) || a_sample <= 0 || a_sample > 1)
  ) {
    cli::cli_abort("{.arg a_sample} must be between 0 and 1.")
  }

  if (is.null(calibration) && is.null(calibration_col)) {
    cli::cli_abort(
      "Either {.arg calibration} or {.arg calibration_col} must be specified."
    )
  }
  if (!is.null(calibration) && !is.null(calibration_col)) {
    cli::cli_abort(
      "Supply {.arg calibration} or {.arg calibration_col}, not both."
    )
  }

  recipes::add_step(
    recipe,
    step_sec_universal_cal_new(
      measures = measures,
      calibration = calibration,
      calibration_col = calibration_col,
      intrinsic_visc_col = intrinsic_visc_col,
      K_sample = K_sample,
      a_sample = a_sample,
      K_standard = K_standard,
      a_standard = a_standard,
      output_col = output_col,
      role = role,
      trained = trained,
      skip = skip,
      id = id,
      viscosity_units = viscosity_units
    )
  )
}

step_sec_universal_cal_new <- function(
  measures,
  calibration,
  calibration_col,
  intrinsic_visc_col,
  K_sample,
  a_sample,
  K_standard,
  a_standard,
  output_col,
  role,
  trained,
  skip,
  id,
  viscosity_units
) {
  recipes::step(
    subclass = "sec_universal_cal",
    measures = measures,
    calibration = calibration,
    calibration_col = calibration_col,
    intrinsic_visc_col = intrinsic_visc_col,
    K_sample = K_sample,
    a_sample = a_sample,
    K_standard = K_standard,
    a_standard = a_standard,
    output_col = output_col,
    role = role,
    trained = trained,
    skip = skip,
    id = id,
    viscosity_units = viscosity_units
  )
}

#' @export
prep.step_sec_universal_cal <- function(x, training, info = NULL, ...) {
  check_for_measure(training)
  .sec_check_output_collision(c(output_col = x$output_col), training)

  # Find measure columns if not specified
  if (is.null(x$measures)) {
    measures <- find_measure_cols(training)
  } else {
    measures <- x$measures
  }

  calibration <- x$calibration
  if (is.null(x$calibration_col)) {
    .fit_universal_calibration(calibration)
  } else {
    purrr::walk(
      .universal_calibration_column(training, x$calibration_col),
      .fit_universal_calibration
    )
  }
  if (!is.null(x$intrinsic_visc_col)) {
    .check_universal_viscosity(
      training,
      x$intrinsic_visc_col,
      x$viscosity_units
    )
  }

  step_sec_universal_cal_new(
    measures = measures,
    calibration = calibration,
    calibration_col = x$calibration_col,
    intrinsic_visc_col = x$intrinsic_visc_col,
    K_sample = x$K_sample,
    a_sample = x$a_sample,
    K_standard = x$K_standard,
    a_standard = x$a_standard,
    output_col = x$output_col,
    role = x$role,
    trained = TRUE,
    skip = x$skip,
    id = x$id,
    viscosity_units = x$viscosity_units
  )
}

#' Extract the calibration list column
#' @noRd
.universal_calibration_column <- function(data, column) {
  if (!column %in% names(data)) {
    cli::cli_abort("Calibration column {.val {column}} not found.")
  }
  calibrations <- data[[column]]
  if (!is.list(calibrations) || is.data.frame(calibrations)) {
    cli::cli_abort(
      "Calibration column {.val {column}} must be a list column with one calibration per sample."
    )
  }
  calibrations
}

#' Fit one calibration curve
#' @return A list with the `fit` and what it predicts, `"log_mw"` or
#'   `"log_eta_m"`.
#' @noRd
.fit_universal_calibration <- function(calibration) {
  if (inherits(calibration, "lm")) {
    return(list(fit = calibration, predicts = "log_mw"))
  }
  if (!is.data.frame(calibration)) {
    cli::cli_abort("Calibration must be a data frame or fitted model.")
  }
  if (!"retention" %in% names(calibration)) {
    cli::cli_abort("Calibration data must contain a {.field retention} column.")
  }

  predicts <- "log_mw"
  if ("log_mw" %in% names(calibration)) {
    response <- calibration$log_mw
  } else if ("mw" %in% names(calibration)) {
    response <- log10(calibration$mw)
  } else if ("log_eta_m" %in% names(calibration)) {
    response <- calibration$log_eta_m
    predicts <- "log_eta_m"
  } else {
    cli::cli_abort(
      "Calibration data must contain a {.field log_mw}, {.field mw}, or {.field log_eta_m} column."
    )
  }

  points <- data.frame(retention = calibration$retention, response = response)
  points <- points[is.finite(points$retention) & is.finite(points$response), ]
  if (length(unique(points$retention)) < 4) {
    cli::cli_abort(
      "Calibration data needs at least four different {.field retention} values."
    )
  }
  list(
    fit = stats::lm(response ~ poly(retention, 3), data = points),
    predicts = predicts
  )
}

#' Check the intrinsic viscosity column and its recorded unit
#' @noRd
.check_universal_viscosity <- function(data, column, viscosity_units) {
  if (!column %in% find_measure_cols(data)) {
    cli::cli_abort(
      "Intrinsic viscosity column {.val {column}} not found in measure columns."
    )
  }
  recorded <- attr(data[[column]], "sec_intrinsic_viscosity_unit", exact = TRUE)
  if (!is.null(recorded) && !identical(recorded, viscosity_units)) {
    cli::cli_abort(
      c(
        "Intrinsic viscosity column {.val {column}} is in {recorded}, but {.arg viscosity_units} is {.val {viscosity_units}}.",
        "i" = "The curve and the Mark-Houwink K values must use the same unit."
      )
    )
  }
}

#' Convert hydrodynamic volume to sample MW using Mark-Houwink
#' @noRd
.convert_mw_universal <- function(log_eta_m, K_sample, a_sample) {
  # [eta] * M is the same for standard and sample at one retention volume.
  # With [eta] = K * M^a, log([eta] * M) = log(K) + (1 + a) * log(M)
  10^((log_eta_m - log10(K_sample)) / (1 + a_sample))
}

#' @export
bake.step_sec_universal_cal <- function(object, new_data, ...) {
  K_standard <- object$K_standard
  a_standard <- object$a_standard
  viscosity_col <- object$intrinsic_visc_col

  if (is.null(object$calibration_col)) {
    shared <- .fit_universal_calibration(object$calibration)
    calibrations <- rep(list(shared), nrow(new_data))
  } else {
    calibrations <- purrr::map(
      .universal_calibration_column(new_data, object$calibration_col),
      .fit_universal_calibration
    )
  }
  if (!is.null(viscosity_col)) {
    .check_universal_viscosity(new_data, viscosity_col, object$viscosity_units)
  }

  # Calculate MW for each sample
  curves <- new_data[[object$measures[1]]] # First measure column for location

  mw_list <- purrr::map(seq_len(nrow(new_data)), function(i) {
    curve <- curves[[i]]
    calibration <- calibrations[[i]]

    predicted <- unname(stats::predict(
      calibration$fit,
      newdata = data.frame(retention = curve$location)
    ))
    log_eta_m <- if (identical(calibration$predicts, "log_eta_m")) {
      predicted
    } else {
      log10(K_standard) + (1 + a_standard) * predicted
    }

    if (is.null(viscosity_col)) {
      mw_sample <- .convert_mw_universal(
        log_eta_m,
        object$K_sample,
        object$a_sample
      )
    } else {
      viscosity <- new_data[[viscosity_col]][[i]]
      .sec_assert_aligned_curves(
        curve,
        viscosity,
        "calibrated signal and intrinsic viscosity"
      )
      eta <- viscosity$value
      eta[!is.finite(eta) | eta <= 0] <- NA_real_
      mw_sample <- 10^log_eta_m / eta
    }

    # Handle edge cases
    mw_sample[mw_sample < 100] <- NA_real_
    mw_sample[mw_sample > 1e10] <- NA_real_

    new_measure_tbl(location = curve$location, value = mw_sample)
  })

  new_data[[object$output_col]] <- new_measure_list(mw_list)

  tibble::as_tibble(new_data)
}

#' @export
print.step_sec_universal_cal <- function(
  x,
  width = max(20, options()$width - 30),
  ...
) {
  title <- if (is.null(x$intrinsic_visc_col)) {
    sprintf(
      "SEC universal calibration (K=%.2e, a=%.3f)",
      x$K_sample,
      x$a_sample
    )
  } else {
    paste0("SEC universal calibration (viscosity: ", x$intrinsic_visc_col, ")")
  }
  if (x$trained) {
    cat(title, " -> ", x$output_col, sep = "")
  } else {
    cat(title)
  }
  cat("\n")
  invisible(x)
}

#' @rdname tidy.step_sec
#' @export
#' @keywords internal
tidy.step_sec_universal_cal <- function(x, ...) {
  tibble::tibble(
    K_sample = x$K_sample %||% NA_real_,
    a_sample = x$a_sample %||% NA_real_,
    K_standard = x$K_standard,
    a_standard = x$a_standard,
    intrinsic_visc_col = x$intrinsic_visc_col %||% NA_character_,
    output_col = x$output_col,
    id = x$id
  )
}

#' @rdname required_pkgs.step_sec
#' @export
#' @keywords internal
required_pkgs.step_sec_universal_cal <- function(x, ...) {
  c("measure.sec", "measure")
}
