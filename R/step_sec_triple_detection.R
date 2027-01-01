#' Triple detection: molecular weight, viscosity and size at each slice
#'
#' `step_sec_triple_detection()` creates a *specification* of a recipe step that
#' combines a concentration curve, one or two light scattering angles and a
#' viscometer. It returns the absolute molecular weight, intrinsic viscosity,
#' radius of gyration and hydrodynamic radius along the elution axis.
#'
#' @param recipe A recipe object.
#' @param concentration_col Name of the concentration measure column.
#' @param scattering_cols Named character vector of baseline-corrected light
#'   scattering columns. The names must match `angles` and
#'   `calibration_constants`, for example `c(rals = "rals", lals = "lals")`.
#' @param visc_col Name of the specific viscosity column from
#'   [step_sec_viscometer()].
#' @param dn_dc Refractive index increment in mL/g.
#' @param dn_dc_column Column of sample-specific dn/dc values, used in place of
#'   `dn_dc`.
#' @param calibration_constants Named vector that turns each scattering signal
#'   into excess Rayleigh ratio in 1/cm. An element called `viscometer`, when
#'   present, multiplies `visc_col`; leave `viscometer_constant` at 1 in
#'   [step_sec_viscometer()] so that it is not applied twice. The `constants` of
#'   [measure_sec_detector_calibration()] can be given as they are.
#' @param angles Named detection angles in degrees.
#' @param laser_wavelength Laser wavelength in nm.
#' @param solvent_ri Refractive index of the solvent, for example 1.405 for THF
#'   and 1.333 for water.
#' @param second_virial Second virial coefficient in mol mL/g^2. The default of
#'   zero is adequate at the low concentrations of most separations.
#' @param mh_a Mark-Houwink exponent of the sample in the solvent, used to
#'   estimate chain expansion. Its influence is small.
#' @param flory_constant Flory constant in 1/mol for the radius of gyration and
#'   viscosity in mL/g, before the correction for chain expansion.
#' @param tails What to do with slices too noisy to give a molecular weight.
#'   `"fit"` continues the trend of the trusted slices; `"none"` leaves them
#'   missing, which [step_sec_mw_averages()] does not accept.
#' @param max_error Largest relative standard error of a trusted slice.
#' @param min_signal Smallest trusted signal as a fraction of the maximum.
#' @param output_mw,output_iv,output_rg,output_rh Names of the new columns for
#'   molecular weight (g/mol), intrinsic viscosity (`viscosity_units`), radius
#'   of gyration (nm) and hydrodynamic radius (nm). The step stops with an error
#'   if the data already have one of its output columns.
#' @param output_summary Name of a list column with one tibble per injection,
#'   described below.
#' @param viscosity_units `"dL/g"` or `"mL/g"`.
#' @param concentration_unit Unit of the concentration curve, `"mg/mL"` or
#'   `"g/mL"`. Needed only when the curve does not record it.
#' @param dn_dc_rel_error Optional relative standard uncertainty of the sample's
#'   `dn_dc`, propagated into [step_sec_mw_averages()] when
#'   `include_uncertainty = TRUE`. Default is `0`.
#' @param calibration_constant_rel_error Optional relative standard uncertainty
#'   of the scattering/RI calibration constants. Automatically populated when a
#'   [measure_sec_detector_calibration()] object with standard uncertainties is
#'   supplied to `calibration_constants`. Default is `0`.
#' @param injection_mass_rel_error Optional relative standard uncertainty of
#'   injected mass (when concentration relies on injected mass rather than
#'   calibrated RI). Default is `0`.
#' @param dn_dc_in_concentration Logical. `TRUE` (default for triple detection
#'   with calibrated RI) if `concentration_col` shares `dn_dc` (sensitivity 1);
#'   `FALSE` if concentration is independent of `dn_dc` (sensitivity 2).
#' @param role Not used by this step.
#' @param trained Logical indicating if the step has been trained.
#' @param skip Logical. Should the step be skipped when baking?
#' @param id Unique step identifier.
#'
#' @return An updated recipe with the new step added.
#'
#' @details
#' **Large molecules.** Light scattered at 90 degrees from a coil larger than
#' about 10 nm partly cancels, so a plain 90-degree result reads low. In
#' simulated samples it was 18% low at 500,000 g/mol and 45% low at 2 million.
#' This step estimates the size of the coil from its viscosity and corrects for
#' it, repeating until the molecular weight settles (Haney, below):
#'
#' \deqn{M = \frac{R_\theta}{K c P(\theta)}, \quad
#'   R_g = \frac{1}{\sqrt 6}\left(\frac{[\eta] M}{\Phi}\right)^{1/3}}
#'
#' \eqn{P} is the Debye function of a random coil and \eqn{\Phi} carries the
#' Ptitsyn-Eizner correction for chain expansion. The correction assumes flexible
#' linear or lightly branched chains. Use a low angle for compact, rigid or very
#' large molecules. With two angles the step weights each by its noise and moves
#' towards the low angle as the correction grows.
#'
#' **Intrinsic viscosity** is \eqn{\sqrt{2(\eta_{sp} - \ln(1+\eta_{sp}))}/c}, the
#' Solomon-Ciuta relation, which removes most of the effect of concentration.
#'
#' **Noisy tails.** Light scattering is weak where molecules are small, and
#' concentration is weak where they are large. Slices whose error exceeds
#' `max_error` are replaced by a straight line of log(M) against elution fitted
#' to the trusted slices. The line may not pass three times the outermost trusted
#' values. Slices without a reading stay missing. The step warns when more than
#' 10% of the mass depends on the line. Mn and Mz
#' are the averages most affected.
#'
#' **Summary.** Each tibble holds `mw_area` and `iv_area`, which come from ratios
#' of peak areas and need no tails. `mw_area` should agree with Mw from
#' [step_sec_mw_averages()]; a difference points to a delay, broadening or
#' baseline problem. `mz_area` weights slices by scattering, `form_factor_min`
#' is the strongest size correction applied (1 means none), `mw_by_angle` gives Mw
#' from each angle alone over the trusted slices when there are two angles, `measured_start`
#' and `measured_end` bound the trusted slices, and `extrapolated_mass` and
#' `extrapolated_iv` give the share of mass outside them.
#'
#' **Two angles.** Each angle should give the same molecular weight once the size
#' correction is made. The step warns when they differ by more than 10%. The usual
#' causes are detector constants from another date or gain setting, a baseline that
#' does not fit one detector, and dust in the low-angle signal. Averages then
#' depend on which angle dominates, so find the cause before using them.
#'
#' Run [step_sec_integration_window()] before this step, so that both use the
#' same limits. Correct delays with [step_sec_detector_delay()], and unequal peak
#' widths with [step_sec_detector_broadening()], first.
#'
#' @references
#' Haney, M. A. SEC-viscometry-right angle light scattering (SEC-VISC-RALS).
#' Waters library reference 990896.
#'
#' Viscotek Model 302 TDA detectors instrument manual, appendix A, for the
#' iteration and the Flory constant.
#'
#' @family sec-detectors
#' @seealso [measure_sec_detector_calibration()], [step_sec_mw_averages()]
#' @export
step_sec_triple_detection <- function(
  recipe,
  concentration_col = "ri",
  scattering_cols = c(rals = "rals"),
  visc_col = "specific_visc",
  dn_dc = NULL,
  dn_dc_column = NULL,
  calibration_constants,
  angles = c(rals = 90, lals = 7),
  laser_wavelength = 670,
  solvent_ri = 1.405,
  second_virial = 0,
  mh_a = 0.7,
  flory_constant = 2.55e23,
  tails = c("fit", "none"),
  max_error = 0.1,
  min_signal = 0.01,
  output_mw = "mw_triple",
  output_iv = "intrinsic_visc",
  output_rg = "rg",
  output_rh = "rh",
  output_summary = ".triple_detection",
  viscosity_units = c("dL/g", "mL/g"),
  concentration_unit = NULL,
  dn_dc_rel_error = 0,
  calibration_constant_rel_error = NULL,
  injection_mass_rel_error = 0,
  dn_dc_in_concentration = TRUE,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_triple_detection")
) {
  tails <- rlang::arg_match(tails)
  viscosity_units <- rlang::arg_match(viscosity_units)
  .sec_validate_angles(scattering_cols, angles)

  calibration_uncertainty <- NULL
  if (inherits(calibration_constants, "sec_detector_calibration")) {
    cal_obj <- calibration_constants
    calibration_constants <- cal_obj$constants
    if (
      is.null(calibration_constant_rel_error) &&
        !is.null(cal_obj$uncertainty)
    ) {
      sel_det <- names(scattering_cols)
      unc <- cal_obj$uncertainty
      if (is.list(unc$sensitivities)) {
        subset_named <- function(v) {
          if (is.numeric(v) && all(sel_det %in% names(v))) {
            v[sel_det]
          } else {
            v
          }
        }
        unc$sensitivities$mw <- subset_named(unc$sensitivities$mw)
        unc$sensitivities$mass_ls <- subset_named(unc$sensitivities$mass_ls)
        unc$sensitivities$iv_ls <- subset_named(unc$sensitivities$iv_ls)
      }
      calibration_uncertainty <- unc
      calibration_constant_rel_error <- if (isTRUE(dn_dc_in_concentration)) {
        by_det <- unc$ls_over_ri_rel_error_by_detector
        if (is.numeric(by_det) && all(sel_det %in% names(by_det))) {
          max(by_det[sel_det])
        } else {
          unc$ls_over_ri_rel_error %||% 0
        }
      } else {
        by_det <- unc$ls_rel_error_by_detector
        if (is.numeric(by_det) && all(sel_det %in% names(by_det))) {
          max(by_det[sel_det])
        } else {
          unc$ls_rel_error %||% 0
        }
      }
    }
  }
  calibration_constant_rel_error <- calibration_constant_rel_error %||% 0
  .sec_validate_rel_error(dn_dc_rel_error, "dn_dc_rel_error")
  .sec_validate_rel_error(
    calibration_constant_rel_error,
    "calibration_constant_rel_error"
  )
  .sec_validate_rel_error(injection_mass_rel_error, "injection_mass_rel_error")
  if (
    !is.numeric(calibration_constants) ||
      !all(names(scattering_cols) %in% names(calibration_constants)) ||
      !all(is.finite(calibration_constants)) ||
      any(calibration_constants <= 0)
  ) {
    cli::cli_abort(
      "{.arg calibration_constants} must give a positive number for each name in {.arg scattering_cols}."
    )
  }
  if (is.null(dn_dc) == is.null(dn_dc_column)) {
    cli::cli_abort("Give either {.arg dn_dc} or {.arg dn_dc_column}.")
  }
  if (!is.null(dn_dc)) {
    .sec_validate_nonzero_scalar(dn_dc, "dn_dc")
  }
  .sec_validate_positive_scalar(laser_wavelength, "laser_wavelength")
  .sec_validate_positive_scalar(solvent_ri, "solvent_ri")
  .sec_validate_positive_scalar(flory_constant, "flory_constant")
  .sec_validate_positive_scalar(max_error, "max_error")
  if (
    !rlang::is_scalar_double(second_virial) &&
      !rlang::is_scalar_integer(second_virial) ||
      !is.finite(second_virial)
  ) {
    cli::cli_abort("{.arg second_virial} must be one finite number.")
  }
  if (
    !is.numeric(mh_a) || length(mh_a) != 1 || !isTRUE(mh_a >= 0.5 & mh_a <= 0.8)
  ) {
    cli::cli_abort(c(
      "{.arg mh_a} must be between 0.5 and 0.8.",
      "i" = "The size correction holds for flexible coils only."
    ))
  }
  if (
    !is.numeric(min_signal) ||
      length(min_signal) != 1 ||
      !isTRUE(min_signal >= 0 & min_signal < 1)
  ) {
    cli::cli_abort("{.arg min_signal} must be a fraction from 0 to below 1.")
  }
  .sec_validate_concentration_unit(concentration_unit)

  recipes::add_step(
    recipe,
    step_sec_triple_detection_new(
      concentration_col = concentration_col,
      scattering_cols = scattering_cols,
      visc_col = visc_col,
      dn_dc = dn_dc,
      dn_dc_column = dn_dc_column,
      calibration_constants = calibration_constants[names(scattering_cols)],
      viscometer_constant = if (
        "viscometer" %in% names(calibration_constants)
      ) {
        calibration_constants[["viscometer"]]
      } else {
        1
      },
      angles = angles[names(scattering_cols)],
      laser_wavelength = laser_wavelength,
      solvent_ri = solvent_ri,
      second_virial = second_virial,
      mh_a = mh_a,
      flory_constant = flory_constant,
      tails = tails,
      max_error = max_error,
      min_signal = min_signal,
      output_mw = output_mw,
      output_iv = output_iv,
      output_rg = output_rg,
      output_rh = output_rh,
      output_summary = output_summary,
      viscosity_units = viscosity_units,
      concentration_unit = concentration_unit,
      concentration_unit_source = if (!is.null(concentration_unit)) "explicit",
      dn_dc_rel_error = dn_dc_rel_error,
      calibration_constant_rel_error = calibration_constant_rel_error,
      calibration_uncertainty = calibration_uncertainty,
      injection_mass_rel_error = injection_mass_rel_error,
      dn_dc_in_concentration = isTRUE(dn_dc_in_concentration),
      role = role,
      trained = trained,
      skip = skip,
      id = id
    )
  )
}

step_sec_triple_detection_new <- function(..., role, trained, skip, id) {
  recipes::step(
    subclass = "sec_triple_detection",
    ...,
    role = role,
    trained = trained,
    skip = skip,
    id = id
  )
}

#' @export
prep.step_sec_triple_detection <- function(x, training, info = NULL, ...) {
  check_for_measure(training)
  .sec_check_output_collision(
    c(
      output_mw = x$output_mw,
      output_iv = x$output_iv,
      output_rg = x$output_rg,
      output_rh = x$output_rh,
      output_summary = x$output_summary
    ),
    training
  )
  columns <- c(x$concentration_col, x$scattering_cols, x$visc_col)
  absent <- setdiff(columns, find_measure_cols(training))
  if (length(absent) > 0) {
    cli::cli_abort("Measure column{?s} {.val {absent}} not found.")
  }
  if (!is.null(x$dn_dc_column) && !x$dn_dc_column %in% names(training)) {
    cli::cli_abort("Column {.val {x$dn_dc_column}} not found.")
  }
  outputs <- c(
    x$output_mw,
    x$output_iv,
    x$output_rg,
    x$output_rh,
    x$output_summary
  )
  if (anyDuplicated(outputs) || any(outputs %in% columns)) {
    cli::cli_abort(
      "The output columns need names that differ from each other and from the inputs."
    )
  }
  x$concentration_unit_source <- x$concentration_unit_source %||% "inferred"
  x$concentration_unit <- .sec_resolve_concentration_unit(
    x$concentration_unit,
    training[[x$concentration_col]]
  )
  x$trained <- TRUE
  x
}

#' @export
bake.step_sec_triple_detection <- function(object, new_data, ...) {
  concentration_col <- object$concentration_col
  .sec_resolve_concentration_unit(
    object$concentration_unit,
    new_data[[concentration_col]],
    require_recorded = identical(object$concentration_unit_source, "inferred")
  )
  dn_dc <- if (is.null(object$dn_dc_column)) {
    rep(object$dn_dc, nrow(new_data))
  } else {
    new_data[[object$dn_dc_column]]
  }
  if (!is.numeric(dn_dc) || !all(is.finite(dn_dc)) || any(dn_dc == 0)) {
    cli::cli_abort("Each dn/dc value must be nonzero and finite.")
  }

  results <- lapply(seq_len(nrow(new_data)), function(i) {
    concentration <- new_data[[concentration_col]][[i]]
    curves <- lapply(object$scattering_cols, function(col) new_data[[col]][[i]])
    viscosity <- new_data[[object$visc_col]][[i]]
    for (curve in c(curves, list(viscosity))) {
      .sec_assert_aligned_curves(curve, concentration, "Detector")
    }
    metadata <- .sec_row_integration_metadata(new_data, i)
    .sec_scattering_slices(
      location = concentration$location,
      concentration = .sec_concentration_g_per_ml(
        concentration$value,
        object$concentration_unit
      ),
      rayleigh = Map(
        function(curve, constant) curve$value * constant,
        curves,
        object$calibration_constants
      ),
      angle = object$angles,
      optical_constant = .optical_constant(
        dn_dc[i],
        object$solvent_ri,
        object$laser_wavelength
      ),
      specific_viscosity = viscosity$value * object$viscometer_constant,
      window = metadata$integration_range,
      excluded = metadata$excluded_regions,
      second_virial = object$second_virial,
      solvent_ri = object$solvent_ri,
      wavelength_cm = object$laser_wavelength * 1e-7,
      mh_a = object$mh_a,
      flory_constant = object$flory_constant,
      min_signal = object$min_signal,
      max_error = object$max_error,
      tails = object$tails
    )
  })

  curve <- function(name, factor = 1) {
    new_measure_list(lapply(seq_along(results), function(i) {
      new_measure_tbl(
        location = new_data[[concentration_col]][[i]]$location,
        value = results[[i]][[name]] * factor
      )
    }))
  }
  viscosity_factor <- if (identical(object$viscosity_units, "dL/g")) 0.01 else 1
  abs_meta <- .sec_absolute_uncertainty_meta(
    dn_dc_rel_error = object$dn_dc_rel_error %||% 0,
    calibration_constant_rel_error = object$calibration_constant_rel_error %||%
      0,
    calibration_uncertainty = object$calibration_uncertainty,
    injection_mass_rel_error = object$injection_mass_rel_error %||% 0,
    dn_dc_in_concentration = object$dn_dc_in_concentration %||% TRUE,
    slice_rel_se = lapply(results, `[[`, "scatter_rel_se"),
    visc_rel_se = lapply(results, `[[`, "visc_rel_se"),
    visc_cal_phi = lapply(results, `[[`, "visc_cal_phi"),
    virial_gamma = lapply(results, `[[`, "virial_gamma"),
    detector_gamma = lapply(results, `[[`, "detector_gamma"),
    size_beta = lapply(results, `[[`, "size_beta"),
    tail_info = lapply(results, `[[`, "tail_info"),
    iv_tail_info = lapply(results, `[[`, "iv_tail_info")
  )
  mw <- .sec_tag_mw_curve(
    curve("mw"),
    source = concentration_col,
    scale = "absolute",
    calibration = list(absolute_uncertainty = abs_meta)
  )
  attr(mw, "sec_scattering_basis") <- "calibrated_triple_detection"
  attr(mw, "sec_scattering_source") <- concentration_col
  iv <- curve("iv", viscosity_factor)
  attr(iv, "sec_intrinsic_viscosity_unit") <- object$viscosity_units

  new_data[[object$output_mw]] <- mw
  new_data[[object$output_iv]] <- iv
  new_data[[object$output_rg]] <- curve("rg")
  new_data[[object$output_rh]] <- curve("rh")
  new_data[[object$output_summary]] <- lapply(results, function(x) {
    x$summary$iv_area <- x$summary$iv_area * viscosity_factor
    x$summary
  })
  no_viscosity <- vapply(results, function(x) all(is.na(x$iv)), FALSE)
  if (any(no_viscosity)) {
    count <- sum(no_viscosity)
    cli::cli_warn(
      c(
        "The viscometer signal is unusable in {count} injection{?s}, so no molecular weight is given there.",
        "i" = "Without a viscosity the 90-degree signal cannot be corrected for molecular size. Check {.val {object$visc_col}}, or use {.fn step_sec_lals} with a low angle."
      ),
      class = "measure_sec_no_viscosity"
    )
  }
  .sec_warn_tails(lapply(results[!no_viscosity], `[[`, "summary"))
  .sec_warn_angles(lapply(results, `[[`, "summary"))
  tibble::as_tibble(new_data)
}

#' Warn when two angles give different molecular weights
#' @noRd
.sec_warn_angles <- function(summaries, limit = 0.1) {
  spread <- vapply(
    summaries,
    function(x) {
      mw <- x$mw_by_angle[[1L]]
      if (is.null(mw)) {
        return(0)
      }
      # A detector that gave no signal disagrees completely.
      if (!all(is.finite(mw)) || any(mw <= 0)) {
        return(Inf)
      }
      max(mw) / min(mw) - 1
    },
    0
  )
  high <- spread > limit
  if (any(high)) {
    count <- sum(high)
    worst <- which.max(spread)
    mw <- summaries[[worst]]$mw_by_angle[[1L]]
    by <- if (is.finite(max(spread))) {
      paste0(", by up to ", round(100 * max(spread)), "%")
    } else {
      ". One detector gave no usable signal"
    }
    values <- paste(
      names(mw),
      format(signif(mw, 3), big.mark = ",", scientific = FALSE, trim = TRUE)
    )
    cli::cli_warn(
      c(
        "The scattering angles disagree on molecular weight in {count} injection{?s}{by}.",
        "x" = "Largest difference: {.val {values}} g/mol.",
        "i" = "Check that the detector constants belong to this run and that each baseline fits."
      ),
      class = "measure_sec_angle_disagreement"
    )
  }
  invisible(spread)
}

#' Warn when a result rests on extrapolated or missing slices
#' @noRd
.sec_warn_tails <- function(summaries, limit = 0.1) {
  share <- vapply(summaries, `[[`, 0, "extrapolated_mass")
  measured <- vapply(summaries, function(x) !is.na(x$measured_start), FALSE)
  if (!all(measured)) {
    failed <- sum(!measured)
    cli::cli_warn(
      c(
        "Light scattering gave no molecular weight for {failed} injection{?s}.",
        "i" = "No slice had enough scattering and concentration signal together. Check delays, baselines and calibration."
      ),
      class = "measure_sec_no_scattering"
    )
  }
  high <- measured & is.finite(share) & share > limit
  if (any(high)) {
    count <- sum(high)
    worst <- round(100 * max(share[high]))
    cli::cli_warn(
      c(
        "In {count} injection{?s} the molecular weight of up to {worst}% of the mass is extrapolated.",
        "x" = "Signals there are too weak. Mn and Mz depend on the extrapolation most.",
        "i" = "Inject more, or average repeat runs."
      ),
      class = "measure_sec_extrapolated_tails"
    )
  }
  invisible(share)
}

#' @export
print.step_sec_triple_detection <- function(
  x,
  width = max(20, options()$width - 30),
  ...
) {
  cat(
    "SEC triple detection (",
    paste0(names(x$scattering_cols), " ", x$angles, " deg", collapse = ", "),
    ", viscometer)",
    if (x$trained) paste0(" -> ", x$output_mw),
    "\n",
    sep = ""
  )
  invisible(x)
}

#' @rdname tidy.step_sec
#' @export
#' @keywords internal
tidy.step_sec_triple_detection <- function(x, ...) {
  tibble::tibble(
    detector = names(x$scattering_cols),
    measure = unname(x$scattering_cols),
    angle = unname(x$angles),
    calibration_constant = unname(x$calibration_constants),
    concentration_col = x$concentration_col,
    visc_col = x$visc_col,
    output_mw = x$output_mw,
    id = x$id
  )
}

#' @rdname required_pkgs.step_sec
#' @export
#' @keywords internal
required_pkgs.step_sec_triple_detection <- function(x, ...) {
  c("measure.sec", "measure")
}
