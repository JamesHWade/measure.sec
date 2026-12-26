# ==============================================================================
# step_sec_mals
#
# Multi-Angle Light Scattering processing for absolute MW
# ==============================================================================

#' Multi-Angle Light Scattering Processing for SEC
#'
#' `step_sec_mals()` creates a *specification* of a recipe step that processes
#' single-angle or true multi-angle light scattering (MALS) detector signals to
#' compute absolute molecular weight and, when two or more angles are supplied,
#' radius of gyration (\eqn{R_g}) via Zimm, Debye, or Berry angular
#' extrapolation.
#'
#' @param recipe A recipe object.
#' @param mals_col Character vector of light-scattering measure column names:
#'   one column for single-angle approximation, or two or more aligned columns
#'   for full multi-angle Zimm/Debye/Berry angular regression.
#' @param concentration_col Name of the concentration measure column (from
#'   `step_sec_concentration()` or similar).
#' @param concentration_unit Unit of the concentration curve: `"mg/mL"` or
#'   `"g/mL"`. When omitted, the training curve must record its unit. If prep
#'   infers the unit from that tag, baked curves must retain it. An explicit
#'   unit permits untagged baked curves, but any recorded tag must agree.
#' @param dn_dc Refractive index increment (mL/g). May be signed but must
#'   be finite and nonzero because the optical constant uses its square.
#'   Required for absolute MW unless `dn_dc_column` is provided.
#' @param dn_dc_column Column containing sample-specific finite, nonzero dn/dc
#'   values; either sign is valid.
#' @param wavelength Laser wavelength in nm. Default is 658 (common for MALS).
#' @param solvent_ri Solvent refractive index. Default is 1.333 (water).
#'   Common values: water = 1.333, THF = 1.407, toluene = 1.497.
#' @param angles Numeric vector of detection angles in degrees matching
#'   `mals_col` (default `90` for single-angle). Supply two or more distinct
#'   angles (e.g., `c(45, 90, 135)` or an 18-angle DAWN array) for multi-angle
#'   extrapolation.
#' @param formalism Angular extrapolation formalism: `"zimm"` (default),
#'   `"debye"`, or `"berry"`. Non-Zimm formalisms require at least 2 angles.
#' @param fit_order Polynomial order in \eqn{\sin^2(\theta/2)} for multi-angle
#'   fits: `1L` (default, linear) or `2L` (quadratic; requires at least 3
#'   angles).
#' @param second_virial Second virial coefficient \eqn{A_2} in
#'   \eqn{\mathrm{mol\,mL/g^2}} (default `0`).
#' @param calibration_constant Factor(s) converting detector signal(s) to excess
#'   Rayleigh ratio (\eqn{\mathrm{cm}^{-1}}): either a single positive scalar
#'   (applied to all angles after normalization) or a numeric vector matching
#'   `mals_col`. If `NULL`, results are relative and uncalibrated.
#' @param normalization_factors Optional per-angle photodiode normalization
#'   factors from [measure_sec_mals_normalize()] or a numeric vector matching
#'   `mals_col`, applied prior to `calibration_constant`.
#' @param output_mw Name for the molecular weight output column. Default is `"mw_mals"`.
#' @param output_rg Optional name for the radius of gyration output column (in
#'   nm). Requires at least 2 angles; `NULL` omits `Rg`.
#' @param output_summary Optional name of a list column storing per-injection
#'   multi-angle diagnostics (`mw_area`, `rg_z_nm`, `rg_w_nm`,
#'   `angular_r2_median`, `n_outlier_angles`, `isotropic_fraction`,
#'   `extrapolated_mass`).
#' @param reject_outliers Logical. In multi-angle mode (with at least
#'   `fit_order + 3` angles), reject single-angle dust spikes via robust MAD
#'   residual screening? Default is `FALSE`.
#' @param dn_dc_rel_error Optional relative standard uncertainty of `dn_dc`
#'   (e.g. `0.02` for 2%), propagated into [step_sec_mw_averages()] when
#'   `include_uncertainty = TRUE`. Default is `0`.
#' @param calibration_constant_rel_error Optional relative standard uncertainty
#'   of `calibration_constant`. Default is `0`.
#' @param injection_mass_rel_error Optional relative standard uncertainty of
#'   injected mass (for mass-normalized concentration). Default is `0`.
#' @param dn_dc_in_concentration Logical. Set `TRUE` when `concentration_col`
#'   comes from a calibrated RI detector sharing `dn_dc` (sensitivity of Mw to
#'   dn/dc is 1); default `FALSE` (independent concentration, sensitivity is 2).
#' @param min_signal Minimum signal threshold (as fraction of max) below which
#'   MW is set to NA. Default is 0.01.
#' @param tails What to do with slices too noisy to give a molecular weight.
#'   `"fit"` continues the straight-line trend of log(M) against elution from the
#'   trusted slices, so that [step_sec_mw_averages()] can use the whole peak.
#'   `"none"` leaves them missing. The step warns when more than 10% of the mass
#'   depends on the trend.
#' @param role Role for generated columns.
#' @param trained Logical indicating if the step has been trained.
#' @param skip Logical. Should the step be skipped when baking?
#' @param id Unique step identifier.
#'
#' @return An updated recipe with absolute MW (and optional `Rg` / summary)
#'   columns at each elution point. With no calibration constant the output is
#'   explicitly uncalibrated.
#'
#' @details
#' Calibrated light scattering determines absolute molar mass without polymer
#' standards using the Rayleigh-Gans-Debye relation:
#'
#' \deqn{\frac{K \cdot c}{R(\theta)} = \frac{1}{M_w P(\theta)} + 2A_2 c}
#'
#' where \eqn{K = \frac{4\pi^2 n_0^2 (dn/dc)^2}{N_A \lambda_0^4}}.
#'
#' With a single angle, the step uses the \eqn{P(\theta) \approx 1}
#' approximation. With two or more angles, each slice is fitted across
#' \eqn{u = \sin^2(\theta/2)} using weighted regression in the selected
#' formalism:
#' - **Zimm**: \eqn{K c / R_{\mathrm{eff}}(\theta)} vs \eqn{u}
#' - **Debye**: \eqn{R_{\mathrm{eff}}(\theta) / (K c)} vs \eqn{u}
#' - **Berry**: \eqn{\sqrt{K c / R_{\mathrm{eff}}(\theta)}} vs \eqn{u}
#'   (recommended for large polymers with \eqn{R_g > 50\text{ nm}})
#'
#' @family sec-detectors
#' @seealso [measure_sec_mals_normalize()], [measure_sec_conformation()]
#' @export
step_sec_mals <- function(
  recipe,
  mals_col = NULL,
  concentration_col = NULL,
  dn_dc = NULL,
  dn_dc_column = NULL,
  wavelength = 658,
  solvent_ri = 1.333,
  angles = 90,
  formalism = c("zimm", "debye", "berry"),
  calibration_constant = NULL,
  output_mw = "mw_mals",
  output_rg = NULL,
  min_signal = 0.01,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_mals"),
  concentration_unit = NULL,
  tails = c("fit", "none"),
  fit_order = 1L,
  second_virial = 0,
  normalization_factors = NULL,
  output_summary = NULL,
  reject_outliers = FALSE,
  dn_dc_rel_error = 0,
  calibration_constant_rel_error = 0,
  injection_mass_rel_error = 0,
  dn_dc_in_concentration = FALSE
) {
  tails <- rlang::arg_match(tails)
  formalism <- match.arg(formalism)

  # Validate inputs
  if (is.null(dn_dc) && is.null(dn_dc_column)) {
    cli::cli_abort(
      "Either {.arg dn_dc} or {.arg dn_dc_column} must be specified for absolute MW."
    )
  }

  if (!is.null(dn_dc)) {
    .sec_validate_nonzero_scalar(dn_dc, "dn_dc")
  }

  if (
    !is.numeric(wavelength) ||
      length(wavelength) != 1 ||
      !is.finite(wavelength) ||
      wavelength <= 0
  ) {
    cli::cli_abort("{.arg wavelength} must be a positive number (in nm).")
  }

  if (
    !is.numeric(solvent_ri) ||
      length(solvent_ri) != 1 ||
      !is.finite(solvent_ri) ||
      solvent_ri <= 0
  ) {
    cli::cli_abort("{.arg solvent_ri} must be a positive number.")
  }

  if (
    !is.numeric(angles) ||
      length(angles) < 1L ||
      !all(is.finite(angles)) ||
      any(angles <= 0) ||
      any(angles >= 180) ||
      anyDuplicated(angles)
  ) {
    cli::cli_abort(
      "{.arg angles} must be distinct finite angles between 0 and 180 degrees."
    )
  }

  is_multi_angle <- length(angles) > 1L
  if (is_multi_angle) {
    if (is.null(mals_col) || length(mals_col) != length(angles)) {
      cli::cli_abort(
        "Multi-angle extrapolation requires {.arg mals_col} to name one column per angle ({length(angles)} angles provided)."
      )
    }
  } else {
    if (!is.null(mals_col) && length(mals_col) != 1L) {
      cli::cli_abort(
        "Provide one angle per column in {.arg mals_col}."
      )
    }
    if (!identical(formalism, "zimm")) {
      cli::cli_abort(
        "Angular formalisms require at least 2 angles in {.arg angles}."
      )
    }
    if (!is.null(output_rg)) {
      cli::cli_abort(
        "Radius of gyration (Rg) requires at least 2 scattering angles."
      )
    }
  }

  if (
    !is.numeric(fit_order) ||
      length(fit_order) != 1L ||
      !fit_order %in% c(1, 2)
  ) {
    cli::cli_abort("{.arg fit_order} must be 1 or 2.")
  }
  fit_order <- as.integer(fit_order)
  if (is_multi_angle && length(angles) < fit_order + 1L) {
    cli::cli_abort(
      "A degree-{fit_order} angular fit requires at least {fit_order + 1L} angles."
    )
  }

  if (
    !is.numeric(second_virial) ||
      length(second_virial) != 1L ||
      !is.finite(second_virial)
  ) {
    cli::cli_abort("{.arg second_virial} must be a single finite number.")
  }

  if (inherits(normalization_factors, "sec_mals_normalization")) {
    normalization_factors <- normalization_factors$factors
  }
  if (!is.null(normalization_factors)) {
    if (
      !is.numeric(normalization_factors) ||
        length(normalization_factors) != length(angles) ||
        !all(is.finite(normalization_factors)) ||
        any(normalization_factors <= 0)
    ) {
      cli::cli_abort(
        "{.arg normalization_factors} must provide one positive finite factor per angle."
      )
    }
  }

  if (
    !is.numeric(min_signal) ||
      length(min_signal) != 1 ||
      !is.finite(min_signal) ||
      min_signal < 0 ||
      min_signal >= 1
  ) {
    cli::cli_abort(
      "{.arg min_signal} must be a finite fraction from 0 up to but not including 1."
    )
  }
  if (
    !is.null(concentration_unit) &&
      (!is.character(concentration_unit) ||
        length(concentration_unit) != 1 ||
        !concentration_unit %in% c("mg/mL", "g/mL"))
  ) {
    cli::cli_abort(
      "{.arg concentration_unit} must be {.val mg/mL} or {.val g/mL}."
    )
  }
  if (is.null(calibration_constant)) {
    cli::cli_warn(
      "No scattering calibration constant supplied; output is relative and uncalibrated."
    )
  } else if (
    !is.numeric(calibration_constant) ||
      !(length(calibration_constant) %in% c(1L, length(angles))) ||
      !all(is.finite(calibration_constant)) ||
      any(calibration_constant <= 0)
  ) {
    cli::cli_abort(
      "{.arg calibration_constant} must be a positive finite scalar or vector matching {.arg angles}."
    )
  }

  .sec_validate_rel_error(dn_dc_rel_error, "dn_dc_rel_error")
  .sec_validate_rel_error(
    calibration_constant_rel_error,
    "calibration_constant_rel_error"
  )
  .sec_validate_rel_error(injection_mass_rel_error, "injection_mass_rel_error")

  recipes::add_step(
    recipe,
    step_sec_mals_new(
      mals_col = mals_col,
      concentration_col = concentration_col,
      concentration_unit = concentration_unit,
      concentration_unit_source = if (is.null(concentration_unit)) {
        NULL
      } else {
        "explicit"
      },
      dn_dc = dn_dc,
      dn_dc_column = dn_dc_column,
      wavelength = wavelength,
      solvent_ri = solvent_ri,
      angles = angles,
      formalism = formalism,
      fit_order = fit_order,
      second_virial = second_virial,
      calibration_constant = calibration_constant,
      normalization_factors = normalization_factors,
      output_mw = output_mw,
      output_rg = output_rg,
      output_summary = output_summary,
      reject_outliers = isTRUE(reject_outliers),
      dn_dc_rel_error = dn_dc_rel_error,
      calibration_constant_rel_error = calibration_constant_rel_error,
      injection_mass_rel_error = injection_mass_rel_error,
      dn_dc_in_concentration = isTRUE(dn_dc_in_concentration),
      min_signal = min_signal,
      tails = tails,
      role = role,
      trained = trained,
      skip = skip,
      id = id
    )
  )
}

step_sec_mals_new <- function(
  mals_col,
  concentration_col,
  concentration_unit,
  concentration_unit_source,
  dn_dc,
  dn_dc_column,
  wavelength,
  solvent_ri,
  angles,
  formalism,
  fit_order = 1L,
  second_virial = 0,
  calibration_constant,
  normalization_factors = NULL,
  output_mw,
  output_rg,
  output_summary = NULL,
  reject_outliers = FALSE,
  dn_dc_rel_error = 0,
  calibration_constant_rel_error = 0,
  injection_mass_rel_error = 0,
  dn_dc_in_concentration = FALSE,
  min_signal,
  tails,
  role,
  trained,
  skip,
  id
) {
  recipes::step(
    subclass = "sec_mals",
    mals_col = mals_col,
    concentration_col = concentration_col,
    concentration_unit = concentration_unit,
    concentration_unit_source = concentration_unit_source,
    dn_dc = dn_dc,
    dn_dc_column = dn_dc_column,
    wavelength = wavelength,
    solvent_ri = solvent_ri,
    angles = angles,
    formalism = formalism,
    fit_order = fit_order,
    second_virial = second_virial,
    calibration_constant = calibration_constant,
    normalization_factors = normalization_factors,
    output_mw = output_mw,
    output_rg = output_rg,
    output_summary = output_summary,
    reject_outliers = reject_outliers,
    dn_dc_rel_error = dn_dc_rel_error,
    calibration_constant_rel_error = calibration_constant_rel_error,
    injection_mass_rel_error = injection_mass_rel_error,
    dn_dc_in_concentration = dn_dc_in_concentration,
    min_signal = min_signal,
    tails = tails,
    role = role,
    trained = trained,
    skip = skip,
    id = id
  )
}

#' Calculate optical constant K
#' @noRd
.optical_constant <- function(dn_dc, solvent_ri, wavelength_nm) {
  .sec_validate_nonzero_scalar(dn_dc, "dn_dc")
  .sec_validate_positive_scalar(solvent_ri, "solvent_ri")
  .sec_validate_positive_scalar(wavelength_nm, "wavelength")

  # K = 4 * pi^2 * n0^2 * (dn/dc)^2 / (NA * lambda^4)
  # wavelength in nm -> cm
  # dn/dc in mL/g = cm^3/g
  # K has units mol*cm^2/g^2 when lambda is in cm.

  lambda_cm <- wavelength_nm * 1e-7 # nm to cm
  NA_val <- .sec_avogadro

  K <- 4 * pi^2 * solvent_ri^2 * dn_dc^2 / (NA_val * lambda_cm^4)
  K
}

#' @export
prep.step_sec_mals <- function(x, training, info = NULL, ...) {
  check_for_measure(training)

  measure_cols <- find_measure_cols(training)

  # Find MALS column if not specified
  if (is.null(x$mals_col)) {
    mals_cols <- measure_cols[
      grepl(
        "mals|ls|light",
        measure_cols,
        ignore.case = TRUE
      )
    ]
    if (length(mals_cols) == 0) {
      cli::cli_abort(
        "No MALS column found. Specify {.arg mals_col} explicitly."
      )
    }
    mals_col <- mals_cols[1]
  } else {
    mals_col <- x$mals_col
    absent_mals <- setdiff(mals_col, measure_cols)
    if (length(absent_mals) > 0L) {
      cli::cli_abort(
        "MALS column{?s} {.val {absent_mals}} not found in measure columns."
      )
    }
  }

  # Find concentration column if not specified
  if (is.null(x$concentration_col)) {
    # Try to find RI or concentration column
    conc_cols <- measure_cols[
      grepl(
        "ri|conc",
        measure_cols,
        ignore.case = TRUE
      )
    ]
    if (length(conc_cols) == 0) {
      cli::cli_abort(
        "No concentration column found. Specify {.arg concentration_col} explicitly."
      )
    }
    concentration_col <- conc_cols[1]
  } else {
    concentration_col <- x$concentration_col
    if (!concentration_col %in% measure_cols) {
      cli::cli_abort(
        "Concentration column {.val {concentration_col}} not found in measure columns."
      )
    }
  }

  concentration_unit <- .sec_resolve_concentration_unit(
    x$concentration_unit,
    training[[concentration_col]]
  )
  concentration_unit_source <- if (is.null(x$concentration_unit)) {
    "inferred"
  } else {
    "explicit"
  }

  # Validate dn_dc_column exists if specified
  if (!is.null(x$dn_dc_column)) {
    if (!x$dn_dc_column %in% names(training)) {
      cli::cli_abort(
        "Column {.val {x$dn_dc_column}} not found in training data."
      )
    }
  }

  step_sec_mals_new(
    mals_col = mals_col,
    concentration_col = concentration_col,
    concentration_unit = concentration_unit,
    concentration_unit_source = concentration_unit_source,
    dn_dc = x$dn_dc,
    dn_dc_column = x$dn_dc_column,
    wavelength = x$wavelength,
    solvent_ri = x$solvent_ri,
    angles = x$angles,
    formalism = x$formalism,
    fit_order = x$fit_order %||% 1L,
    second_virial = x$second_virial %||% 0,
    calibration_constant = x$calibration_constant,
    normalization_factors = x$normalization_factors,
    output_mw = x$output_mw,
    output_rg = x$output_rg,
    output_summary = x$output_summary,
    reject_outliers = x$reject_outliers %||% FALSE,
    dn_dc_rel_error = x$dn_dc_rel_error %||% 0,
    calibration_constant_rel_error = x$calibration_constant_rel_error %||% 0,
    injection_mass_rel_error = x$injection_mass_rel_error %||% 0,
    dn_dc_in_concentration = x$dn_dc_in_concentration %||% FALSE,
    min_signal = x$min_signal,
    tails = x$tails,
    role = x$role,
    trained = TRUE,
    skip = x$skip,
    id = x$id
  )
}

#' @export
bake.step_sec_mals <- function(object, new_data, ...) {
  mals_col <- object$mals_col
  concentration_col <- object$concentration_col
  concentration_unit <- object$concentration_unit
  concentration_unit_source <- object$concentration_unit_source
  .sec_resolve_concentration_unit(
    concentration_unit,
    new_data[[concentration_col]],
    require_recorded = identical(concentration_unit_source, "inferred")
  )
  dn_dc <- object$dn_dc
  dn_dc_column <- object$dn_dc_column
  wavelength <- object$wavelength
  solvent_ri <- object$solvent_ri
  angles <- object$angles
  calibration_constant <- object$calibration_constant
  output_mw <- object$output_mw
  min_signal <- object$min_signal

  # Get dn/dc values
  if (!is.null(dn_dc_column)) {
    dn_dc_values <- new_data[[dn_dc_column]]
  } else {
    dn_dc_values <- rep(dn_dc, nrow(new_data))
  }
  if (
    !is.numeric(dn_dc_values) ||
      length(dn_dc_values) != nrow(new_data) ||
      !all(is.finite(dn_dc_values)) ||
      any(dn_dc_values == 0)
  ) {
    cli::cli_abort("Each dn/dc value must be nonzero and finite.")
  }

  # Default calibration constant if not provided
  cal_constants <- if (is.null(calibration_constant)) {
    rep(1.0, length(angles))
  } else if (length(calibration_constant) == 1L) {
    rep(calibration_constant, length(angles))
  } else {
    calibration_constant
  }
  norm_factors <- object$normalization_factors %||% rep(1.0, length(angles))
  if (!is.null(names(norm_factors)) && all(mals_col %in% names(norm_factors))) {
    norm_factors <- unname(norm_factors[mals_col])
  }
  if (
    !is.null(names(cal_constants)) && all(mals_col %in% names(cal_constants))
  ) {
    cal_constants <- unname(cal_constants[mals_col])
  }

  optical_constants <- vapply(
    dn_dc_values,
    .optical_constant,
    0,
    solvent_ri = solvent_ri,
    wavelength_nm = wavelength
  )

  if (length(angles) == 1L) {
    output <- .sec_single_angle_curves(
      new_data,
      scattering_col = mals_col,
      concentration_col = concentration_col,
      concentration_unit = concentration_unit,
      optical_constants = optical_constants,
      calibration_constant = cal_constants[1L] * norm_factors[1L],
      angle = angles,
      min_signal = min_signal,
      tails = object$tails %||% "fit",
      detector = "Scattering",
      second_virial = object$second_virial %||% 0
    )
    attr(output, "sec_scattering_basis") <- if (
      is.null(object$calibration_constant)
    ) {
      "relative_uncalibrated"
    } else {
      "calibrated_single_angle"
    }
    attr(output, "sec_scattering_source") <- concentration_col
    if (!is.null(object$calibration_constant)) {
      abs_meta <- .sec_absolute_uncertainty_meta(
        dn_dc_rel_error = object$dn_dc_rel_error %||% 0,
        calibration_constant_rel_error = object$calibration_constant_rel_error %||%
          0,
        injection_mass_rel_error = object$injection_mass_rel_error %||% 0,
        dn_dc_in_concentration = object$dn_dc_in_concentration %||% FALSE,
        slice_rel_se = attr(output, "sec_slice_rel_se", exact = TRUE),
        virial_gamma = attr(output, "sec_virial_gamma", exact = TRUE),
        tail_info = attr(output, "sec_tail_info", exact = TRUE)
      )
      output <- .sec_tag_mw_curve(
        output,
        source = concentration_col,
        scale = "absolute",
        calibration = list(absolute_uncertainty = abs_meta)
      )
    }
    new_data[[output_mw]] <- output
  } else {
    results <- lapply(seq_len(nrow(new_data)), function(i) {
      conc_curve <- new_data[[concentration_col]][[i]]
      rayleigh_list <- lapply(seq_along(mals_col), function(j) {
        sc <- new_data[[mals_col[j]]][[i]]
        .sec_assert_aligned_curves(sc, conc_curve, mals_col[j])
        sc$value * norm_factors[j] * cal_constants[j]
      })
      metadata <- .sec_row_integration_metadata(new_data, i)
      .sec_multi_angle_slices(
        location = conc_curve$location,
        concentration = .sec_concentration_g_per_ml(
          conc_curve$value,
          concentration_unit
        ),
        rayleigh_list = rayleigh_list,
        angles = angles,
        optical_constant = optical_constants[[i]],
        wavelength_nm = wavelength,
        solvent_ri = solvent_ri,
        formalism = object$formalism,
        fit_order = object$fit_order %||% 1L,
        second_virial = object$second_virial %||% 0,
        window = metadata$integration_range,
        excluded = metadata$excluded_regions,
        min_signal = min_signal,
        tails = object$tails %||% "fit",
        reject_outliers = isTRUE(object$reject_outliers)
      )
    })

    summaries <- lapply(results, `[[`, "summary")
    .sec_warn_tails(summaries)

    output <- new_measure_list(lapply(seq_along(results), function(i) {
      new_measure_tbl(
        location = new_data[[concentration_col]][[i]]$location,
        value = results[[i]]$mw
      )
    }))
    attr(output, "sec_scattering_basis") <- if (
      is.null(object$calibration_constant)
    ) {
      "relative_uncalibrated"
    } else {
      paste0("calibrated_multi_angle_", object$formalism)
    }
    attr(output, "sec_scattering_source") <- concentration_col
    if (!is.null(object$calibration_constant)) {
      slice_rel_se <- lapply(results, function(res) {
        se_avg <- res$mw_se_avg %||% res$mw_se
        ifelse(
          is.finite(se_avg) & is.finite(res$mw) & res$mw > 0,
          se_avg / res$mw,
          0
        )
      })
      abs_meta <- .sec_absolute_uncertainty_meta(
        dn_dc_rel_error = object$dn_dc_rel_error %||% 0,
        calibration_constant_rel_error = object$calibration_constant_rel_error %||%
          0,
        injection_mass_rel_error = object$injection_mass_rel_error %||% 0,
        dn_dc_in_concentration = object$dn_dc_in_concentration %||% FALSE,
        slice_rel_se = slice_rel_se,
        virial_gamma = lapply(results, `[[`, "virial_gamma"),
        tail_info = lapply(results, `[[`, "tail_info")
      )
      output <- .sec_tag_mw_curve(
        output,
        source = concentration_col,
        scale = "absolute",
        calibration = list(absolute_uncertainty = abs_meta)
      )
    }
    new_data[[output_mw]] <- output

    if (!is.null(object$output_rg)) {
      new_data[[object$output_rg]] <- new_measure_list(lapply(
        seq_along(results),
        function(i) {
          new_measure_tbl(
            location = new_data[[concentration_col]][[i]]$location,
            value = results[[i]]$rg
          )
        }
      ))
    }
    if (!is.null(object$output_summary)) {
      new_data[[object$output_summary]] <- summaries
    }
  }

  tibble::as_tibble(new_data)
}

#' @export
print.step_sec_mals <- function(
  x,
  width = max(20, options()$width - 30),
  ...
) {
  title <- paste0(
    "SEC MALS processing (",
    length(x$angles),
    " angle",
    if (length(x$angles) > 1) "s" else "",
    ")"
  )
  if (x$trained) {
    cat(
      title,
      " on ",
      paste(x$mals_col, collapse = ", "),
      " -> ",
      x$output_mw,
      sep = ""
    )
  } else {
    cat(title)
  }
  cat("\n")
  invisible(x)
}

#' @rdname tidy.step_sec
#' @export
#' @keywords internal
tidy.step_sec_mals <- function(x, ...) {
  tibble::tibble(
    mals_col = if (is.null(x$mals_col)) {
      NA_character_
    } else {
      paste(x$mals_col, collapse = ",")
    },
    concentration_col = x$concentration_col %||% NA_character_,
    concentration_unit = x$concentration_unit %||% NA_character_,
    concentration_unit_source = x$concentration_unit_source %||% NA_character_,
    dn_dc = x$dn_dc %||% NA_real_,
    wavelength = x$wavelength,
    angles = list(x$angles),
    formalism = x$formalism,
    fit_order = x$fit_order %||% 1L,
    output_mw = x$output_mw,
    output_rg = x$output_rg %||% NA_character_,
    id = x$id
  )
}

#' @rdname required_pkgs.step_sec
#' @export
#' @keywords internal
required_pkgs.step_sec_mals <- function(x, ...) {
  c("measure.sec", "measure")
}
