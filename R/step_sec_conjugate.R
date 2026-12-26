# ==============================================================================
# step_sec_conjugate
#
# Multi-Detector Protein Conjugate & Copolymer SEC-MALS-UV-RI Analysis
# (Wyatt ASTRA Conjugate / Block Copolymer Formalism)
# ==============================================================================

#' Multi-Detector Conjugate and Copolymer Absolute Molar Mass for SEC
#'
#' `step_sec_conjugate()` creates a *specification* of a recipe step that
#' combines calibrated UV, differential RI, and single- or multi-angle light
#' scattering (MALS) signals to determine slice-by-slice composition and
#' absolute molar masses for two-component macromolecular conjugates or
#' copolymers whose `dn/dc` and extinction coefficient vary across elution
#' (for example PEGylated proteins, glycoproteins, antibody-drug conjugates,
#' membrane protein-detergent complexes, and styrene-acrylate copolymers).
#'
#' @param recipe A recipe object.
#' @param uv_col Name of the baseline-corrected UV absorbance measure column.
#' @param ri_col Name of the baseline-corrected differential RI measure column.
#' @param mals_col Character vector of baseline-corrected light-scattering
#'   measure column names (one column for single-angle, or two or more aligned
#'   columns for multi-angle Zimm/Debye/Berry angular extrapolation).
#' @param dn_dc_a,dn_dc_b Specific refractive index increments (mL/g) of
#'   components A and B.
#' @param ext_a,ext_b UV extinction coefficients of components A and B in
#'   \eqn{\mathrm{mL/(g\cdot cm)}} (note: \eqn{1\text{ mL/(mg}\cdot\text{cm}) =
#'   1000\text{ mL/(g}\cdot\text{cm})}). Either may be zero (e.g. `ext_b = 0`
#'   for UV-transparent PEG or glycan) as long as the 2x2 response matrix is
#'   non-singular.
#' @param ri_constant Factor converting `ri_col` values to refractive index
#'   difference \eqn{\Delta n} (default `1`, assuming `ri_col` is already in
#'   \eqn{\Delta n} units).
#' @param path_length UV flow-cell path length in cm (default `1.0`).
#' @param angles Numeric vector of scattering detection angles in degrees
#'   matching `mals_col` (default `90`).
#' @param formalism Multi-angle extrapolation formalism (`"zimm"`, `"debye"`,
#'   `"berry"`). Used when `length(angles) >= 2L`.
#' @param fit_order Angular polynomial order (`1L` or `2L`) for multi-angle
#'   fits. Default is `1L`.
#' @param wavelength Laser wavelength in nm (default `658`).
#' @param solvent_ri Solvent refractive index (default `1.333`).
#' @param calibration_constant Positive calibration factor(s) converting
#'   `mals_col` to excess Rayleigh ratio (\eqn{\mathrm{cm}^{-1}}).
#' @param normalization_factors Optional per-angle normalization factors from
#'   [measure_sec_mals_normalize()] or a numeric vector matching `mals_col`.
#' @param min_signal Minimum fraction of maximum total concentration below
#'   which slice values are set to `NA` (default `0.02`).
#' @param clip_fraction Logical. Clip component weight fractions to `[0, 1]`?
#'   Default is `TRUE`.
#' @param output_mw,output_mw_a,output_mw_b,output_fraction_a,output_conc
#'   Output measure column names for total MW (g/mol), component A MW,
#'   component B MW, component A weight fraction, and total mass concentration
#'   (g/mL).
#' @param output_rg Optional output column name for radius of gyration (nm)
#'   when `length(angles) >= 2L`.
#' @param output_summary Name of list column storing per-injection summary
#'   tibbles (`mw_total`, `mn_total`, `mw_a`, `mw_b`, `weight_fraction_a`,
#'   `total_mass_mg`). Default is `".conjugate_summary"`.
#' @param elution_units Units of the chromatogram elution axis used to convert
#'   slice widths into mL for `total_mass_mg`: `"mL"` (default), `"uL"`,
#'   `"min"`, or `"s"`.
#' @param flow_rate Volumetric flow rate in mL/min. Required when
#'   `elution_units` is `"min"` or `"s"`.
#' @param role Role for generated columns.
#' @param trained Logical indicating if the step has been trained.
#' @param skip Logical. Should the step be skipped when baking?
#' @param id Unique step identifier.
#'
#' @return An updated recipe adding absolute conjugate/copolymer molar mass,
#'   composition, concentration, and summary columns.
#'
#' @details
#' At each elution slice, component concentrations \eqn{c_A} and \eqn{c_B}
#' (g/mL) solve the exact 2x2 Beer-Lambert / differential-refractometry system:
#' \deqn{\Delta n = (dn/dc)_A c_A + (dn/dc)_B c_B, \qquad
#'   A_{\mathrm{UV}} / l = \varepsilon_A c_A + \varepsilon_B c_B}
#' yielding total concentration \eqn{c = c_A + c_B}, weight fraction
#' \eqn{w_A = c_A / c}, and slice-dependent optical refractive increment
#' \eqn{(dn/dc)_{\mathrm{eff}} = w_A (dn/dc)_A + (1 - w_A)(dn/dc)_B}.
#'
#' Using \eqn{K_{\mathrm{eff}}(V) \propto (dn/dc)_{\mathrm{eff}}^2}, light
#' scattering yields total absolute molar mass \eqn{M_{\mathrm{total}}(V)},
#' component A molar mass \eqn{M_A(V) = w_A(V) M_{\mathrm{total}}(V)}, and
#' component B molar mass \eqn{M_B(V) = (1 - w_A(V)) M_{\mathrm{total}}(V)}.
#'
#' @references
#' Wen, J., Arakawa, T., & Philo, J. S. (1996). Size-exclusion chromatography
#' with on-line light-scattering, absorbance, and refractive index detectors
#' for studying proteins and their interactions. *Analytical Biochemistry*,
#' 240(2), 155-166.
#'
#' Slotboom, D. J., Duurkens, R. H., Olieman, K., & Erkens, G. B. (2008).
#' Static light scattering to characterize membrane proteins in detergent
#' solution. *Methods*, 46(2), 73-82.
#'
#' @family sec-composition
#' @seealso [step_sec_mals()], [step_sec_composition()]
#' @export
step_sec_conjugate <- function(
  recipe,
  uv_col = "uv",
  ri_col = "ri",
  mals_col = "mals",
  dn_dc_a,
  dn_dc_b,
  ext_a,
  ext_b,
  ri_constant = 1.0,
  path_length = 1.0,
  angles = 90,
  formalism = c("zimm", "debye", "berry"),
  fit_order = 1L,
  wavelength = 658,
  solvent_ri = 1.333,
  calibration_constant = 1.0,
  normalization_factors = NULL,
  min_signal = 0.02,
  clip_fraction = TRUE,
  output_mw = "mw_total",
  output_mw_a = "mw_a",
  output_mw_b = "mw_b",
  output_fraction_a = "fraction_a",
  output_conc = "conc_total",
  output_rg = NULL,
  output_summary = ".conjugate_summary",
  elution_units = "mL",
  flow_rate = NULL,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_conjugate")
) {
  formalism <- match.arg(formalism)
  elution_units <- .sec_elution_units(elution_units)
  .sec_elution_volume_factor(elution_units, flow_rate)

  for (nm in c("dn_dc_a", "dn_dc_b", "ext_a", "ext_b")) {
    val <- get(nm)
    if (!is.numeric(val) || length(val) != 1L || !is.finite(val)) {
      cli::cli_abort("{.arg {nm}} must be a single finite numeric value.")
    }
  }
  det_val <- dn_dc_a * ext_b - dn_dc_b * ext_a
  det_scale <- max(abs(dn_dc_a * ext_b), abs(dn_dc_b * ext_a))
  if (
    !is.finite(det_val) ||
      det_scale == 0 ||
      abs(det_val) <= sqrt(.Machine$double.eps) * det_scale
  ) {
    cli::cli_abort(c(
      "The UV/RI response matrix for components A and B is singular.",
      "i" = "Components A and B must have non-proportional (dn/dc, extinction) ratios."
    ))
  }

  .sec_validate_positive_scalar(ri_constant, "ri_constant")
  .sec_validate_positive_scalar(path_length, "path_length")
  .sec_validate_positive_scalar(wavelength, "wavelength")
  .sec_validate_positive_scalar(solvent_ri, "solvent_ri")

  if (
    !is.numeric(angles) ||
      length(angles) < 1L ||
      length(angles) != length(mals_col) ||
      !all(is.finite(angles)) ||
      any(angles <= 0 | angles >= 180) ||
      anyDuplicated(angles)
  ) {
    cli::cli_abort(
      "{.arg angles} must contain distinct finite angles in (0, 180) matching {.arg mals_col}."
    )
  }
  if (!is.null(output_rg) && length(angles) < 2L) {
    cli::cli_abort("Radius of gyration (Rg) requires at least 2 angles.")
  }
  if (
    !is.numeric(fit_order) ||
      length(fit_order) != 1L ||
      !is.finite(fit_order) ||
      fit_order != floor(fit_order) ||
      !(as.integer(fit_order) %in% c(1L, 2L))
  ) {
    cli::cli_abort("{.arg fit_order} must be 1 or 2.")
  }
  fit_order <- as.integer(fit_order)
  if (length(angles) >= 2L && length(angles) < fit_order + 1L) {
    cli::cli_abort(
      "{.arg fit_order} = {fit_order} requires at least {fit_order + 1L} detection angles."
    )
  }
  if (
    !is.numeric(calibration_constant) ||
      !(length(calibration_constant) %in% c(1L, length(angles))) ||
      !all(is.finite(calibration_constant)) ||
      any(calibration_constant <= 0)
  ) {
    cli::cli_abort(
      "{.arg calibration_constant} must be a positive finite scalar or vector matching {.arg angles}."
    )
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
        "{.arg normalization_factors} must provide one positive finite factor per angle matching {.arg mals_col}."
      )
    }
  }
  if (
    !is.numeric(min_signal) ||
      length(min_signal) != 1L ||
      !is.finite(min_signal) ||
      min_signal < 0 ||
      min_signal >= 1
  ) {
    cli::cli_abort("{.arg min_signal} must be a finite fraction in [0, 1).")
  }

  recipes::add_step(
    recipe,
    step_sec_conjugate_new(
      uv_col = uv_col,
      ri_col = ri_col,
      mals_col = mals_col,
      dn_dc_a = dn_dc_a,
      dn_dc_b = dn_dc_b,
      ext_a = ext_a,
      ext_b = ext_b,
      ri_constant = ri_constant,
      path_length = path_length,
      angles = angles,
      formalism = formalism,
      fit_order = as.integer(fit_order),
      wavelength = wavelength,
      solvent_ri = solvent_ri,
      calibration_constant = calibration_constant,
      normalization_factors = normalization_factors,
      min_signal = min_signal,
      clip_fraction = isTRUE(clip_fraction),
      output_mw = output_mw,
      output_mw_a = output_mw_a,
      output_mw_b = output_mw_b,
      output_fraction_a = output_fraction_a,
      output_conc = output_conc,
      output_rg = output_rg,
      output_summary = output_summary,
      elution_units = elution_units,
      flow_rate = flow_rate,
      role = role,
      trained = trained,
      skip = skip,
      id = id
    )
  )
}

step_sec_conjugate_new <- function(..., role, trained, skip, id) {
  recipes::step(
    subclass = "sec_conjugate",
    ...,
    role = role,
    trained = trained,
    skip = skip,
    id = id
  )
}

#' @export
prep.step_sec_conjugate <- function(x, training, info = NULL, ...) {
  check_for_measure(training)
  needed <- c(x$uv_col, x$ri_col, x$mals_col)
  absent <- setdiff(needed, find_measure_cols(training))
  if (length(absent) > 0L) {
    cli::cli_abort(
      "Measure column{?s} {.val {absent}} not found in training data."
    )
  }
  x$trained <- TRUE
  x
}

#' @export
bake.step_sec_conjugate <- function(object, new_data, ...) {
  n_rows <- nrow(new_data)
  angles <- object$angles
  n_ang <- length(angles)

  cal_const <- if (length(object$calibration_constant) == 1L) {
    rep(object$calibration_constant, n_ang)
  } else {
    object$calibration_constant
  }
  if (
    !is.null(names(cal_const)) && all(object$mals_col %in% names(cal_const))
  ) {
    cal_const <- unname(cal_const[object$mals_col])
  }
  norm_fac <- object$normalization_factors %||% rep(1.0, n_ang)
  if (!is.null(names(norm_fac)) && all(object$mals_col %in% names(norm_fac))) {
    norm_fac <- unname(norm_fac[object$mals_col])
  }

  det_mat <- object$dn_dc_a * object$ext_b - object$dn_dc_b * object$ext_a
  lambda_cm <- object$wavelength * 1e-7
  u <- sin(angles * pi / 360)^2
  q0 <- 16 * pi^2 * object$solvent_ri^2 / (3 * lambda_cm^2)

  mw_tot_list <- vector("list", n_rows)
  mw_a_list <- vector("list", n_rows)
  mw_b_list <- vector("list", n_rows)
  frac_a_list <- vector("list", n_rows)
  conc_list <- vector("list", n_rows)
  rg_list <- vector("list", n_rows)
  summary_list <- vector("list", n_rows)

  for (i in seq_len(n_rows)) {
    ri_tbl <- new_data[[object$ri_col]][[i]]
    uv_tbl <- new_data[[object$uv_col]][[i]]
    .sec_assert_aligned_curves(uv_tbl, ri_tbl, object$uv_col)

    loc <- ri_tbl$location
    n_pts <- length(loc)
    dn <- ri_tbl$value * object$ri_constant
    uv_norm <- uv_tbl$value / object$path_length

    # Exact 2x2 solve for c_a and c_b (in g/mL)
    c_a <- (dn * object$ext_b - object$dn_dc_b * uv_norm) / det_mat
    c_b <- (object$dn_dc_a * uv_norm - dn * object$ext_a) / det_mat
    c_tot <- c_a + c_b

    metadata <- .sec_row_integration_metadata(new_data, i)
    kept <- .sec_outside_regions(loc, metadata$excluded_regions)
    in_window <- if (is.null(metadata$integration_range)) {
      rep(TRUE, n_pts)
    } else {
      loc >= metadata$integration_range[1] &
        loc <= metadata$integration_range[2]
    }
    max_c <- max(c_tot[is.finite(c_tot) & kept & in_window], 0, na.rm = TRUE)
    valid_c <- is.finite(c_tot) & c_tot > object$min_signal * max_c & c_tot > 0

    w_a <- rep(NA_real_, n_pts)
    w_a[valid_c] <- c_a[valid_c] / c_tot[valid_c]
    if (isTRUE(object$clip_fraction)) {
      w_a[valid_c] <- pmin(pmax(w_a[valid_c], 0), 1)
    }
    w_b <- 1 - w_a

    # Slice-specific effective dn/dc and optical constant K_eff(V)
    dn_dc_eff <- rep(NA_real_, n_pts)
    dn_dc_eff[valid_c] <- w_a[valid_c] *
      object$dn_dc_a +
      w_b[valid_c] * object$dn_dc_b
    K_eff <- rep(NA_real_, n_pts)
    nonzero_k <- valid_c & is.finite(dn_dc_eff) & abs(dn_dc_eff) > 1e-12
    K_eff[nonzero_k] <- 4 *
      pi^2 *
      object$solvent_ri^2 *
      dn_dc_eff[nonzero_k]^2 /
      (.sec_avogadro * lambda_cm^4)

    rayleigh_list <- lapply(seq_len(n_ang), function(j) {
      sc <- new_data[[object$mals_col[j]]][[i]]
      .sec_assert_aligned_curves(sc, ri_tbl, object$mals_col[j])
      sc$value * norm_fac[j] * cal_const[j]
    })
    R_mat <- do.call(cbind, rayleigh_list)
    noise_r <- vapply(
      rayleigh_list,
      function(r) .sec_reading_sd(r[kept]),
      numeric(1)
    )

    mw_tot <- rep(NA_real_, n_pts)
    rg_nm <- rep(NA_real_, n_pts)

    if (n_ang == 1L) {
      ok_s <- nonzero_k & is.finite(R_mat[, 1L]) & R_mat[, 1L] > 0
      mw_tot[ok_s] <- R_mat[ok_s, 1L] / (K_eff[ok_s] * c_tot[ok_s])
    } else {
      for (idx in which(nonzero_k)) {
        fit <- .sec_mals_fit_slice(
          r_eff = R_mat[idx, ],
          noise = noise_r,
          kc = K_eff[idx] * c_tot[idx],
          u = u,
          q0 = q0,
          formalism = object$formalism,
          fit_order = object$fit_order,
          reject_outliers = FALSE
        )
        mw_tot[idx] <- fit$mw
        rg_nm[idx] <- fit$rg_nm
      }
    }

    mw_a <- ifelse(is.finite(mw_tot) & is.finite(w_a), mw_tot * w_a, NA_real_)
    mw_b <- ifelse(is.finite(mw_tot) & is.finite(w_b), mw_tot * w_b, NA_real_)

    mw_tot_list[[i]] <- new_measure_tbl(location = loc, value = mw_tot)
    mw_a_list[[i]] <- new_measure_tbl(location = loc, value = mw_a)
    mw_b_list[[i]] <- new_measure_tbl(location = loc, value = mw_b)
    frac_a_list[[i]] <- new_measure_tbl(location = loc, value = w_a)
    conc_clean <- ifelse(is.finite(c_tot), ifelse(valid_c, c_tot, 0), NA_real_)
    conc_list[[i]] <- new_measure_tbl(
      location = loc,
      value = conc_clean
    )
    rg_list[[i]] <- new_measure_tbl(location = loc, value = rg_nm)

    vol_factor <- .sec_elution_volume_factor(
      object$elution_units %||% "mL",
      object$flow_rate
    )
    int_range <- .sec_validate_integration_range(metadata$integration_range)
    excl_reg <- .sec_validate_excluded_regions(metadata$excluded_regions)
    hull <- range(loc[is.finite(loc)])
    low <- max(hull[1], int_range[1] %||% hull[1])
    high <- min(hull[2], int_range[2] %||% hull[2])
    intervals <- if (low <= high) {
      .sec_support_intervals(low, high, excl_reg)
    } else {
      matrix(numeric(), ncol = 2)
    }

    sum_m <- 0
    sum_m_conc <- 0
    if (nrow(intervals) > 0L) {
      descending <- length(loc) > 1L && loc[1L] > loc[length(loc)]
      if (descending) {
        intervals <- intervals[rev(seq_len(nrow(intervals))), , drop = FALSE]
      }
      locations <- vector("list", nrow(intervals))
      for (j in seq_len(nrow(intervals))) {
        bounds <- intervals[j, ]
        if (!all(is.finite(c_tot[loc >= bounds[1L] & loc <= bounds[2L]]))) {
          cli::cli_abort(c(
            "Row {i} has missing or non-finite UV/RI concentration readings inside the integration support.",
            "i" = "Interpolate missing detector readings or exclude the affected region with {.fn step_sec_exclude_regions} before {.fn step_sec_conjugate}."
          ))
        }
        pts <- sort(unique(c(
          bounds[1L],
          loc[loc > bounds[1L] & loc < bounds[2L]],
          bounds[2L]
        )))
        if (descending) {
          pts <- rev(pts)
        }
        locations[[j]] <- pts
      }
      sel_loc <- unlist(locations, use.names = FALSE)
      sel_widths <- unlist(
        lapply(locations, .sec_segment_widths),
        use.names = FALSE
      ) *
        vol_factor
      sel_c <- .sec_interpolate_linear(loc, conc_clean, sel_loc)
      sel_mw <- .sec_interpolate_linear(loc, mw_tot, sel_loc)
      sel_wa <- .sec_interpolate_linear(loc, w_a, sel_loc)
      sel_mwa <- .sec_interpolate_linear(loc, mw_a, sel_loc)
      sel_mwb <- .sec_interpolate_linear(loc, mw_b, sel_loc)

      conc_pos <- is.finite(sel_c) & sel_c > 0
      sum_m_conc <- sum(sel_c[conc_pos] * sel_widths[conc_pos])
      used <- conc_pos &
        is.finite(sel_mw) &
        sel_mw > 0 &
        is.finite(sel_wa)
      mass_w <- sel_c[used] * sel_widths[used]
      sum_m <- sum(mass_w)
      if (sum_m_conc > 0 && sum_m < sum_m_conc * (1 - 1e-9)) {
        missing_pct <- round(100 * (1 - sum_m / sum_m_conc), 1)
        cli::cli_warn(
          "Row {i}: {missing_pct}% of integrated concentration mass lacks valid scattering MW; molecular-weight averages reflect only covered slices while total_mass_mg reflects full concentration mass."
        )
      }
    }
    summary_list[[i]] <- if (sum_m > 0) {
      wt_a <- sum(mass_w * sel_wa[used]) / sum_m
      mw_t_avg <- sum(mass_w * sel_mw[used]) / sum_m
      mn_t_avg <- sum_m / sum(mass_w / sel_mw[used])
      mass_a <- mass_w * sel_wa[used]
      mass_b <- mass_w * (1 - sel_wa[used])
      tibble::tibble(
        mw_total = mw_t_avg,
        mn_total = mn_t_avg,
        dispersity = mw_t_avg / mn_t_avg,
        mw_a = if (sum(mass_a) > 0) {
          sum(mass_a * sel_mwa[used]) / sum(mass_a)
        } else {
          NA_real_
        },
        mw_b = if (sum(mass_b) > 0) {
          sum(mass_b * sel_mwb[used]) / sum(mass_b)
        } else {
          NA_real_
        },
        weight_fraction_a = wt_a,
        weight_fraction_b = 1 - wt_a,
        total_mass_mg = sum_m_conc * 1000
      )
    } else {
      tibble::tibble(
        mw_total = NA_real_,
        mn_total = NA_real_,
        dispersity = NA_real_,
        mw_a = NA_real_,
        mw_b = NA_real_,
        weight_fraction_a = NA_real_,
        weight_fraction_b = NA_real_,
        total_mass_mg = if (sum_m_conc > 0) sum_m_conc * 1000 else NA_real_
      )
    }
  }

  conc_col_out <- new_measure_list(conc_list)
  conc_col_out <- .sec_tag_concentration(conc_col_out, "g/mL")
  mw_col_out <- .sec_tag_mw_curve(
    new_measure_list(mw_tot_list),
    source = object$output_conc,
    scale = "absolute"
  )

  new_data[[object$output_conc]] <- conc_col_out
  new_data[[object$output_mw]] <- mw_col_out
  new_data[[object$output_mw_a]] <- new_measure_list(mw_a_list)
  new_data[[object$output_mw_b]] <- new_measure_list(mw_b_list)
  new_data[[object$output_fraction_a]] <- new_measure_list(frac_a_list)
  if (!is.null(object$output_rg)) {
    new_data[[object$output_rg]] <- new_measure_list(rg_list)
  }
  if (!is.null(object$output_summary)) {
    new_data[[object$output_summary]] <- summary_list
  }

  tibble::as_tibble(new_data)
}

#' @export
print.step_sec_conjugate <- function(
  x,
  width = max(20, options()$width - 30),
  ...
) {
  title <- paste0(
    "SEC conjugate/copolymer analysis (",
    length(x$angles),
    " angle",
    if (length(x$angles) > 1L) "s" else "",
    ")"
  )
  cat(title, "\n")
  invisible(x)
}

#' @rdname tidy.step_sec
#' @export
#' @keywords internal
tidy.step_sec_conjugate <- function(x, ...) {
  tibble::tibble(
    uv_col = x$uv_col,
    ri_col = x$ri_col,
    mals_col = paste(x$mals_col, collapse = ","),
    dn_dc_a = x$dn_dc_a,
    dn_dc_b = x$dn_dc_b,
    ext_a = x$ext_a,
    ext_b = x$ext_b,
    formalism = x$formalism,
    id = x$id
  )
}

#' @rdname required_pkgs.step_sec
#' @export
#' @keywords internal
required_pkgs.step_sec_conjugate <- function(x, ...) {
  c("measure.sec", "measure")
}
