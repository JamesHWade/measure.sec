# ==============================================================================
# Multi-Angle Light Scattering (MALS) Angular Extrapolation, Photodiode
# Normalization, and Conformation Scaling (Zimm, Debye, Berry Formalisms)
# ==============================================================================

#' Fit one elution slice across multiple scattering angles
#'
#' Fits Zimm (K*c/R vs sin^2(theta/2)), Debye (R/(K*c) vs sin^2(theta/2)),
#' or Berry (sqrt(K*c/R) vs sin^2(theta/2)) of polynomial order 1 or 2 using
#' inverse-variance weights derived from per-angle detector noise.
#'
#' @param r_eff Numeric vector of virial-corrected excess Rayleigh ratios (1/cm)
#'   at each angle for one slice.
#' @param noise Numeric vector of baseline Rayleigh-ratio noise SDs per angle.
#' @param kc Scalar K * c (mol * cm^2 / g^2 * g/mL = mol / (g * cm)).
#' @param u Numeric vector of sin^2(theta / 2) for each angle.
#' @param q0 Scalar 16 * pi^2 * n0^2 / (3 * lambda_cm^2) in cm^-2.
#' @param formalism One of `"zimm"`, `"debye"`, `"berry"`.
#' @param fit_order Integer `1L` or `2L`.
#' @param reject_outliers Logical; drop single-angle dust spikes whose
#'   leave-one-out residual exceeds 3.5 * MAD?
#' @noRd
.sec_mals_fit_slice <- function(
  r_eff,
  noise,
  kc,
  u,
  q0,
  formalism = "zimm",
  fit_order = 1L,
  reject_outliers = FALSE
) {
  empty <- list(
    mw = NA_real_,
    rg_nm = NA_real_,
    mw_se = NA_real_,
    rg_se_nm = NA_real_,
    r_squared = NA_real_,
    n_angles_used = 0L,
    n_outliers = 0L,
    isotropic = FALSE
  )

  if (!is.finite(kc) || kc <= 0) {
    return(empty)
  }

  ok <- is.finite(r_eff) & r_eff > 0 & is.finite(u) & is.finite(noise)
  min_needed <- fit_order + 1L
  if (sum(ok) < min_needed) {
    return(empty)
  }

  r_ok <- r_eff[ok]
  u_ok <- u[ok]
  n_ok <- pmax(noise[ok], 1e-9 * max(r_ok))

  # Transform response and propagate measurement variance to weights w = 1/var(y)
  if (identical(formalism, "zimm")) {
    y <- kc / r_ok
    var_y <- (kc / r_ok^2)^2 * n_ok^2
  } else if (identical(formalism, "debye")) {
    y <- r_ok / kc
    var_y <- (n_ok / kc)^2
  } else {
    # Berry: sqrt(K*c / R)
    y <- sqrt(kc / r_ok)
    var_y <- (0.25 * kc / r_ok^3) * n_ok^2
  }
  w <- 1 / pmax(var_y, 1e-300)

  fit_poly <- function(u_v, y_v, w_v, order_v) {
    X <- if (order_v == 1L) {
      cbind(1, u_v)
    } else {
      cbind(1, u_v, u_v^2)
    }
    sw <- sqrt(w_v)
    Xw <- X * sw
    yw <- y_v * sw
    fit <- tryCatch(stats::lm.fit(Xw, yw), error = function(e) NULL)
    if (is.null(fit) || !all(is.finite(fit$coefficients))) {
      return(NULL)
    }
    yhat <- as.numeric(X %*% fit$coefficients)
    res <- y_v - yhat
    rss <- sum(w_v * res^2)
    y_bar <- stats::weighted.mean(y_v, w_v)
    tss <- sum(w_v * (y_v - y_bar)^2)
    r2 <- if (tss > 0) 1 - rss / tss else NA_real_
    df <- max(length(y_v) - ncol(X), 0L)
    sigma2 <- if (df > 0L) rss / df else 1
    XtX_inv <- tryCatch(
      solve(crossprod(Xw)),
      error = function(e) matrix(NA_real_, ncol(X), ncol(X))
    )
    list(
      coef = unname(fit$coefficients),
      cov = XtX_inv * max(sigma2, 1),
      res = res,
      r2 = r2,
      n = length(y_v)
    )
  }

  # Optional robust outlier angle rejection (dust spike protection) using
  # externally studentized leave-one-out residuals so high-leverage dust spikes
  # cannot inflate the residual scale or mask themselves.
  n_outliers <- 0L
  if (isTRUE(reject_outliers) && length(y) >= min_needed + 2L) {
    max_drop <- min(2L, length(y) - min_needed)
    for (step_drop in seq_len(max_drop)) {
      n_pts <- length(y)
      if (n_pts < min_needed + 2L) {
        break
      }
      unit_w <- rep(1, n_pts - 1L)
      t_stats <- numeric(n_pts)
      for (j in seq_len(n_pts)) {
        loo_fit <- fit_poly(u_ok[-j], y[-j], unit_w, fit_order)
        if (is.null(loo_fit)) {
          t_stats[j] <- 0
          next
        }
        pred_j <- if (fit_order == 1L) {
          loo_fit$coef[1L] + loo_fit$coef[2L] * u_ok[j]
        } else {
          loo_fit$coef[1L] +
            loo_fit$coef[2L] * u_ok[j] +
            loo_fit$coef[3L] * u_ok[j]^2
        }
        rss_loo <- sum(loo_fit$res^2)
        df_loo <- max(n_pts - 1L - (fit_order + 1L), 1L)
        sigma_loo <- max(sqrt(rss_loo / df_loo), 1e-6 * stats::median(abs(y)))
        t_stats[j] <- abs(y[j] - pred_j) / sigma_loo
      }
      worst <- which.max(t_stats)
      if (is.finite(t_stats[worst]) && t_stats[worst] > 6.0) {
        u_ok <- u_ok[-worst]
        y <- y[-worst]
        w <- w[-worst]
        n_outliers <- n_outliers + 1L
      } else {
        break
      }
    }
  }

  fit <- fit_poly(u_ok, y, w, fit_order)
  if (is.null(fit)) {
    return(empty)
  }

  c0 <- fit$coef[1L]
  c1 <- fit$coef[2L]
  if (!is.finite(c0) || c0 <= 0) {
    return(empty)
  }

  v00 <- fit$cov[1L, 1L]
  v11 <- fit$cov[2L, 2L]
  v01 <- fit$cov[1L, 2L]

  if (identical(formalism, "zimm")) {
    mw <- 1 / c0
    rg2_cm2 <- c1 / (c0 * q0)
    mw_se <- if (is.finite(v00) && v00 >= 0) sqrt(v00) / c0^2 else NA_real_
    # Delta method for rg2 = c1 / (c0 * q0)
    var_rg2 <- if (all(is.finite(c(v00, v11, v01)))) {
      (v11 / c0^2 + (c1^2 * v00) / c0^4 - 2 * c1 * v01 / c0^3) / q0^2
    } else {
      NA_real_
    }
  } else if (identical(formalism, "debye")) {
    mw <- c0
    rg2_cm2 <- -c1 / (c0 * q0)
    mw_se <- if (is.finite(v00) && v00 >= 0) sqrt(v00) else NA_real_
    var_rg2 <- if (all(is.finite(c(v00, v11, v01)))) {
      (v11 / c0^2 + (c1^2 * v00) / c0^4 - 2 * c1 * v01 / c0^3) / q0^2
    } else {
      NA_real_
    }
  } else {
    # Berry: c0 = 1 / sqrt(M), c1 / c0 = 0.5 * q0 * Rg^2
    mw <- 1 / c0^2
    rg2_cm2 <- 2 * c1 / (c0 * q0)
    mw_se <- if (is.finite(v00) && v00 >= 0) 2 * sqrt(v00) / c0^3 else NA_real_
    var_rg2 <- if (all(is.finite(c(v00, v11, v01)))) {
      4 * (v11 / c0^2 + (c1^2 * v00) / c0^4 - 2 * c1 * v01 / c0^3) / q0^2
    } else {
      NA_real_
    }
  }

  isotropic <- !is.finite(rg2_cm2) || rg2_cm2 <= 0
  rg_nm <- if (isotropic) NA_real_ else sqrt(rg2_cm2) * 1e7
  rg_se_nm <- if (
    !isotropic && is.finite(var_rg2) && var_rg2 >= 0 && rg_nm > 0
  ) {
    0.5 * sqrt(var_rg2) / sqrt(rg2_cm2) * 1e7
  } else {
    NA_real_
  }

  list(
    mw = mw,
    rg_nm = rg_nm,
    mw_se = mw_se,
    rg_se_nm = rg_se_nm,
    r_squared = fit$r2,
    n_angles_used = fit$n,
    n_outliers = n_outliers,
    isotropic = isotropic
  )
}

#' Multi-angle MALS slice processor across one injection
#' @noRd
.sec_multi_angle_slices <- function(
  location,
  concentration,
  rayleigh_list,
  angles,
  optical_constant,
  wavelength_nm,
  solvent_ri,
  formalism = "zimm",
  fit_order = 1L,
  second_virial = 0,
  window = NULL,
  excluded = NULL,
  min_signal = 0.01,
  max_error = 0.1,
  tails = "fit",
  reject_outliers = FALSE
) {
  n <- length(location)
  n_ang <- length(angles)
  empty <- rep(NA_real_, n)
  kept <- .sec_outside_regions(location, excluded)

  n_valid_ang <- Reduce(
    `+`,
    lapply(rayleigh_list, function(r) as.integer(is.finite(r)))
  )
  finite <- is.finite(concentration) & kept & n_valid_ang >= (fit_order + 1L)

  if (is.null(window)) {
    span <- .sec_signal_span(location, concentration, excluded = excluded)
    window <- if (is.null(span)) c(Inf, -Inf) else c(span$start, span$end)
  }

  within <- location >= window[1] & location <= window[2]
  ordered <- order(location)
  inside <- which(within[ordered])
  if (length(inside) > 0L) {
    reach <- seq(max(1L, min(inside) - 1L), min(n, max(inside) + 1L))
    within[ordered[reach]] <- TRUE
  }
  support <- within & kept & finite

  noise_r <- vapply(
    rayleigh_list,
    function(r) .sec_reading_sd(r[kept]),
    numeric(1)
  )
  noise_r_avg <- vapply(
    rayleigh_list,
    function(r) .sec_effective_noise(r[kept]),
    numeric(1)
  )
  corr_ratios <- ifelse(
    is.finite(noise_r) & noise_r > 0 & is.finite(noise_r_avg),
    pmax(1, noise_r_avg / noise_r),
    1
  )
  noise_corr_scale <- max(corr_ratios, 1, na.rm = TRUE)
  max_c <- max(concentration[support], 0, na.rm = TRUE)
  c_ok <- support & concentration > min_signal * max_c & concentration > 0

  lambda_cm <- wavelength_nm * 1e-7
  u <- sin(angles * pi / 360)^2
  q0 <- 16 * pi^2 * solvent_ri^2 / (3 * lambda_cm^2)

  # Build matrix (n x n_ang) of virial-corrected excess Rayleigh ratios and
  # propagate detector noise through dR_eff/dR = 1 / (1 - 2 * A2 * R / K)^2.
  R_mat <- do.call(cbind, rayleigh_list)
  noise_mat <- NULL
  if (second_virial != 0) {
    denom <- 1 - 2 * second_virial * R_mat / optical_constant
    R_mat <- ifelse(denom > 0, R_mat / denom, NA_real_)
    noise_mat <- sweep(
      ifelse(denom > 0, 1 / (denom^2), NA_real_),
      2L,
      noise_r,
      "*"
    )
  }

  mw_raw <- empty
  rg_raw <- empty
  mw_se <- empty
  rg_se <- empty
  r2_raw <- empty
  n_out_slice <- integer(n)
  iso_slice <- logical(n)

  for (i in which(c_ok)) {
    fit <- .sec_mals_fit_slice(
      r_eff = R_mat[i, ],
      noise = if (!is.null(noise_mat)) noise_mat[i, ] else noise_r,
      kc = optical_constant * concentration[i],
      u = u,
      q0 = q0,
      formalism = formalism,
      fit_order = fit_order,
      reject_outliers = reject_outliers
    )
    mw_raw[i] <- fit$mw
    rg_raw[i] <- fit$rg_nm
    mw_se[i] <- fit$mw_se
    rg_se[i] <- fit$rg_se_nm
    r2_raw[i] <- fit$r_squared
    n_out_slice[i] <- fit$n_outliers
    iso_slice[i] <- fit$isotropic
  }

  half <- max(1L, floor(n * 0.004))
  noise_c <- .sec_reading_sd(concentration[kept])
  smooth_c <- .sec_smooth_readings(ifelse(kept, concentration, NA), half)
  error_c <- ifelse(
    is.finite(smooth_c) & smooth_c > 0,
    noise_c / smooth_c,
    Inf
  )
  mw_rel_se <- ifelse(
    is.finite(mw_se) & is.finite(mw_raw) & mw_raw > 0,
    mw_se / mw_raw,
    0
  )
  error_mw <- sqrt(error_c^2 + mw_rel_se^2)
  mw_trusted <- c_ok &
    is.finite(mw_raw) &
    mw_raw > 0 &
    is.finite(error_mw) &
    error_mw < max_error
  mw_trusted <- .sec_main_runs(mw_trusted, concentration)
  rel_err <- ifelse(
    mw_trusted & is.finite(mw_se) & mw_raw > 0,
    pmax(mw_se / mw_raw, 0.01),
    0.05
  )

  mw_curve <- .sec_fill_curve(
    location = location,
    value = mw_raw,
    error = rel_err,
    trusted = mw_trusted,
    support = support
  )
  mw_final <- if (identical(tails, "fit")) {
    mw_curve$value
  } else {
    ifelse(mw_trusted, mw_raw, NA_real_)
  }

  # Rg stays NA where molecules are isotropic (< ~10 nm) or below threshold
  rg_final <- ifelse(
    mw_trusted & is.finite(rg_raw) & rg_raw > 0,
    rg_raw,
    NA_real_
  )

  # Summary statistics (z-average Rg, weight-average Rg, median angular R2)
  width <- rep(0, n)
  width[ordered] <- .sec_segment_widths(location[ordered])
  used <- kept & finite & location >= window[1] & location <= window[2]
  w_slice <- pmax(concentration, 0) * width
  total_mass <- sum(w_slice[used])

  rg_valid <- used &
    is.finite(rg_final) &
    is.finite(mw_final) &
    mw_final > 0 &
    w_slice > 0
  rg_z <- if (any(rg_valid)) {
    sqrt(
      sum(w_slice[rg_valid] * mw_final[rg_valid] * rg_final[rg_valid]^2) /
        sum(w_slice[rg_valid] * mw_final[rg_valid])
    )
  } else {
    NA_real_
  }
  rg_w <- if (any(rg_valid)) {
    sum(w_slice[rg_valid] * rg_final[rg_valid]) / sum(w_slice[rg_valid])
  } else {
    NA_real_
  }
  mw_area <- if (any(mw_trusted & used)) {
    sum(
      w_slice[used & is.finite(mw_final)] * mw_final[used & is.finite(mw_final)]
    ) /
      sum(w_slice[used & is.finite(mw_final)])
  } else {
    NA_real_
  }
  extrap_mass <- if (total_mass > 0) {
    sum(w_slice[used & mw_curve$filled]) / total_mass
  } else {
    NA_real_
  }
  iso_frac <- if (sum(mw_trusted) > 0L) {
    mean(iso_slice[mw_trusted])
  } else {
    NA_real_
  }

  trusted_at <- location[mw_trusted]

  virial_gamma <- if (second_virial != 0) {
    g <- 1 + 2 * second_virial * concentration * mw_raw
    ifelse(mw_trusted & is.finite(g) & g > 0, g, 1)
  } else {
    rep(1, n)
  }

  list(
    mw = mw_final,
    rg = rg_final,
    mw_se = ifelse(mw_trusted, mw_se, NA_real_),
    mw_se_avg = ifelse(mw_trusted, mw_se * noise_corr_scale, NA_real_),
    rg_se = ifelse(mw_trusted & !iso_slice, rg_se, NA_real_),
    virial_gamma = virial_gamma,
    tail_info = list(
      trusted = mw_trusted,
      filled = if (identical(tails, "fit")) {
        mw_curve$filled
      } else {
        rep(FALSE, n)
      },
      fill_weight = mw_curve$fill_weight,
      eff_location = mw_curve$eff_location
    ),
    summary = tibble::tibble(
      formalism = formalism,
      fit_order = as.integer(fit_order),
      n_angles = as.integer(n_ang),
      mw_area = mw_area,
      rg_z_nm = rg_z,
      rg_w_nm = rg_w,
      angular_r2_median = stats::median(r2_raw[mw_trusted], na.rm = TRUE),
      n_outlier_angles = sum(n_out_slice[mw_trusted]),
      isotropic_fraction = iso_frac,
      measured_start = if (any(mw_trusted)) min(trusted_at) else NA_real_,
      measured_end = if (any(mw_trusted)) max(trusted_at) else NA_real_,
      extrapolated_mass = extrap_mass
    )
  )
}

#' Normalize Multi-Angle Light Scattering Detectors with an Isotropic Standard
#'
#' Computes per-angle photodiode normalization factors from an injection of an
#' isotropic scatterer (\eqn{R_g < 10\text{ nm}}, such as toluene, BSA monomer,
#' or low-MW narrow polystyrene/PEG) relative to a reference angle (typically
#' \eqn{90^\circ}).
#'
#' @param data One-row data frame containing baseline-corrected, delay-aligned
#'   light scattering measure columns.
#' @param mals_cols Character vector of light scattering measure column names
#'   (at least 2 angles).
#' @param angles Numeric vector of detection angles in degrees matching
#'   `mals_cols`.
#' @param reference_angle Reference detection angle in degrees (default `90`).
#'   Must be present in `angles`.
#' @param window Optional length-2 numeric elution window `c(start, end)`
#'   enclosing the isotropic standard peak. Auto-detected from the reference
#'   angle when `NULL`.
#'
#' @return An object of class `sec_mals_normalization` with:
#' - `factors`: named numeric vector of multiplicative normalization factors
#'   (`factors[ref] == 1`) scaling each angle onto the reference detector's
#'   calibrated Rayleigh-ratio scale.
#' - `angles`: named numeric vector of angles.
#' - `reference_angle`: scalar reference angle.
#' - `summary`: tibble with `column`, `angle`, `area`, `factor`, and
#'   `shape_misfit` (RMS peak-shape difference after normalization).
#'
#' @family sec-calibration
#' @seealso [step_sec_mals()], [measure_sec_detector_calibration()]
#' @export
measure_sec_mals_normalize <- function(
  data,
  mals_cols,
  angles,
  reference_angle = 90,
  window = NULL
) {
  if (!is.data.frame(data) || nrow(data) != 1L) {
    cli::cli_abort("{.arg data} must be a one-row data frame.")
  }
  if (!is.character(mals_cols) || length(mals_cols) < 2L) {
    cli::cli_abort("{.arg mals_cols} must name at least 2 scattering columns.")
  }
  if (
    !is.numeric(angles) ||
      length(angles) != length(mals_cols) ||
      !all(is.finite(angles)) ||
      any(angles <= 0 | angles >= 180) ||
      anyDuplicated(angles)
  ) {
    cli::cli_abort(
      "{.arg angles} must contain distinct finite angles in (0, 180) matching {.arg mals_cols}."
    )
  }
  angles <- .sec_detector_order(angles, mals_cols)
  ref_idx <- which(abs(angles - reference_angle) < 1e-6)
  if (length(ref_idx) != 1L) {
    cli::cli_abort(
      "{.arg reference_angle} ({reference_angle}) must match one entry in {.arg angles}."
    )
  }
  absent <- setdiff(mals_cols, find_measure_cols(data))
  if (length(absent) > 0L) {
    cli::cli_abort(
      "Measure column{?s} {.val {absent}} not found in {.arg data}."
    )
  }

  curves <- lapply(mals_cols, function(col) data[[col]][[1L]])
  ref_curve <- curves[[ref_idx]]
  for (j in seq_along(curves)) {
    .sec_assert_aligned_curves(curves[[j]], ref_curve, mals_cols[j])
  }

  ord <- order(ref_curve$location)
  loc <- ref_curve$location[ord]
  ref_val <- ref_curve$value[ord]

  if (is.null(window)) {
    span <- .sec_signal_span(loc, ref_val)
    if (is.null(span)) {
      cli::cli_abort(
        "No peak detected above noise in reference column {.val {mals_cols[ref_idx]}}."
      )
    }
    window <- c(span$start, span$end)
  } else {
    window <- .sec_validate_integration_range(window)
  }

  used <- loc >= window[1] & loc <= window[2] & is.finite(ref_val)
  if (sum(used) < 3L) {
    cli::cli_abort("Fewer than 3 points fall inside {.arg window}.")
  }
  w <- .sec_segment_widths(loc[used])
  ref_u <- ref_val[used]
  ref_area <- sum(ref_u * w)
  if (!is.finite(ref_area) || ref_area <= 0) {
    cli::cli_abort(
      "Reference scattering peak must have positive integrated area."
    )
  }

  areas <- numeric(length(mals_cols))
  factors <- numeric(length(mals_cols))
  misfits <- numeric(length(mals_cols))
  ref_peak <- max(abs(ref_u))

  for (j in seq_along(mals_cols)) {
    vj <- curves[[j]]$value[ord][used]
    areas[j] <- sum(vj * w)
    if (!is.finite(areas[j]) || areas[j] <= 0) {
      cli::cli_abort(
        "Scattering column {.val {mals_cols[j]}} has non-positive peak area."
      )
    }
    factors[j] <- ref_area / areas[j]
    scaled <- vj * factors[j]
    misfits[j] <- sqrt(mean((scaled - ref_u)^2)) / ref_peak
  }

  names(factors) <- mals_cols
  names(angles) <- mals_cols
  summary_tbl <- tibble::tibble(
    column = mals_cols,
    angle = unname(angles),
    area = areas,
    factor = unname(factors),
    shape_misfit = misfits
  )

  poor <- summary_tbl$column[summary_tbl$shape_misfit > 0.05]
  if (length(poor) > 0L) {
    cli::cli_warn(c(
      "Normalized peak shape for {.val {poor}} differs from the {reference_angle}-degree reference by more than 5%.",
      "i" = "Check inter-detector alignment, dust spikes, or isotropic standard size (Rg < 10 nm)."
    ))
  }

  structure(
    list(
      factors = factors,
      angles = angles,
      reference_angle = reference_angle,
      window = window,
      summary = summary_tbl
    ),
    class = "sec_mals_normalization"
  )
}

#' @export
print.sec_mals_normalization <- function(x, ...) {
  cat(
    "<sec_mals_normalization> (",
    length(x$factors),
    " angles, ref = ",
    x$reference_angle,
    " deg)\n",
    sep = ""
  )
  print(x$summary)
  invisible(x)
}

#' @export
tidy.sec_mals_normalization <- function(x, ...) {
  x$summary
}

#' Fit SEC-MALS Conformation Scaling Plot (log Rg vs log Mw)
#'
#' Fits the power-law conformation relation \eqn{R_g = k M^\nu} across trusted
#' elution slices of a MALS or triple-detection run, returning the Flory
#' scaling exponent \eqn{\nu}, its 95% confidence interval, goodness of fit,
#' and physical conformation classification.
#'
#' @param data Baked data frame containing molecular-weight and radius-of-
#'   gyration measure columns (and optional concentration column for slice
#'   weighting).
#' @param mw_col Name of the molecular-weight measure column, in g/mol. A log10
#'   column from a calibration step is converted.
#' @param rg_col Name of the radius-of-gyration measure column (nm).
#' @param concentration_col Optional name of the concentration measure column
#'   used to weight slices by mass. When `NULL`, slices are weighted equally.
#' @param min_rg Minimum finite `Rg` (in nm) included in the regression. Default
#'   is `10` nm (below ~10 nm MALS angular dissymmetry is weak).
#'
#' @return A tibble of class `sec_conformation` (one row per injection) with
#'   columns `slope` (\eqn{\nu}), `slope_se`, `ci_low`, `ci_high`, `intercept`,
#'   `r_squared`, `n_slices`, `mw_range`, `rg_range`, and `regime`.
#'
#' @details
#' Standard physical interpretation of the conformation scaling exponent
#' \eqn{\nu = d\log_{10}(R_g)/d\log_{10}(M)}:
#' - \eqn{\nu \approx 0.33}: compact sphere / globular protein
#' - \eqn{0.40 \le \nu < 0.48}: branched or compact coil
#' - \eqn{0.48 \le \nu \le 0.65}: flexible random coil (0.50 theta, 0.588 good solvent)
#' - \eqn{0.65 < \nu \le 0.85}: semiflexible / extended chain
#' - \eqn{\nu > 0.85}: rigid rod
#'
#' @family sec-polymer
#' @seealso [step_sec_mals()], [plot_sec_conformation()]
#' @export
measure_sec_conformation <- function(
  data,
  mw_col = "mw_mals",
  rg_col = "rg_mals",
  concentration_col = NULL,
  min_rg = 10
) {
  if (!is.data.frame(data)) {
    cli::cli_abort("{.arg data} must be a data frame.")
  }
  cols <- c(mw_col, rg_col, concentration_col)
  absent <- setdiff(cols, find_measure_cols(data))
  if (length(absent) > 0L) {
    cli::cli_abort(
      "Measure column{?s} {.val {absent}} not found in {.arg data}."
    )
  }

  classify_regime <- function(nu) {
    if (!is.finite(nu)) {
      return(NA_character_)
    }
    if (nu < 0.40) {
      "compact_sphere"
    } else if (nu < 0.48) {
      "branched_or_compact"
    } else if (nu <= 0.65) {
      "random_coil"
    } else if (nu <= 0.85) {
      "extended_chain"
    } else {
      "rigid_rod"
    }
  }

  mw_tag <- attr(data[[mw_col]], "sec_mw_curve", exact = TRUE)
  mw_is_log10 <- is.list(mw_tag) && identical(mw_tag$scale, "log10")

  rows <- lapply(seq_len(nrow(data)), function(i) {
    mw_curve <- data[[mw_col]][[i]]
    rg_curve <- data[[rg_col]][[i]]
    .sec_assert_aligned_curves(rg_curve, mw_curve, "Rg")
    mw <- if (mw_is_log10) 10^mw_curve$value else mw_curve$value
    rg <- rg_curve$value
    if (!is.null(concentration_col)) {
      conc_curve <- data[[concentration_col]][[i]]
      .sec_assert_aligned_curves(conc_curve, mw_curve, "Concentration")
      loc <- mw_curve$location
      ord <- order(loc)
      seg_w <- rep(0, length(loc))
      seg_w[ord] <- .sec_segment_widths(loc[ord])
      wt <- pmax(conc_curve$value, 0) * seg_w
    } else {
      wt <- rep(1, length(mw))
    }

    ok <- is.finite(mw) &
      mw > 0 &
      is.finite(rg) &
      rg >= min_rg &
      is.finite(wt) &
      wt > 0
    if (sum(ok) < 3L) {
      return(tibble::tibble(
        row = i,
        slope = NA_real_,
        slope_se = NA_real_,
        ci_low = NA_real_,
        ci_high = NA_real_,
        intercept = NA_real_,
        r_squared = NA_real_,
        n_slices = sum(ok),
        regime = NA_character_
      ))
    }

    lx <- log10(mw[ok])
    ly <- log10(rg[ok])
    w <- wt[ok]
    if (!is.finite(stats::sd(lx)) || stats::sd(lx) <= 1e-12) {
      return(tibble::tibble(
        row = i,
        slope = NA_real_,
        slope_se = NA_real_,
        ci_low = NA_real_,
        ci_high = NA_real_,
        intercept = NA_real_,
        r_squared = NA_real_,
        n_slices = sum(ok),
        regime = NA_character_
      ))
    }
    fit <- stats::lm(ly ~ lx, weights = w)
    sm <- suppressWarnings(summary(fit))
    co <- sm$coefficients
    if (!"lx" %in% rownames(co)) {
      return(tibble::tibble(
        row = i,
        slope = NA_real_,
        slope_se = NA_real_,
        ci_low = NA_real_,
        ci_high = NA_real_,
        intercept = NA_real_,
        r_squared = NA_real_,
        n_slices = sum(ok),
        regime = NA_character_
      ))
    }
    slope <- unname(co["lx", "Estimate"])
    se <- unname(co["lx", "Std. Error"])
    df <- fit$df.residual
    crit <- if (df > 0L) stats::qt(0.975, df = df) else NA_real_

    tibble::tibble(
      row = i,
      slope = slope,
      slope_se = se,
      ci_low = slope - crit * se,
      ci_high = slope + crit * se,
      intercept = unname(co["(Intercept)", "Estimate"]),
      r_squared = sm$r.squared,
      n_slices = sum(ok),
      regime = classify_regime(slope)
    )
  })

  out <- dplyr::bind_rows(rows)
  class(out) <- c("sec_conformation", class(out))
  out
}

# Unnamed vectors follow detector order. A named vector must describe a bijection.
.sec_detector_order <- function(values, columns, require_names = FALSE) {
  if (
    !is.character(columns) ||
      anyNA(columns) ||
      !all(nzchar(trimws(columns))) ||
      anyDuplicated(columns)
  ) {
    cli::cli_abort("MALS detector columns must have unique, nonempty names.")
  }
  ids <- names(values)
  if (is.null(ids) && !require_names) {
    return(values)
  }
  if (is.null(ids) || anyDuplicated(ids) || !setequal(ids, columns)) {
    cli::cli_abort(
      "Named values must match every MALS detector column exactly once."
    )
  }
  unname(values[columns])
}

.sec_detector_settings <- function(
  columns,
  angles,
  calibration,
  normalization
) {
  angles <- .sec_detector_order(angles, columns)
  if (inherits(normalization, "sec_mals_normalization")) {
    recorded <- .sec_detector_order(normalization$angles, columns, TRUE)
    if (!is.numeric(recorded) || !isTRUE(all(recorded == angles))) {
      cli::cli_abort(
        "Normalization angles must agree with the fitted detector angles."
      )
    }
    normalization <- .sec_detector_order(normalization$factors, columns, TRUE)
  }
  calibration <- .sec_detector_order(calibration %||% 1, columns)
  list(
    angles = angles,
    calibration = rep_len(calibration, length(columns)),
    normalization = .sec_detector_order(
      normalization %||% rep(1, length(columns)),
      columns
    )
  )
}

.sec_validate_mals_factors <- function(normalization_factors, angles) {
  factors <- if (inherits(normalization_factors, "sec_mals_normalization")) {
    normalization_factors$factors
  } else {
    normalization_factors
  }
  if (
    !is.null(normalization_factors) &&
      (!is.numeric(factors) ||
        length(factors) != length(angles) ||
        !all(is.finite(factors)) ||
        any(factors <= 0))
  ) {
    cli::cli_abort(
      "{.arg normalization_factors} must provide one positive finite factor per angle."
    )
  }
}
