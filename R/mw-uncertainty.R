# Uncertainty of molecular-weight averages.
#
# A calibration curve is fitted once, so its error moves neighbouring slices
# together. Treating the residual error as if it applied to every average
# separately overstates the result, most of all for dispersity, where a shared
# shift cancels. These helpers keep that correlation.

#' Keep the parts of a calibration fit needed to propagate its error
#'
#' The fit itself is not stored because its environment can hold a copy of the
#' training data. `unscaled` is the coefficient covariance for a unit error in
#' each standard. `covariance` uses the residual error, so it is absent when the
#' standards leave no residual degrees of freedom.
#' @noRd
.sec_calibration_model <- function(fit, range, extrapolation) {
  model <- list(range = range, extrapolation = extrapolation)

  if (inherits(fit, "gam")) {
    sigma <- sqrt(summary(fit)$scale)
    unscaled <- if (is.finite(sigma) && sigma > 0) stats::vcov(fit) / sigma^2
    model$smooth <- fit$smooth[[1]]
  } else {
    fit_summary <- suppressWarnings(summary(fit))
    sigma <- fit_summary$sigma
    unscaled <- fit_summary$cov.unscaled
    basis <- fit$model[[2]]
    if (inherits(basis, "poly")) {
      model$degree <- max(attr(basis, "degree"))
      model$coefs <- attr(basis, "coefs")
    }
  }
  if (
    is.null(unscaled) ||
      !all(is.finite(unscaled)) ||
      nrow(unscaled) != length(stats::coef(fit))
  ) {
    return(model)
  }
  model$unscaled <- unname(unscaled)

  df <- fit$df.residual
  if (!is.null(df) && is.finite(df) && df > 0 && is.finite(sigma)) {
    model$covariance <- model$unscaled * sigma^2
  }
  model
}

#' Design matrix of the calibration at given elution positions
#'
#' With linear extrapolation the predicted curve follows the tangent at the
#' nearest boundary, so the design matrix does as well.
#' @noRd
.sec_calibration_design <- function(model, location) {
  basis <- function(x) {
    if (!is.null(model$smooth)) {
      cbind(1, mgcv::PredictMat(model$smooth, data.frame(location = x)))
    } else if (is.null(model$coefs)) {
      cbind(1, x)
    } else {
      cbind(1, stats::poly(x, degree = model$degree, coefs = model$coefs))
    }
  }

  if (!identical(model$extrapolation, "linear")) {
    return(unname(basis(location)))
  }
  inside <- pmin(pmax(location, model$range[1]), model$range[2])
  design <- basis(inside)
  delta <- max(diff(model$range), 1) * 1e-6
  for (boundary in model$range) {
    outside <- inside == boundary & location != boundary
    if (any(outside)) {
      probe <- basis(boundary + c(-delta, delta))
      slope <- (probe[2, ] - probe[1, ]) / (2 * delta)
      design[outside, ] <- design[outside, , drop = FALSE] +
        outer(location[outside] - boundary, slope)
    }
  }
  unname(design)
}

#' Detector readings behind each slice
#'
#' Each slice lies between two neighbouring readings. `left` is the index of the
#' lower one and `fraction` is the weight of the upper one.
#' @noRd
.sec_reading_shares <- function(location, readings) {
  readings <- sort(readings)
  left <- findInterval(location, readings, all.inside = TRUE)
  step <- readings[left + 1L] - readings[left]
  list(left = left, fraction = (location - readings[left]) / step)
}

#' Validate a non-negative relative uncertainty scalar
#' @noRd
.sec_validate_rel_error <- function(value, name) {
  if (
    !is.numeric(value) ||
      length(value) != 1L ||
      !is.finite(value) ||
      value < 0
  ) {
    cli::cli_abort("{.arg {name}} must be a single non-negative finite number.")
  }
  as.numeric(value)
}

#' Build absolute light-scattering uncertainty metadata for a tagged MW curve
#'
#' When concentration comes from a calibrated RI detector sharing the same
#' `dn/dc`, K * c scales linearly with `dn/dc` (sensitivity = -1). When
#' concentration is independent of `dn/dc` (e.g. injected-mass normalization
#' or UV), K * c scales with `(dn/dc)^2` (sensitivity = -2).
#' @noRd
.sec_absolute_uncertainty_meta <- function(
  dn_dc_rel_error = 0,
  calibration_constant_rel_error = 0,
  calibration_uncertainty = NULL,
  injection_mass_rel_error = 0,
  dn_dc_in_concentration = FALSE,
  slice_rel_se = NULL,
  visc_rel_se = NULL,
  visc_cal_phi = NULL,
  virial_gamma = NULL,
  detector_gamma = NULL,
  size_beta = NULL,
  tail_info = NULL,
  iv_tail_info = NULL
) {
  dn_dc_rel_error <- .sec_validate_rel_error(dn_dc_rel_error, "dn_dc_rel_error")
  calibration_constant_rel_error <- .sec_validate_rel_error(
    calibration_constant_rel_error,
    "calibration_constant_rel_error"
  )
  injection_mass_rel_error <- .sec_validate_rel_error(
    injection_mass_rel_error,
    "injection_mass_rel_error"
  )
  dn_dc_sensitivity <- if (isTRUE(dn_dc_in_concentration)) 1 else 2

  sys_rel <- sqrt(
    calibration_constant_rel_error^2 +
      (dn_dc_sensitivity * dn_dc_rel_error)^2 +
      injection_mass_rel_error^2
  )

  list(
    systematic_rel_error = sys_rel,
    dn_dc_rel_error = dn_dc_rel_error,
    dn_dc_sensitivity = dn_dc_sensitivity,
    dn_dc_in_concentration = isTRUE(dn_dc_in_concentration),
    calibration_constant_rel_error = calibration_constant_rel_error,
    calibration_uncertainty = calibration_uncertainty,
    injection_mass_rel_error = injection_mass_rel_error,
    slice_rel_se = slice_rel_se,
    visc_rel_se = visc_rel_se,
    visc_cal_phi = visc_cal_phi,
    virial_gamma = virial_gamma,
    detector_gamma = detector_gamma,
    size_beta = size_beta,
    tail_info = tail_info,
    iv_tail_info = iv_tail_info
  )
}

#' Pull back log-scale gradients on filled readings onto the trusted readings
#' that generated the log-linear tail fit or interior linear interpolation in
#' `.sec_fill_curve()`.
#' @noRd
.sec_pullback_filled_curve <- function(grad, x_ord, ord_r, ti) {
  n_r <- length(x_ord)
  if (
    !is.list(ti) ||
      length(ti$trusted) != n_r ||
      length(ti$filled) != n_r ||
      !any(ti$filled) ||
      sum(ti$trusted) < 5L
  ) {
    return(grad)
  }
  tr_ord <- ti$trusted[ord_r]
  fl_ord <- ti$filled[ord_r]
  fw_ord <- if (length(ti$fill_weight) == n_r) {
    ti$fill_weight[ord_r]
  } else {
    as.numeric(tr_ord)
  }
  eff_x_ord <- if (
    is.numeric(ti$eff_location) && length(ti$eff_location) == n_r
  ) {
    ti$eff_location[ord_r]
  } else {
    x_ord
  }
  x_tr <- x_ord[tr_ord]
  w_tr <- fw_ord[tr_ord]
  ends_tr <- range(x_tr)
  inside_fl <- fl_ord & x_ord > ends_tr[1] & x_ord < ends_tr[2]
  outside_fl <- fl_ord & !inside_fl

  if (any(outside_fl)) {
    W_sum <- sum(w_tr)
    centre <- sum(w_tr * x_tr) / W_sum
    spread <- sum(w_tr * (x_tr - centre)^2)
    if (is.finite(W_sum) && W_sum > 0 && is.finite(spread) && spread > 0) {
      S0 <- colSums(grad[outside_fl, , drop = FALSE])
      S1 <- colSums(
        grad[outside_fl, , drop = FALSE] * (eff_x_ord[outside_fl] - centre)
      )
      grad[tr_ord, ] <- grad[tr_ord, ] +
        outer(w_tr / W_sum, S0) +
        outer(w_tr * (x_tr - centre) / spread, S1)
      grad[outside_fl, ] <- 0
    }
  }
  if (any(inside_fl)) {
    tr_idx <- which(tr_ord)
    for (j in which(inside_fl)) {
      pos <- findInterval(x_ord[j], x_tr)
      if (pos >= 1L && pos < length(tr_idx)) {
        iL <- tr_idx[pos]
        iR <- tr_idx[pos + 1L]
        frac <- (x_ord[j] - x_ord[iL]) / (x_ord[iR] - x_ord[iL])
        grad[iL, ] <- grad[iL, ] + (1 - frac) * grad[j, ]
        grad[iR, ] <- grad[iR, ] + frac * grad[j, ]
        grad[j, ] <- 0
      }
    }
  }
  grad
}

#' Standard uncertainties of Mn, Mw, Mz and dispersity
#'
#' First-order ISO GUM propagation combining:
#' - Conventional calibration fit covariance (when present), OR
#' - Absolute light-scattering systematic calibration errors (detector
#'   constants, dn/dc with concentration coupling, injected mass) with
#'   slice-dependent sensitivities plus random scattering/angular errors, AND
#' - Concentration detector noise.
#'
#' @param slices Output of `.sec_mw_slices()`.
#' @param readings Elution positions of the recorded detector signal.
#' @param noise Standard deviation of the detector signal.
#' @param model Output of `.sec_calibration_model()` or absolute-uncertainty
#'   calibration metadata, or `NULL`.
#' @param calibration_error Optional standard deviation of one standard in
#'   log10(MW), which replaces the residual error of the fit.
#' @param reading_mw Molecular weight at each reading when the curve holds
#'   absolute values, or `NULL` when it holds log10 values.
#' @param row_index Injection row index (used to select per-injection
#'   `slice_rel_se` when present).
#' @noRd
.sec_mw_uncertainty <- function(
  slices,
  readings,
  noise,
  model = NULL,
  calibration_error = NULL,
  reading_mw = NULL,
  reading_signal = NULL,
  row_index = 1L,
  include_budget = FALSE
) {
  valid <- is.finite(slices$mw) & slices$mw > 0
  mw <- slices$mw[valid]
  weight <- slices$weight[valid]
  width <- unlist(
    lapply(split(slices$location, slices$segment), .sec_segment_widths),
    use.names = FALSE
  )[valid]

  total <- sum(weight)
  first <- weight / mw
  second <- weight * mw
  third <- weight * mw^2
  mn <- total / sum(first)
  mw_average <- sum(second) / total
  mz <- sum(third) / sum(second)

  # Relative change in each average for a relative change in M at each slice.
  by_mass <- cbind(
    mn = first / sum(first),
    mw = second / sum(second),
    mz = 2 * third / sum(third) - second / sum(second)
  )
  # Relative change in each average for a change in weight at each slice.
  by_weight <- cbind(
    mn = 1 / total - (1 / mw) / sum(first),
    mw = mw / sum(second) - 1 / total,
    mz = mw^2 / sum(third) - mw / sum(second)
  )
  # Negative readings are clipped to zero, and a small change leaves them there.
  by_weight[weight == 0, ] <- 0
  with_dispersity <- function(x) cbind(x, dispersity = x[, "mw"] - x[, "mn"])

  n_r <- length(readings)
  ord_r <- order(readings)
  x_ord <- readings[ord_r]
  metric_names <- c("mn", "mw", "mz", "dispersity")

  accumulate_readings <- function(left_mat, right_mat, left_idx) {
    out <- matrix(0, nrow = n_r, ncol = 4L, dimnames = list(NULL, metric_names))
    rs <- rowsum(rbind(left_mat, right_mat), c(left_idx, left_idx + 1L))
    out[as.integer(rownames(rs)), ] <- rs
    out
  }

  # A boundary slice is interpolated between two readings, so its noise is
  # theirs. Collect every slice's effect on the reading it came from.
  shares <- .sec_reading_shares(slices$location[valid], readings)
  W_grad <- accumulate_readings(
    with_dispersity(by_weight) * width * (1 - shares$fraction),
    with_dispersity(by_weight) * width * shares$fraction,
    shares$left
  )
  noise_variance <- colSums(W_grad^2) * noise^2

  budget <- NULL
  abs_meta <- if (is.list(model)) model$absolute_uncertainty else NULL

  if (!is.null(abs_meta) && is.null(calibration_error)) {
    # Reading-level relative MW sensitivity d(ln avg) / d(ln M_r)
    lower <- 1 - shares$fraction
    upper <- shares$fraction
    if (!is.null(reading_mw)) {
      reading_mw_ord <- reading_mw[ord_r]
      lower <- ifelse(
        lower == 0 | !is.finite(reading_mw_ord[shares$left]),
        0,
        lower * reading_mw_ord[shares$left] / mw
      )
      upper <- ifelse(
        upper == 0 | !is.finite(reading_mw_ord[shares$left + 1L]),
        0,
        upper * reading_mw_ord[shares$left + 1L] / mw
      )
    }
    bm_disp <- with_dispersity(by_mass)
    M_grad <- accumulate_readings(
      bm_disp * lower,
      bm_disp * upper,
      shares$left
    )

    # Propagate fitted-tail sensitivities back to the trusted readings that
    # generated the log-linear trend or interior interpolation in .sec_fill_curve().
    tail_list <- abs_meta$tail_info
    if (is.list(tail_list) && length(tail_list) >= row_index) {
      M_grad <- .sec_pullback_filled_curve(
        M_grad,
        x_ord,
        ord_r,
        tail_list[[row_index]]
      )
    }

    # Correlated systematic uncertainties (calibration constants, dn/dc, mass).
    gamma_list <- abs_meta$virial_gamma
    gamma_ord <- if (
      is.list(gamma_list) &&
        length(gamma_list) >= row_index &&
        is.numeric(gamma_list[[row_index]]) &&
        length(gamma_list[[row_index]]) == n_r
    ) {
      g <- gamma_list[[row_index]][ord_r]
      ifelse(is.finite(g) & g > 0, g, 1)
    } else {
      rep(1, n_r)
    }
    beta_list <- abs_meta$size_beta
    beta_ord <- if (
      is.list(beta_list) &&
        length(beta_list) >= row_index &&
        is.numeric(beta_list[[row_index]]) &&
        length(beta_list[[row_index]]) == n_r
    ) {
      b <- beta_list[[row_index]][ord_r]
      ifelse(is.finite(b) & b > -1 & b <= 0, b, 0)
    } else {
      rep(0, n_r)
    }
    size_amp <- 1 / pmax(1 + beta_ord, 1e-6)

    # Reading-level sensitivity to log(IV): d(ln M_r)/d(ln IV_r) = -beta_r / (1 + beta_r).
    # Pull back any filled-IV readings onto the trusted IV readings before
    # squaring viscometer and concentration detector errors.
    IV_grad <- -M_grad * (beta_ord * size_amp)
    iv_tail_list <- abs_meta$iv_tail_info
    if (is.list(iv_tail_list) && length(iv_tail_list) >= row_index) {
      IV_grad <- .sec_pullback_filled_curve(
        IV_grad,
        x_ord,
        ord_r,
        iv_tail_list[[row_index]]
      )
    }

    cal_err <- abs_meta$calibration_constant_rel_error %||% 0
    cal_unc <- abs_meta$calibration_uncertainty
    dndc_err <- abs_meta$dn_dc_rel_error %||% 0
    mass_err <- abs_meta$injection_mass_rel_error %||% 0
    dndc_in_c <- isTRUE(abs_meta$dn_dc_in_concentration) ||
      identical(abs_meta$dn_dc_sensitivity, 1)

    visc_phi_list <- abs_meta$visc_cal_phi
    visc_phi_ord <- if (
      is.list(visc_phi_list) &&
        length(visc_phi_list) >= row_index &&
        is.numeric(visc_phi_list[[row_index]]) &&
        length(visc_phi_list[[row_index]]) == n_r
    ) {
      vp <- visc_phi_list[[row_index]][ord_r]
      ifelse(is.finite(vp) & vp > 0, vp, 1)
    } else {
      rep(1, n_r)
    }

    g_ls <- colSums(M_grad * (gamma_ord * size_amp))
    g_c_total <- colSums(M_grad * size_amp + IV_grad)
    g_visc <- colSums(IV_grad * visc_phi_ord)

    joint <- is.list(cal_unc) &&
      is.list(cal_unc$sensitivities) &&
      is.list(cal_unc$components)
    if (joint) {
      sens <- cal_unc$sensitivities
      comp <- cal_unc$components
      g_ri_cal <- if (dndc_in_c) -g_c_total else rep(0, 4L)
      g_v_cal <- if (isTRUE(cal_unc$has_viscometer)) g_visc else rep(0, 4L)

      det_gamma_list <- abs_meta$detector_gamma
      det_mat <- if (
        is.list(det_gamma_list) &&
          length(det_gamma_list) >= row_index &&
          is.matrix(det_gamma_list[[row_index]]) &&
          nrow(det_gamma_list[[row_index]]) == n_r
      ) {
        det_gamma_list[[row_index]][ord_r, , drop = FALSE]
      } else {
        NULL
      }

      if (!is.null(det_mat) && ncol(det_mat) >= 1L) {
        det_names <- colnames(det_mat)
        n_det <- ncol(det_mat)
        resolve_det_sens <- function(v, default_val) {
          if (is.null(v)) {
            return(rep(default_val, n_det))
          }
          if (length(v) == 1L) {
            return(rep(unname(v), n_det))
          }
          if (!is.null(det_names) && all(det_names %in% names(v))) {
            return(unname(v[det_names]))
          }
          unname(v[seq_len(n_det)])
        }
        smw_vec <- resolve_det_sens(sens$mw, 1)
        smass_vec <- resolve_det_sens(sens$mass_ls, 1)
        siv_vec <- resolve_det_sens(sens$iv_ls, 0)
        s_std_mw <- rep(0, 4L)
        s_std_mass <- g_ri_cal + g_v_cal * (sens$mass_visc %||% 0)
        s_std_dndc <- g_ri_cal
        s_std_iv <- g_v_cal * (sens$iv_visc %||% 0)
        for (j in seq_len(n_det)) {
          g_ls_j <- colSums(M_grad * (det_mat[, j] * size_amp))
          s_std_mw <- s_std_mw + g_ls_j * smw_vec[j]
          s_std_mass <- s_std_mass + g_ls_j * smass_vec[j]
          s_std_dndc <- s_std_dndc + g_ls_j * 2
          s_std_iv <- s_std_iv + g_ls_j * siv_vec[j]
        }
      } else {
        s_std_mw <- g_ls * unname((sens$mw %||% 1)[1L])
        s_std_mass <- g_ls *
          unname((sens$mass_ls %||% 1)[1L]) +
          g_ri_cal +
          g_v_cal * (sens$mass_visc %||% 0)
        s_std_dndc <- g_ls * 2 + g_ri_cal
        s_std_iv <- g_ls *
          unname((sens$iv_ls %||% 0)[1L]) +
          g_v_cal * (sens$iv_visc %||% 0)
      }
      cal_std_var <- (s_std_mw * (comp$standard_mw_rel_error %||% 0))^2 +
        (s_std_mass * (comp$standard_mass_rel_error %||% 0))^2 +
        (s_std_dndc * (comp$standard_dn_dc_rel_error %||% 0))^2 +
        (s_std_iv * (comp$standard_iv_rel_error %||% 0))^2
    } else {
      cal_std_var <- (g_ls * cal_err)^2
    }

    g_dndc <- if (dndc_in_c) 2 * g_ls - g_c_total else 2 * g_ls
    g_mass <- g_c_total
    random_variance <- numeric(4L)

    # Per-reading random scattering/angular fit standard errors (independent
    # across original readings, contributing to dispersity as well as Mn/Mw/Mz).
    slice_se_list <- abs_meta$slice_rel_se
    if (is.list(slice_se_list) && length(slice_se_list) >= row_index) {
      se_readings <- slice_se_list[[row_index]]
      if (is.numeric(se_readings) && length(se_readings) == n_r) {
        se_ord <- se_readings[ord_r]
        se_ord[!is.finite(se_ord) | se_ord < 0] <- 0
        random_variance <- random_variance +
          colSums((M_grad * se_ord)^2)
      }
    }

    # Per-reading random viscometer standard errors on trusted IV readings
    # (aggregated through IV_grad for any filled-IV readings).
    visc_se_list <- abs_meta$visc_rel_se
    if (is.list(visc_se_list) && length(visc_se_list) >= row_index) {
      vse_readings <- visc_se_list[[row_index]]
      if (is.numeric(vse_readings) && length(vse_readings) == n_r) {
        vse_ord <- vse_readings[ord_r]
        vse_ord[!is.finite(vse_ord) | vse_ord < 0] <- 0
        random_variance <- random_variance +
          colSums((IV_grad * vse_ord)^2)
      }
    }

    # Concentration detector noise enters slice weights (W_grad), direct
    # M_r ~ 1/c_r (M_grad * size_amp), and IV_j = sp_j/c_j (IV_grad).
    if (!is.null(reading_signal) && length(reading_signal) == n_r) {
      c_ord <- reading_signal[ord_r]
      inv_c <- ifelse(is.finite(c_ord) & c_ord > 0, 1 / c_ord, 0)
      C_grad <- W_grad - (M_grad * size_amp + IV_grad) * inv_c
      noise_variance <- colSums(C_grad^2) * noise^2
    }

    # Keep the variance terms used by the averages, including the fitted
    # reading gradients. A detector standard may carry several correlated inputs.
    components <- rbind(
      dn_dc = (g_dndc * dndc_err)^2,
      calibration_constant = cal_std_var,
      injection_mass = (g_mass * mass_err)^2,
      detector_and_angular_noise = random_variance + noise_variance
    )
    relative <- sqrt(colSums(components))
    if (include_budget) {
      gradients <- rbind(g_dndc, g_ls, g_mass)
      if (joint) {
        gradients[2L, ] <- NA_real_
      }
      budget <- .sec_propagated_budget(
        components,
        gradients,
        c(dndc_err, if (joint) NA_real_ else cal_err, mass_err)
      )
    }
  } else {
    covariance <- if (is.null(calibration_error)) {
      model$covariance
    } else if (!is.null(model$unscaled)) {
      model$unscaled * calibration_error^2
    }
    if (is.null(covariance)) {
      # Without a fit only a shift common to every slice can be described. It
      # cancels in Mw/Mn, so it carries no information about dispersity.
      shared <- log(10) * calibration_error
      calibration_variance <- c(
        mn = shared^2,
        mw = shared^2,
        mz = shared^2,
        dispersity = NA_real_
      )
    } else {
      # Slices at a limit interpolate the recorded curve, so their error does too.
      design <- .sec_calibration_design(model, sort(readings))
      lower <- 1 - shares$fraction
      upper <- shares$fraction
      if (!is.null(reading_mw)) {
        # Interpolating M and not log(M) weights each end by its share of M.
        reading_mw <- reading_mw[order(readings)]
        lower <- ifelse(lower == 0, 0, lower * reading_mw[shares$left] / mw)
        upper <- ifelse(
          upper == 0,
          0,
          upper * reading_mw[shares$left + 1L] / mw
        )
      }
      design <- design[shares$left, , drop = FALSE] *
        lower +
        design[shares$left + 1L, , drop = FALSE] * upper
      gradient <- log(10) * crossprod(design, with_dispersity(by_mass))
      calibration_variance <- colSums(gradient * (covariance %*% gradient))
    }
    relative <- sqrt(pmax(calibration_variance, 0) + noise_variance)
  }
  result <- stats::setNames(
    relative * c(mn, mw_average, mz, mw_average / mn),
    paste0(c("mn", "mw", "mz", "dispersity"), "_uncertainty")
  )
  if (!is.null(budget)) {
    attr(result, "budget") <- budget
  }
  result
}

.sec_propagated_budget <- function(components, gradients, inputs) {
  variance <- unname(components[, "mw"])
  rownames(gradients) <- NULL
  total <- sum(variance)
  shares <- if (is.finite(total) && total > 0) {
    100 * c(variance, total) / total
  } else {
    rep(total, 5L)
  }
  tibble::tibble(
    source = c(rownames(components), "combined"),
    relative_input_sd = c(inputs, NA_real_, NA_real_),
    sensitivity = c(abs(gradients[, "mw"]), NA_real_, NA_real_),
    relative_mw_contribution = sqrt(c(variance, total)),
    variance_share_pct = shares,
    cancels_in_dispersity = c(abs(gradients[, "dispersity"]) < 1e-12, FALSE, NA)
  )
}

#' Plan an Approximate Uncertainty Budget for Light-Scattering SEC Molar Mass
#'
#' This planning approximation assumes constant sensitivities and common
#' multiplicative calibration errors. For a fitted trace with slice-dependent
#' sensitivities and measured noise use [step_sec_mw_averages()] with
#' `include_budget = TRUE` and `include_uncertainty = TRUE`.
#'
#' Summarizes the relative contributions of `dn/dc` uncertainty (accounting for
#' whether concentration shares `dn/dc`), detector calibration constant
#' uncertainty, injected-mass uncertainty, and detector/angular random noise
#' to the combined standard uncertainty of \eqn{M_w}.
#'
#' @param dn_dc_rel_error Relative standard uncertainty of `dn/dc` (e.g. `0.02`
#'   for 2%). Default is `0`.
#' @param calibration_constant_rel_error Relative standard uncertainty of the
#'   scattering calibration constant. Default is `0`.
#' @param injection_mass_rel_error Relative standard uncertainty of injected
#'   mass (when concentration relies on injected mass). Default is `0`.
#' @param random_mw_rel_error Relative standard uncertainty of \eqn{M_w} from
#'   detector noise and slice angular fits. Default is `0`.
#' @param dn_dc_in_concentration Logical. `TRUE` if concentration comes from a
#'   calibrated RI detector sharing the same `dn/dc` (sensitivity = 1); `FALSE`
#'   if concentration is independent of `dn/dc`, e.g., UV or injected-mass
#'   normalization (sensitivity = 2).
#'
#' @return A tibble of class `sec_uncertainty_budget` with one row per source
#'   plus a `"combined"` summary row, giving `source`, `relative_input_sd`,
#'   `sensitivity`, `relative_mw_contribution`, `variance_share_pct`, and
#'   `cancels_in_dispersity`.
#'
#' @family sec-qc
#' @seealso [step_sec_mals()], [step_sec_triple_detection()],
#'   [step_sec_mw_averages()]
#' @export
measure_sec_uncertainty_budget <- function(
  dn_dc_rel_error = 0,
  calibration_constant_rel_error = 0,
  injection_mass_rel_error = 0,
  random_mw_rel_error = 0,
  dn_dc_in_concentration = FALSE
) {
  u_dndc <- .sec_validate_rel_error(dn_dc_rel_error, "dn_dc_rel_error")
  u_cal <- .sec_validate_rel_error(
    calibration_constant_rel_error,
    "calibration_constant_rel_error"
  )
  u_mass <- .sec_validate_rel_error(
    injection_mass_rel_error,
    "injection_mass_rel_error"
  )
  u_rand <- .sec_validate_rel_error(random_mw_rel_error, "random_mw_rel_error")
  s_dndc <- if (isTRUE(dn_dc_in_concentration)) 1 else 2

  sources <- c(
    "dn_dc",
    "calibration_constant",
    "injection_mass",
    "detector_and_angular_noise"
  )
  inputs <- c(u_dndc, u_cal, u_mass, u_rand)
  sens <- c(s_dndc, 1, 1, 1)
  contrib <- inputs * sens
  var_total <- sum(contrib^2)
  shares <- if (var_total > 0) 100 * contrib^2 / var_total else rep(0, 4L)
  cancels <- c(TRUE, TRUE, TRUE, FALSE)

  out <- tibble::tibble(
    source = c(sources, "combined"),
    relative_input_sd = c(inputs, NA_real_),
    sensitivity = c(sens, NA_real_),
    relative_mw_contribution = c(contrib, sqrt(var_total)),
    variance_share_pct = c(shares, if (var_total > 0) 100 else 0),
    cancels_in_dispersity = c(cancels, NA)
  )
  class(out) <- c("sec_uncertainty_budget", class(out))
  out
}
