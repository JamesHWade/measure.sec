# Molar mass, intrinsic viscosity and size at each elution slice from
# concentration, light scattering and viscosity signals. Everything here is in
# g, mL and cm. Slices are treated as uniform in molar mass.

.sec_avogadro <- 6.02214076e23

#' Spread of single readings, including slow noise
#'
#' Point-to-point scatter misses the slow part of filtered detector noise. The
#' signal is never negative, so negative readings show the full spread. Used to
#' judge one slice, whereas `.sec_effective_noise()` describes averages.
#' @noRd
.sec_reading_sd <- function(value) {
  value <- value[is.finite(value)]
  noise <- .sec_noise_sd(value)
  below <- value[value < -1e-9 * max(abs(value), 0)]
  if (length(below) < max(5, 0.02 * length(value))) {
    return(noise)
  }
  # Half of a normal distribution. The median ignores a few deep outliers.
  max(noise, stats::median(abs(below)) / stats::qnorm(0.75))
}

#' Reduced viscosity times concentration from one specific viscosity
#'
#' The Solomon-Ciuta relation removes the first concentration term, assuming a
#' Huggins constant near 1/3. Negative readings keep their sign so that noise
#' still averages out.
#' @noRd
.sec_solomon_ciuta <- function(specific_viscosity) {
  bounded <- pmax(specific_viscosity, -0.5)
  sign(specific_viscosity) *
    sqrt(2 * pmax(bounded - log1p(bounded), 0))
}

#' Running mean over a few readings
#' @noRd
.sec_smooth_readings <- function(value, half) {
  n <- length(value)
  index <- seq_len(n)
  first <- pmax(1L, index - half)
  last <- pmin(n, index + half)
  ok <- is.finite(value)
  total <- c(0, cumsum(ifelse(ok, value, 0)))
  count <- c(0, cumsum(ok))
  (total[last + 1] - total[first]) / (count[last + 1] - count[first])
}

#' Radius of gyration in cm from molar mass and intrinsic viscosity (mL/g)
#'
#' Flory-Fox relation with the Ptitsyn-Eizner correction for chain expansion.
#' @noRd
.sec_flory_fox_rg <- function(mw, iv, mh_a, flory_constant) {
  epsilon <- (2 * mh_a - 1) / 3
  phi <- flory_constant * (1 - 2.63 * epsilon + 2.86 * epsilon^2)
  (iv * mw / phi)^(1 / 3) / sqrt(6)
}

#' Debye scattering function of a random coil
#' @noRd
.sec_form_factor <- function(rg, angle, solvent_ri, wavelength_cm) {
  q <- 4 * pi * solvent_ri / wavelength_cm * sin(angle * pi / 360)
  x <- (q * rg)^2
  # The closed form loses precision for small particles.
  ifelse(x < 1e-3, 1 - x / 3 + x^2 / 12, 2 * (exp(-x) - 1 + x) / x^2)
}

#' Log-derivative d(log P) / d(log M) of the Debye form factor at fixed IV
#'
#' Since Rg ~ (iv * M)^(1/3) and x = (q * Rg)^2 ~ M^(2/3),
#' d(log P) / d(log M) = (2 / 3) * (x * P'(x) / P(x)), strictly in (-2/3, 0].
#' @noRd
.sec_form_factor_dlog_dlog_mw <- function(
  rg,
  angle,
  solvent_ri,
  wavelength_cm
) {
  q <- 4 * pi * solvent_ri / wavelength_cm * sin(angle * pi / 360)
  x <- (q * rg)^2
  out <- rep(0, length(x))
  ok <- is.finite(x) & x > 0
  if (!any(ok)) {
    return(out)
  }
  xo <- x[ok]
  small <- xo < 1e-3
  dlog_dx <- numeric(length(xo))
  if (any(small)) {
    xs <- xo[small]
    p_s <- 1 - xs / 3 + xs^2 / 12
    dp_s <- -1 / 3 + xs / 6 - xs^2 / 20
    dlog_dx[small] <- xs * dp_s / p_s
  }
  if (!all(small)) {
    xl <- xo[!small]
    ex <- exp(-xl)
    dlog_dx[!small] <- xl * (1 - ex) / (ex - 1 + xl) - 2
  }
  out[ok] <- (2 / 3) * dlog_dx
  out
}

#' Solve molar mass at each slice from one or more angles
#'
#' Finds the M that best explains all scattering readings, given that particles
#' of that M and viscosity scatter less at wide angles. The estimate is linear
#' in the readings for a given size, so noise averages out over a peak. The
#' size correction is itself uncertain; `form_error` is its relative error, and
#' it moves weight towards the low angle as particles grow.
#' @noRd
.sec_solve_molar_mass <- function(
  rayleigh,
  angle,
  noise,
  concentration,
  optical_constant,
  iv = NULL,
  second_virial = 0,
  solvent_ri,
  wavelength_cm,
  mh_a = 0.7,
  flory_constant = 2.55e23,
  form_error = 0.2,
  reference = NULL
) {
  kc <- optical_constant * concentration
  # K c / R = 1 / (M P) + 2 A2 c, so remove the concentration term first.
  excess <- lapply(rayleigh, function(r) {
    r / (1 - 2 * second_virial * r / optical_constant)
  })
  scale <- max(vapply(rayleigh, function(r) max(r, 0, na.rm = TRUE), 0))
  # Without noise every angle counts equally.
  noise <- pmax(noise, 1e-6 * scale)
  form <- lapply(rayleigh, function(r) rep(1, length(r)))
  size <- rep(NA_real_, length(concentration))
  # Weights use a smooth estimate of the signal, so that noise in a reading
  # does not decide its own weight.
  expected <- reference %||% excess[[1L]]

  combine <- function(form) {
    top <- 0
    bottom <- 0
    for (j in seq_along(excess)) {
      model_error <- form_error * (1 - form[[j]]) * abs(expected)
      weight <- 1 / (noise[j]^2 + model_error^2)
      top <- top + weight * form[[j]] * excess[[j]]
      bottom <- bottom + weight * form[[j]]^2
    }
    top / bottom
  }

  signal <- combine(form)
  if (!is.null(iv)) {
    for (iteration in seq_len(200L)) {
      previous <- signal
      mw <- signal / kc
      usable <- is.finite(mw) & mw > 0 & is.finite(iv) & iv > 0
      size <- rep(NA_real_, length(mw))
      size[usable] <- .sec_flory_fox_rg(
        mw[usable],
        iv[usable],
        mh_a,
        flory_constant
      )
      form <- lapply(angle, function(a) {
        p <- .sec_form_factor(size, a, solvent_ri, wavelength_cm)
        ifelse(is.finite(p), p, 1)
      })
      signal <- combine(form)
      change <- abs(signal - previous) > 1e-8 * abs(signal)
      if (!any(change, na.rm = TRUE)) {
        break
      }
    }
  }
  list(
    signal = signal,
    mw = signal / kc,
    form = form,
    # Scattering at zero angle when the size of each slice is known.
    signal_for = function(size) {
      combine(lapply(angle, function(a) {
        p <- .sec_form_factor(size, a, solvent_ri, wavelength_cm)
        ifelse(is.finite(p), p, 1)
      }))
    }
  )
}

#' Fill slices that noise makes unusable
#'
#' Trusted slices are kept. Gaps between them are interpolated, and both ends
#' follow a weighted straight line of log(value) against elution, which is the
#' usual behaviour of a column. A line fitted over a narrow, noisy peak has an
#' uncertain slope, so an end may not pass `reach` times the outermost trusted
#' values.
#' @noRd
.sec_fill_curve <- function(
  location,
  value,
  error,
  trusted,
  support,
  reach = 3
) {
  filled <- rep(NA_real_, length(value))
  filled[trusted] <- value[trusted]
  if (sum(trusted) < 5) {
    return(list(value = filled, filled = rep(FALSE, length(value))))
  }
  x <- location[trusted]
  y <- log(value[trusted])
  weight <- 1 / pmax(error[trusted], 0.01)^2
  centre <- stats::weighted.mean(x, weight)
  spread <- sum(weight * (x - centre)^2)
  mean_y <- stats::weighted.mean(y, weight)
  slope <- sum(weight * (x - centre) * (y - mean_y)) / spread

  missing <- support & !trusted
  ends <- range(x)
  inside <- missing & location > ends[1] & location < ends[2]
  outside <- missing & !inside
  # Limits come from the line, not from single noisy slices.
  limits <- range(mean_y + slope * (ends - centre)) + c(-1, 1) * log(reach)
  line <- mean_y + slope * (location[outside] - centre)
  filled[outside] <- exp(pmin(pmax(line, limits[1]), limits[2]))
  eff_location <- location
  if (any(outside)) {
    lo_end <- if (slope >= 0) ends[1] else ends[2]
    hi_end <- if (slope >= 0) ends[2] else ends[1]
    out_idx <- which(outside)
    eff_location[out_idx[line < limits[1]]] <- lo_end
    eff_location[out_idx[line > limits[2]]] <- hi_end
  }
  if (any(inside)) {
    filled[inside] <- exp(stats::approx(x, y, location[inside])$y)
  }
  fill_weight <- rep(0, length(value))
  fill_weight[trusted] <- weight
  list(
    value = filled,
    filled = missing,
    trusted = trusted,
    fill_weight = fill_weight,
    eff_location = eff_location
  )
}

#' Keep trusted slices only in runs that hold a real share of the mass
#'
#' Noise far from the peak can look trustworthy for a few readings.
#' @noRd
.sec_main_runs <- function(trusted, mass, share = 0.02) {
  runs <- rle(trusted)
  end <- cumsum(runs$lengths)
  start <- end - runs$lengths + 1L
  held <- mapply(
    function(from, to, keep) {
      if (keep) sum(pmax(mass[from:to], 0), na.rm = TRUE) else 0
    },
    start,
    end,
    runs$values
  )
  rep(runs$values & held >= share * sum(held), runs$lengths)
}

#' Molar mass, viscosity and size curves for one injection
#'
#' @param rayleigh Named list of calibrated excess Rayleigh ratios, 1/cm.
#' @param angle Scattering angle of each, in degrees.
#' @param specific_viscosity Specific viscosity, or `NULL` when there is no
#'   viscometer; particles are then taken to be small.
#' @noRd
.sec_scattering_slices <- function(
  location,
  concentration,
  rayleigh,
  angle,
  optical_constant,
  specific_viscosity = NULL,
  window = NULL,
  excluded = NULL,
  second_virial = 0,
  solvent_ri,
  wavelength_cm,
  mh_a = 0.7,
  flory_constant = 2.55e23,
  single_point = TRUE,
  min_signal = 0.01,
  max_error = 0.1,
  tails = "fit"
) {
  n <- length(location)
  empty <- rep(NA_real_, n)
  kept <- .sec_outside_regions(location, excluded)
  finite <- is.finite(concentration) & kept
  for (r in rayleigh) {
    finite <- finite & is.finite(r)
  }

  if (is.null(window)) {
    span <- .sec_signal_span(
      location,
      concentration,
      excluded = excluded
    )
    window <- if (is.null(span)) c(Inf, -Inf) else c(span$start, span$end)
  }
  # One reading beyond each limit lets the averages interpolate at the limit.
  within <- location >= window[1] & location <= window[2]
  ordered <- order(location)
  inside <- which(within[ordered])
  if (length(inside) > 0) {
    reach <- seq(max(1L, min(inside) - 1L), min(n, max(inside) + 1L))
    within[ordered[reach]] <- TRUE
  }
  # A weak reading can follow the trend. A slice without a reading stays missing.
  support <- within & kept & finite

  half <- max(1L, floor(n * 0.004))
  smooth <- function(x) .sec_smooth_readings(ifelse(kept, x, NA), half)
  noise_c <- .sec_reading_sd(concentration[kept])
  noise_r <- vapply(rayleigh, function(r) .sec_reading_sd(r[kept]), 0)
  noise_r_avg <- vapply(rayleigh, function(r) .sec_effective_noise(r[kept]), 0)
  smooth_c <- smooth(concentration)
  smooth_r <- lapply(rayleigh, smooth)

  enough <- function(x) {
    x > min_signal * max(x[support & is.finite(x)], 0) & is.finite(x)
  }
  error_c <- noise_c / smooth_c
  base <- support & finite & enough(smooth_c) & concentration > 0

  iv <- NULL
  iv_curve <- NULL
  iv_trusted <- rep(FALSE, n)
  noise_sp <- 0
  noise_sp_avg <- 0
  smooth_sp <- NULL
  if (!is.null(specific_viscosity)) {
    sp <- specific_viscosity
    reduced <- if (single_point) {
      .sec_solomon_ciuta(sp)
    } else {
      sp
    }
    noise_sp <- .sec_reading_sd(sp[kept])
    noise_sp_avg <- .sec_effective_noise(sp[kept])
    smooth_sp <- smooth(sp)
    raw_iv <- reduced / concentration
    error_iv <- sqrt(
      error_c^2 + (noise_sp / smooth_sp)^2
    )
    iv_trusted <- base &
      is.finite(raw_iv) &
      raw_iv > 0 &
      enough(smooth_sp) &
      error_iv < max_error
    iv_trusted <- .sec_main_runs(iv_trusted, concentration)
    iv_curve <- .sec_fill_curve(
      location,
      raw_iv,
      error_iv,
      iv_trusted,
      support
    )
    iv <- iv_curve$value
  }

  precision <- sqrt(Reduce(
    `+`,
    Map(function(r, s) (pmax(r, 0) / max(s, 1e-300))^2, smooth_r, noise_r)
  ))
  error_mw <- sqrt(error_c^2 + 1 / precision^2)
  strong <- Reduce(`|`, lapply(smooth_r, enough))

  solved <- .sec_solve_molar_mass(
    rayleigh,
    angle,
    noise_r,
    concentration,
    optical_constant,
    iv = iv,
    second_virial = second_virial,
    solvent_ri = solvent_ri,
    wavelength_cm = wavelength_cm,
    mh_a = mh_a,
    flory_constant = flory_constant,
    reference = smooth_r[[which.min(angle)]]
  )
  mw_trusted <- base &
    strong &
    is.finite(solved$mw) &
    solved$mw > 0 &
    error_mw < max_error
  if (!is.null(iv)) {
    # Without a size the wide angle cannot be corrected.
    mw_trusted <- mw_trusted & is.finite(iv)
  }
  mw_trusted <- .sec_main_runs(mw_trusted, concentration)
  mw_curve <- .sec_fill_curve(
    location,
    solved$mw,
    error_mw,
    mw_trusted,
    support
  )
  mw <- mw_curve$value

  rg <- rh <- empty
  signal <- solved$signal
  if (!is.null(iv)) {
    known <- is.finite(mw) & is.finite(iv)
    rg[known] <- .sec_flory_fox_rg(mw[known], iv[known], mh_a, flory_constant)
    # Radius of the sphere with the same viscosity increment (Einstein, 2.5).
    rh[known] <- (3 * iv[known] * mw[known] / (10 * pi * .sec_avogadro))^(1 / 3)
    # In weak slices the size comes from the trend and not from noise.
    signal <- solved$signal_for(rg)
    signal[!known] <- NA_real_
  }

  # Ratios of areas need no slice to be trusted and no tail to be filled.
  width <- rep(0, n)
  width[ordered] <- .sec_segment_widths(location[ordered])
  used <- kept &
    finite &
    location >= window[1] &
    location <= window[2]
  mass <- sum(concentration[used] * width[used])
  area_mw <- if (any(mw_trusted)) {
    sum(signal[used] * width[used], na.rm = TRUE) / optical_constant / mass
  } else {
    NA_real_
  }
  positive <- pmax(concentration, 0) * width
  share <- function(mask) {
    sum(positive[used & mask]) / sum(positive[used])
  }

  # Molecular weight from each angle alone, over the slices measured well. The
  # size of each slice is the one found above, so any difference comes from the
  # detectors and not from the correction for size.
  by_angle <- NULL
  if (length(rayleigh) > 1L && !is.null(iv) && any(mw_trusted)) {
    seen <- used & mw_trusted & is.finite(rg)
    seen_mass <- sum(concentration[seen] * width[seen])
    by_angle <- vapply(
      seq_along(rayleigh),
      function(j) {
        r <- rayleigh[[j]][seen]
        r <- r / (1 - 2 * second_virial * r / optical_constant)
        p <- .sec_form_factor(rg[seen], angle[[j]], solvent_ri, wavelength_cm)
        sum(r / p * width[seen]) / optical_constant / seen_mass
      },
      0
    )
    names(by_angle) <- names(rayleigh)
  }

  trusted_at <- location[mw_trusted]
  # Areas and sizes above use the trend either way. This only hides it.
  shown <- if (identical(tails, "fit")) rep(TRUE, n) else mw_trusted
  hide <- function(x) ifelse(shown, x, NA_real_)

  # Propagate per-angle detector noise, virial amplification gamma_j =
  # 1 / (1 - 2 * A2 * R_j / K), and iterative size-correction feedback
  # 1 / (1 + d(log P) / d(log M)) through the weighted solver.
  scale_r <- max(vapply(rayleigh, function(r) max(r, 0, na.rm = TRUE), 0))
  noise_eff <- pmax(noise_r, 1e-6 * scale_r)
  expected_ref <- smooth_r[[which.min(angle)]]
  sum_wp2 <- rep(0, n)
  sum_wpe <- rep(0, n)
  sum_wp2_gamma <- rep(0, n)
  sum_wp2_beta <- rep(0, n)
  var_num <- rep(0, n)
  det_names <- names(rayleigh)
  if (is.null(det_names)) {
    det_names <- paste0("ls_", seq_along(rayleigh))
  }
  wp2_gamma_mat <- matrix(
    0,
    nrow = n,
    ncol = length(rayleigh),
    dimnames = list(NULL, det_names)
  )
  for (j in seq_along(rayleigh)) {
    p_j <- solved$form[[j]]
    r_sm_j <- pmax(smooth_r[[j]], 0)
    denom_j <- 1 - 2 * second_virial * r_sm_j / optical_constant
    gamma_j <- if (second_virial != 0) {
      ifelse(is.finite(denom_j) & denom_j > 0, 1 / denom_j, 1)
    } else {
      rep(1, n)
    }
    excess_sm_j <- r_sm_j * gamma_j
    model_err_j <- 0.2 * (1 - p_j) * abs(expected_ref)
    w_j <- 1 / (noise_eff[j]^2 + model_err_j^2)
    beta_j <- if (!is.null(iv)) {
      .sec_form_factor_dlog_dlog_mw(rg, angle[j], solvent_ri, wavelength_cm)
    } else {
      rep(0, n)
    }
    wp2 <- w_j * p_j^2
    sum_wp2 <- sum_wp2 + wp2
    sum_wpe <- sum_wpe + w_j * p_j * excess_sm_j
    sum_wp2_gamma <- sum_wp2_gamma + wp2 * gamma_j
    sum_wp2_beta <- sum_wp2_beta + wp2 * beta_j
    wp2_gamma_mat[, j] <- wp2 * gamma_j
    var_num <- var_num + (w_j * p_j * gamma_j^2 * noise_r_avg[j])^2
  }
  valid_w <- is.finite(sum_wp2) & sum_wp2 > 0
  virial_gamma <- ifelse(
    mw_trusted & valid_w & is.finite(sum_wp2_gamma / sum_wp2),
    sum_wp2_gamma / sum_wp2,
    1
  )
  detector_gamma <- matrix(
    1 / length(rayleigh),
    nrow = n,
    ncol = length(rayleigh),
    dimnames = list(NULL, det_names)
  )
  good_det <- mw_trusted & valid_w
  if (any(good_det)) {
    det_share <- wp2_gamma_mat[good_det, , drop = FALSE] / sum_wp2[good_det]
    ok_row <- apply(det_share, 1L, function(row) all(is.finite(row)))
    if (any(ok_row)) {
      detector_gamma[which(good_det)[ok_row], ] <- det_share[
        ok_row,
        ,
        drop = FALSE
      ]
    }
  }
  size_beta <- ifelse(
    mw_trusted & valid_w & is.finite(sum_wp2_beta / sum_wp2),
    sum_wp2_beta / sum_wp2,
    0
  )
  size_amp <- 1 / pmax(1 + size_beta, 1e-6)
  signal_sm <- ifelse(valid_w, sum_wpe / sum_wp2, NA_real_)
  rel_se_r <- ifelse(
    valid_w & is.finite(signal_sm) & signal_sm > 0,
    size_amp * sqrt(var_num) / (sum_wp2 * signal_sm),
    NA_real_
  )
  scatter_rel_se <- ifelse(
    mw_trusted & is.finite(rel_se_r) & rel_se_r >= 0,
    rel_se_r,
    NA_real_
  )
  visc_rel_se <- if (
    !is.null(iv) && is.finite(noise_sp_avg) && noise_sp_avg > 0
  ) {
    sp_pos <- pmax(smooth_sp, 0)
    dlog_dsp <- if (single_point) {
      red_sm <- .sec_solomon_ciuta(sp_pos)
      ifelse(
        is.finite(sp_pos) & sp_pos > 0 & is.finite(red_sm) & red_sm > 0,
        sp_pos / ((1 + sp_pos) * red_sm^2),
        NA_real_
      )
    } else {
      ifelse(is.finite(sp_pos) & sp_pos > 0, 1 / sp_pos, NA_real_)
    }
    ifelse(
      iv_trusted & is.finite(dlog_dsp) & dlog_dsp >= 0,
      noise_sp_avg * dlog_dsp,
      0
    )
  } else {
    rep(0, n)
  }
  visc_cal_phi <- if (!is.null(iv) && isTRUE(single_point)) {
    u_val <- pmax(sp, 0)
    red_val <- .sec_solomon_ciuta(u_val)
    phi_raw <- ifelse(
      is.finite(u_val) & u_val > 1e-8 & is.finite(red_val) & red_val > 0,
      u_val^2 / ((1 + u_val) * red_val^2),
      1
    )
    ifelse(is.finite(phi_raw) & phi_raw > 0, phi_raw, 1)
  } else {
    rep(1, n)
  }
  iv_tail_info <- if (!is.null(iv_curve)) {
    list(
      trusted = iv_trusted,
      filled = iv_curve$filled,
      fill_weight = iv_curve$fill_weight,
      eff_location = iv_curve$eff_location
    )
  } else {
    NULL
  }

  list(
    mw = hide(mw),
    iv = if (is.null(iv)) empty else ifelse(is.finite(sp), iv, NA_real_),
    rg = hide(rg) * 1e7,
    rh = hide(rh) * 1e7,
    scatter_rel_se = scatter_rel_se,
    visc_rel_se = visc_rel_se,
    visc_cal_phi = visc_cal_phi,
    virial_gamma = virial_gamma,
    detector_gamma = detector_gamma,
    size_beta = size_beta,
    tail_info = list(
      trusted = mw_trusted,
      filled = mw_curve$filled,
      fill_weight = mw_curve$fill_weight,
      eff_location = mw_curve$eff_location
    ),
    iv_tail_info = iv_tail_info,
    summary = tibble::tibble(
      mw_area = area_mw,
      mz_area = sum((signal * mw * width)[used & is.finite(mw)]) /
        sum((signal * width)[used & is.finite(mw)]),
      iv_area = if (is.null(iv)) {
        NA_real_
      } else {
        # Weak viscometer readings may be blanked; compare like with like.
        read <- used & is.finite(reduced)
        sum(reduced[read] * width[read]) /
          sum(concentration[read] * width[read])
      },
      mw_by_angle = list(by_angle),
      form_factor_min = if (any(mw_trusted)) {
        min(vapply(solved$form, function(p) min(p[mw_trusted]), 0))
      } else {
        NA_real_
      },
      measured_start = if (any(mw_trusted)) min(trusted_at) else NA_real_,
      measured_end = if (any(mw_trusted)) max(trusted_at) else NA_real_,
      extrapolated_mass = share(mw_curve$filled),
      extrapolated_iv = if (is.null(iv)) NA_real_ else share(iv_curve$filled)
    )
  )
}

#' Molecular weight curves from one angle, without a size correction
#'
#' Shared by the LALS, RALS and MALS steps.
#' @noRd
.sec_single_angle_curves <- function(
  new_data,
  scattering_col,
  concentration_col,
  concentration_unit,
  optical_constants,
  calibration_constant,
  angle,
  min_signal,
  tails,
  detector,
  second_virial = 0
) {
  results <- lapply(seq_len(nrow(new_data)), function(i) {
    scattering <- new_data[[scattering_col]][[i]]
    concentration <- new_data[[concentration_col]][[i]]
    .sec_assert_aligned_curves(scattering, concentration, detector)
    metadata <- .sec_row_integration_metadata(new_data, i)
    .sec_scattering_slices(
      location = concentration$location,
      concentration = .sec_concentration_g_per_ml(
        concentration$value,
        concentration_unit
      ),
      rayleigh = list(scattering$value * calibration_constant),
      angle = angle,
      optical_constant = optical_constants[[i]],
      window = metadata$integration_range,
      excluded = metadata$excluded_regions,
      second_virial = second_virial,
      solvent_ri = 1,
      wavelength_cm = 1,
      min_signal = min_signal,
      tails = tails
    )
  })
  .sec_warn_tails(lapply(results, `[[`, "summary"))
  out <- new_measure_list(lapply(seq_along(results), function(i) {
    new_measure_tbl(
      location = new_data[[concentration_col]][[i]]$location,
      value = results[[i]]$mw
    )
  }))
  attr(out, "sec_slice_rel_se") <- lapply(results, `[[`, "scatter_rel_se")
  attr(out, "sec_virial_gamma") <- lapply(results, `[[`, "virial_gamma")
  attr(out, "sec_tail_info") <- lapply(results, `[[`, "tail_info")
  out
}
