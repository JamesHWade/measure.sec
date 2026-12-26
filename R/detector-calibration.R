# Constants, delays and broadening of a multi-detector system from one narrow
# standard.

#' Calibrate SEC detectors with a narrow standard
#'
#' @description
#' Derives what triple detection needs to know about an instrument from one
#' injection of a well-characterized narrow standard: the response constant of
#' each detector, the volume between detectors, and how much more one detector
#' broadens a peak than another.
#'
#' @param data One row of baked data holding baseline-corrected curves on a
#'   shared elution axis. Delays must not have been corrected yet.
#' @param ri_col Name of the refractive index column, which is the reference
#'   for delays and broadening.
#' @param scattering_cols Named character vector of light scattering columns.
#'   The names must match `angles`, for example `c(rals = "rals_mv")`.
#' @param visc_col Name of the specific viscosity column from
#'   [step_sec_viscometer()] with its default constant, or `NULL`.
#' @param injection_mass Injected mass of the standard in mg. All of it is taken
#'   to elute inside `window`.
#' @param mw Weight-average molecular weight of the standard in g/mol.
#' @param intrinsic_visc Intrinsic viscosity of the standard in dL/g, at the
#'   temperature and in the solvent of the run. Needed with `visc_col`. It also
#'   sets the size used to correct scattering at wide angles.
#' @param dn_dc Refractive index increment of the standard in mL/g.
#' @param dispersity Mw/Mn of the standard.
#' @param log_mw_slope Slope of the column calibration as the fall in
#'   log10(MW) per mL, a positive number. Scattering weights the heavy side of
#'   even a narrow standard, so its peak comes early. With the slope that shift
#'   is not mistaken for a delay.
#' @param angles Named detection angles in degrees.
#' @param laser_wavelength Laser wavelength in nm.
#' @param solvent_ri Refractive index of the solvent.
#' @param second_virial Second virial coefficient of the standard in
#'   mol mL/g^2.
#' @param mh_a Mark-Houwink exponent of the standard, used for its size.
#' @param flory_constant Flory constant, see [step_sec_triple_detection()].
#' @param window Elution limits of the standard peak. Found automatically when
#'   `NULL`. Leave out solvent peaks.
#' @param standard_mw_rel_error Optional relative standard uncertainty of the
#'   standard's certified `mw` (default `0`).
#' @param standard_mass_rel_error Optional relative standard uncertainty of the
#'   standard's `injection_mass` (default `0`). Cancels in the ratio of
#'   scattering to RI constants when `second_virial = 0`, and otherwise
#'   propagates through the nonlinear virial correction.
#' @param standard_dn_dc_rel_error Optional relative standard uncertainty of the
#'   standard's `dn_dc` (default `0`).
#' @param standard_iv_rel_error Optional relative standard uncertainty of the
#'   standard's `intrinsic_visc` (default `0`).
#' @param elution_units,flow_rate Units of the elution axis and the flow rate in
#'   mL/min, as in [step_sec_detector_delay()].
#'
#' @return An object of class `sec_detector_calibration`, a list with:
#' - `constants`: named vector. `ri` is the `instrument_constant` of
#'   [step_sec_ri()]. Give the whole vector to [step_sec_triple_detection()] as
#'   `calibration_constants`; it uses the scattering constants and
#'   `viscometer`.
#' - `delay_volumes`: named by column, for [step_sec_detector_delay()].
#' - `broadening`: named by column, for [step_sec_detector_broadening()].
#' - `fit`: a tibble with the difference left between each detector and the
#'   reference after matching, as a fraction of the peak height.
#'
#' @details
#' A straight ratio of peak positions is not a delay. In a sample with
#' dispersity \eqn{D} on a column with slope \eqn{b} in ln(M) per mL, the
#' scattering peak leads the concentration peak by \eqn{\ln(D)/b} even when the
#' cells share one volume, and the viscosity peak by \eqn{a\ln(D)/b}. For a
#' dispersity of 1.03 and a slope of 0.55 decades per mL that is 0.023 mL.
#'
#' Verify the result with a second standard, preferably a broad one. Its
#' molecular weight should not depend on the standard used here.
#'
#' @family sec-calibration
#' @seealso [step_sec_triple_detection()]
#' @export
measure_sec_detector_calibration <- function(
  data,
  ri_col = "ri",
  scattering_cols = c(rals = "rals"),
  visc_col = NULL,
  injection_mass,
  mw,
  dn_dc,
  intrinsic_visc = NULL,
  dispersity = 1,
  log_mw_slope = NULL,
  angles = c(rals = 90, lals = 7),
  laser_wavelength = 670,
  solvent_ri = 1.405,
  second_virial = 0,
  mh_a = 0.7,
  flory_constant = 2.55e23,
  window = NULL,
  elution_units = "mL",
  flow_rate = NULL,
  standard_mw_rel_error = 0,
  standard_mass_rel_error = 0,
  standard_dn_dc_rel_error = 0,
  standard_iv_rel_error = 0
) {
  if (!is.data.frame(data) || nrow(data) != 1L) {
    cli::cli_abort("{.arg data} must be a data frame with one row.")
  }
  for (arg in c("injection_mass", "mw", "laser_wavelength", "solvent_ri")) {
    .sec_validate_positive_scalar(get(arg), arg)
  }
  .sec_validate_positive_scalar(flory_constant, "flory_constant")
  .sec_validate_nonzero_scalar(dn_dc, "dn_dc")
  .sec_validate_positive_scalar(dispersity, "dispersity")
  if (dispersity < 1) {
    cli::cli_abort("{.arg dispersity} cannot be below 1.")
  }
  if (!is.null(intrinsic_visc)) {
    .sec_validate_positive_scalar(intrinsic_visc, "intrinsic_visc")
  }
  if (!is.null(visc_col) && is.null(intrinsic_visc)) {
    cli::cli_abort("{.arg intrinsic_visc} is needed to calibrate a viscometer.")
  }
  if (!is.null(log_mw_slope)) {
    .sec_validate_positive_scalar(log_mw_slope, "log_mw_slope")
  } else if (dispersity > 1) {
    cli::cli_warn(c(
      "Without {.arg log_mw_slope} the delays include a shift caused by the dispersity of the standard.",
      "i" = "Give the slope of the column calibration in decades of molecular weight per mL."
    ))
  }
  .sec_validate_angles(scattering_cols, angles)
  columns <- c(ri_col, scattering_cols, visc_col)
  absent <- setdiff(columns, find_measure_cols(data))
  if (length(absent) > 0) {
    cli::cli_abort(
      "Measure column{?s} {.val {absent}} not found in {.arg data}."
    )
  }

  curves <- lapply(stats::setNames(columns, columns), function(col) {
    data[[col]][[1]]
  })
  reference <- curves[[ri_col]]
  for (col in columns[-1]) {
    .sec_assert_aligned_curves(curves[[col]], reference, col)
  }
  order <- order(reference$location)
  volume <- reference$location[order] *
    .sec_elution_volume_factor(elution_units, flow_rate)
  signals <- lapply(columns, function(col) {
    .sec_blank_to_zero(curves[[col]]$value[order], col)
  })
  names(signals) <- columns

  if (is.null(window)) {
    span <- .sec_signal_span(reference$location, reference$value)
    if (is.null(span)) {
      cli::cli_abort("No peak rises above the noise in {.val {ri_col}}.")
    }
    window <- c(span$start, span$end)
  } else {
    window <- .sec_validate_integration_range(window)
  }
  limits <- window * .sec_elution_volume_factor(elution_units, flow_rate)

  shift <- function(power) {
    if (is.null(log_mw_slope)) {
      return(0)
    }
    power * log(dispersity) / (log(10) * log_mw_slope)
  }
  powers <- c(
    stats::setNames(rep(1, length(scattering_cols)), scattering_cols),
    if (!is.null(visc_col)) stats::setNames(mh_a, visc_col)
  )
  matches <- lapply(names(powers), function(col) {
    .sec_match_detectors(volume, signals[[ri_col]], signals[[col]], limits)
  })
  names(matches) <- names(powers)
  delays <- vapply(matches, `[[`, 0, "delay")
  raw_delays <- delays
  delays <- delays + vapply(powers, shift, 0)
  broadening <- vapply(matches, `[[`, 0, "broadening")

  width <- .sec_segment_widths(volume)
  area <- function(value, delay = 0) {
    used <- volume >= limits[1] + delay & volume <= limits[2] + delay
    sum(value[used] * width[used])
  }
  mass <- injection_mass / 1000
  ri_area <- area(signals[[ri_col]])
  if (ri_area * sign(dn_dc) <= 0) {
    cli::cli_abort(
      "The sign of the {.val {ri_col}} peak does not agree with {.arg dn_dc}."
    )
  }
  constants <- c(ri = mass * dn_dc / ri_area)

  # The matched peak shapes give the ratio between two detectors with much less
  # noise than two areas do. An error in the refractive index area then moves
  # both detectors together and cancels in the molecular weight.
  target_area <- function(col, correct) {
    factor <- area(correct(signals[[col]]), raw_delays[[col]]) /
      area(signals[[col]], raw_delays[[col]])
    ri_area * matches[[col]]$ratio * factor
  }

  optical <- .optical_constant(dn_dc, solvent_ri, laser_wavelength)
  size <- if (is.null(intrinsic_visc)) {
    0
  } else {
    .sec_flory_fox_rg(mw, intrinsic_visc * 100, mh_a, flory_constant)
  }
  virial_psi <- stats::setNames(
    rep(0, length(scattering_cols)),
    names(scattering_cols)
  )
  size_beta_std <- stats::setNames(
    rep(0, length(scattering_cols)),
    names(scattering_cols)
  )
  for (name in names(scattering_cols)) {
    col <- scattering_cols[[name]]
    form <- .sec_form_factor(
      size,
      angles[[name]],
      solvent_ri,
      laser_wavelength * 1e-7
    )
    expected <- optical * mass * mw * form
    constant <- expected / target_area(col, identity)
    for (i in seq_len(20L)) {
      linear <- function(signal) {
        signal / (1 - 2 * second_virial * constant * signal / optical)
      }
      constant <- expected / target_area(col, linear)
    }
    constants[name] <- constant

    # Log-derivative psi = d(log I)/d(log(k/K)) of the virial-corrected
    # scattering area integral I = sum(w * s / (1 - 2 * A2 * k * s / K)).
    if (second_virial != 0 && is.finite(constant) && constant > 0) {
      used_sig <- volume >= limits[1] + raw_delays[[col]] &
        volume <= limits[2] + raw_delays[[col]]
      sig <- signals[[col]][used_sig]
      w_sig <- width[used_sig]
      g_sig <- 1 / (1 - 2 * second_virial * constant * sig / optical)
      denom_psi <- sum(sig * g_sig * w_sig)
      if (is.finite(denom_psi) && denom_psi != 0) {
        psi_val <- sum(sig * g_sig * (g_sig - 1) * w_sig) / denom_psi
        if (is.finite(psi_val) && (1 + psi_val) > 0) {
          virial_psi[name] <- psi_val
        }
      }
    }
    if (size > 0) {
      size_beta_std[name] <- .sec_form_factor_dlog_dlog_mw(
        size,
        angles[[name]],
        solvent_ri,
        laser_wavelength * 1e-7
      )
    }
  }
  visc_phi <- 1
  if (!is.null(visc_col)) {
    expected <- intrinsic_visc * 100 * mass
    constant <- expected / target_area(visc_col, identity)
    for (i in seq_len(20L)) {
      reduced <- function(signal) {
        .sec_solomon_ciuta(constant * signal) / constant
      }
      constant <- expected / target_area(visc_col, reduced)
    }
    constants["viscometer"] <- constant
    if (is.finite(constant) && constant > 0) {
      used_v <- volume >= limits[1] + raw_delays[[visc_col]] &
        volume <= limits[2] + raw_delays[[visc_col]]
      u_v <- constant * signals[[visc_col]][used_v]
      w_v <- width[used_v]
      f_v <- .sec_solomon_ciuta(u_v)
      ok_v <- is.finite(u_v) & is.finite(f_v) & abs(f_v) > 0 & (1 + u_v) > 0
      denom_v <- sum(f_v[ok_v] * w_v[ok_v])
      if (is.finite(denom_v) && denom_v != 0) {
        phi_val <- sum(
          u_v[ok_v]^2 / ((1 + u_v[ok_v]) * f_v[ok_v]) * w_v[ok_v]
        ) /
          denom_v
        if (is.finite(phi_val) && phi_val > 0) {
          visc_phi <- phi_val
        }
      }
    }
  }
  if (!all(is.finite(constants)) || any(constants[-1] <= 0)) {
    bad <- names(constants)[!is.finite(constants) | constants <= 0]
    cli::cli_abort(
      "The {.val {bad}} signal has no positive peak to calibrate against."
    )
  }

  fit <- tibble::tibble(
    detector = names(powers),
    delay_volume = unname(delays),
    broadening = unname(broadening),
    misfit = unname(vapply(matches, `[[`, 0, "misfit"))
  )
  poor <- fit$detector[fit$misfit > 0.05]
  if (length(poor) > 0) {
    cli::cli_warn(c(
      "The {.val {poor}} peak differs in shape from {.val {ri_col}} by more than 5% of its height.",
      "i" = "Use a narrower standard, a tighter {.arg window} or a better baseline."
    ))
  }
  .sec_validate_rel_error(standard_mw_rel_error, "standard_mw_rel_error")
  .sec_validate_rel_error(standard_mass_rel_error, "standard_mass_rel_error")
  .sec_validate_rel_error(standard_dn_dc_rel_error, "standard_dn_dc_rel_error")
  .sec_validate_rel_error(standard_iv_rel_error, "standard_iv_rel_error")

  # Propagate standard certificate & preparation errors through the exact
  # implicit calibration equations:
  #   ln(k_RI) = ln(m) + ln(dn/dc) - ln(A_RI)
  #   ln(k_LS) + ln(I(k_LS/K)) = 2*ln(dn/dc) + ln(m) + ln(Mw) + ln(P(Mw, iv))
  # Differentiating with psi = d(ln I)/d(ln(k/K)) and beta = d(ln P)/d(ln M):
  #   d(ln k_LS) = 2*d(ln dn/dc) + (1/(1+psi))*d(ln m)
  #                + ((1+beta)/(1+psi))*d(ln Mw) + (beta/(1+psi))*d(ln iv)
  #   d(ln(k_LS/k_RI)) = d(ln dn/dc) - (psi/(1+psi))*d(ln m)
  #                      + ((1+beta)/(1+psi))*d(ln Mw) + (beta/(1+psi))*d(ln iv)
  sens_mw <- (1 + size_beta_std) / (1 + virial_psi)
  sens_iv <- size_beta_std / (1 + virial_psi)
  sens_mass_ls <- 1 / (1 + virial_psi)
  sens_mass_ratio <- -virial_psi / (1 + virial_psi)
  ls_rel_by_detector <- sqrt(
    (sens_mw * standard_mw_rel_error)^2 +
      (sens_mass_ls * standard_mass_rel_error)^2 +
      (2 * standard_dn_dc_rel_error)^2 +
      (sens_iv * standard_iv_rel_error)^2
  )
  ls_over_ri_by_detector <- sqrt(
    (sens_mw * standard_mw_rel_error)^2 +
      (sens_mass_ratio * standard_mass_rel_error)^2 +
      standard_dn_dc_rel_error^2 +
      (sens_iv * standard_iv_rel_error)^2
  )

  sens_visc <- 1 / visc_phi
  idx_primary <- which.max(ls_over_ri_by_detector)

  uncertainty <- list(
    ri_rel_error = sqrt(standard_mass_rel_error^2 + standard_dn_dc_rel_error^2),
    ls_rel_error = max(ls_rel_by_detector),
    ls_over_ri_rel_error = max(ls_over_ri_by_detector),
    ls_rel_error_by_detector = ls_rel_by_detector,
    ls_over_ri_rel_error_by_detector = ls_over_ri_by_detector,
    viscometer_rel_error = sens_visc *
      sqrt(standard_iv_rel_error^2 + standard_mass_rel_error^2),
    has_viscometer = !is.null(visc_col),
    sensitivities = list(
      mw = unname(sens_mw[[idx_primary]]),
      mass_ls = unname(sens_mass_ls[[idx_primary]]),
      iv_ls = unname(sens_iv[[idx_primary]]),
      mass_visc = if (!is.null(visc_col)) sens_visc else 0,
      iv_visc = if (!is.null(visc_col)) sens_visc else 0
    ),
    components = list(
      standard_mw_rel_error = standard_mw_rel_error,
      standard_mass_rel_error = standard_mass_rel_error,
      standard_dn_dc_rel_error = standard_dn_dc_rel_error,
      standard_iv_rel_error = standard_iv_rel_error
    )
  )

  structure(
    list(
      constants = constants,
      delay_volumes = delays,
      broadening = broadening,
      fit = fit,
      uncertainty = uncertainty,
      standard = list(
        mw = mw,
        dispersity = dispersity,
        intrinsic_visc = intrinsic_visc,
        dn_dc = dn_dc,
        injection_mass = injection_mass
      )
    ),
    class = "sec_detector_calibration"
  )
}

#' @export
print.sec_detector_calibration <- function(x, ...) {
  cat(
    "SEC detector calibration from a standard of ",
    format(x$standard$mw, big.mark = ","),
    " g/mol\n",
    sep = ""
  )
  cat("Constants:\n")
  for (name in names(x$constants)) {
    cat("  ", format(name, width = 12), signif(x$constants[[name]], 5), "\n")
  }
  cat("Against the refractive index detector:\n")
  print(x$fit)
  invisible(x)
}

#' @export
tidy.sec_detector_calibration <- function(x, ...) {
  x$fit
}

#' Read blanked weak readings as zero
#'
#' `step_sec_viscometer()` blanks readings below `min_signal`. Beside the peak
#' that means no signal. A gap inside the peak is lost data.
#' @noRd
.sec_blank_to_zero <- function(value, column) {
  missing <- !is.finite(value)
  if (!any(missing)) {
    return(value)
  }
  strong <- which(!missing & abs(value) > 0.2 * max(abs(value[!missing]), 0))
  if (length(strong) == 0 || any(missing[seq(min(strong), max(strong))])) {
    cli::cli_abort("The {.val {column}} peak has missing readings.")
  }
  value[missing] <- 0
  value
}

.sec_validate_angles <- function(scattering_cols, angles) {
  if (
    !is.character(scattering_cols) ||
      length(scattering_cols) == 0 ||
      is.null(names(scattering_cols)) ||
      anyDuplicated(names(scattering_cols)) ||
      !all(nzchar(names(scattering_cols)))
  ) {
    cli::cli_abort(
      "{.arg scattering_cols} must be a named character vector such as {.code c(rals = \"rals\")}."
    )
  }
  if (
    !is.numeric(angles) ||
      !all(names(scattering_cols) %in% names(angles)) ||
      !all(is.finite(angles)) ||
      any(angles <= 0 | angles >= 180)
  ) {
    cli::cli_abort(
      "{.arg angles} must give an angle between 0 and 180 degrees for each name in {.arg scattering_cols}."
    )
  }
  invisible(NULL)
}

#' Convolve a curve with a Gaussian on its own, possibly uneven, grid
#' @noRd
.sec_gaussian_blur <- function(location, value, sigma) {
  if (sigma <= 0) {
    return(value)
  }
  width <- .sec_segment_widths(location)
  known <- is.finite(value)
  value[!known] <- 0
  first <- findInterval(location - 5 * sigma, location) + 1L
  last <- findInterval(location + 5 * sigma, location)
  result <- vapply(
    seq_along(location),
    function(i) {
      near <- first[i]:last[i]
      weight <- exp(-((location[near] - location[i]) / sigma)^2 / 2) *
        width[near]
      # Normalizing keeps the baseline level at the ends of the trace.
      sum(weight * value[near]) / sum(weight[known[near]])
    },
    0
  )
  result[!known] <- NA_real_
  result
}

#' Find the delay and broadening that turn one detector's peak into another's
#'
#' A positive `broadening` means that the target is broader than the reference.
#' In that case the reference is blurred to match it, and otherwise the target
#' is, because sharpening a peak would amplify noise.
#' @noRd
.sec_match_detectors <- function(volume, reference, target, limits) {
  reach <- diff(limits)
  used <- which(volume >= limits[1] & volume <= limits[2])
  scale_reference <- max(abs(reference[used]))
  scale_reference <- scale_reference * sign(sum(reference[used]))
  reference <- reference / scale_reference
  centre <- function(value, from) {
    weight <- pmax(value[from], 0)
    sum(volume[from] * weight) / sum(weight)
  }
  wide <- which(
    volume >= limits[1] - reach / 2 & volume <= limits[2] + reach / 2
  )
  peak <- wide[which.max(abs(target[wide]))]
  scale_target <- target[peak]
  target <- target / scale_target
  high <- wide[target[wide] > 0.2]
  high_reference <- used[reference[used] > 0.2]
  start <- centre(target, high) - centre(reference, high_reference)

  at <- volume[used]
  compare <- function(par, details = FALSE) {
    delay <- par[1]
    sigma <- abs(par[2])
    if (sigma > reach / 4 || abs(delay - start) > reach / 2) {
      return(1e6)
    }
    moved <- stats::approx(volume, target, at + delay, rule = 2)$y
    base <- reference[used]
    if (par[2] > 0) {
      base <- .sec_gaussian_blur(at, base, sigma)
    } else {
      moved <- .sec_gaussian_blur(at, moved, sigma)
    }
    ratio <- sum(moved * base) / sum(moved^2)
    residual <- base - ratio * moved
    if (details) {
      return(c(misfit = sqrt(mean(residual^2)) / max(base), ratio = 1 / ratio))
    }
    sum(residual^2)
  }
  step <- stats::median(diff(volume))
  tries <- lapply(c(1, -1), function(side) {
    stats::optim(
      c(start, side * max(3 * step, reach / 60)),
      compare,
      control = list(
        parscale = c(max(step, reach / 200), max(step, reach / 200)),
        reltol = 1e-12,
        maxit = 1000
      )
    )
  })
  best <- tries[[which.min(vapply(tries, `[[`, 0, "value"))]]
  details <- compare(best$par, details = TRUE)
  list(
    delay = best$par[1],
    broadening = best$par[2],
    misfit = details[["misfit"]],
    ratio = details[["ratio"]] * scale_target / scale_reference
  )
}
