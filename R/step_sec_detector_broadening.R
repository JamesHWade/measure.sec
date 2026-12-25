#' Match peak broadening between detectors
#'
#' `step_sec_detector_broadening()` creates a *specification* of a recipe step
#' that broadens the sharper detector signals until all detectors have the same
#' peak width. Cells and tubing broaden a peak differently, and a ratio of two
#' signals with different widths is wrong across the peak even when its position
#' is right.
#'
#' @param recipe A recipe object.
#' @param reference Name of the detector that `broadening` refers to.
#' @param broadening Named vector, by column, with the extra Gaussian standard
#'   deviation of each detector over the reference in mL. A negative value means
#'   that the detector is sharper than the reference. Use the `broadening` element
#'   of [measure_sec_detector_calibration()].
#' @param elution_units,flow_rate Units of the elution axis and the flow rate in
#'   mL/min, as in [step_sec_detector_delay()].
#' @param role Not used by this step.
#' @param trained Logical indicating if the step has been trained.
#' @param skip Logical. Should the step be skipped when baking?
#' @param id Unique step identifier.
#'
#' @return An updated recipe with the new step added.
#'
#' @details
#' Every signal is blurred to the width of the broadest detector. Nothing is
#' sharpened, so noise does not grow and peak areas are kept. The separation
#' loses the little resolution that the broadest detector had already lost. Use
#' [step_sec_band_broadening()] for broadening on the column itself.
#'
#' Averages such as Mw hardly change. Slice results do, above all for narrow
#' samples: in a simulated sample with a dispersity of 1.02 and widths of 0.03 to
#' 0.07 mL, the Mark-Houwink exponent came out as 0.23 without matching and 0.70,
#' the true value, with it.
#'
#' Apply this step after [step_sec_detector_delay()].
#'
#' @family sec-chromatography
#' @seealso [measure_sec_detector_calibration()]
#' @export
step_sec_detector_broadening <- function(
  recipe,
  reference = "ri",
  broadening,
  elution_units = "mL",
  flow_rate = NULL,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_detector_broadening")
) {
  reference <- .sec_delay_reference(reference)
  broadening <- .sec_delay_named_values(broadening, "broadening")
  if (reference %in% names(broadening)) {
    cli::cli_abort("{.arg broadening} cannot name the {.arg reference}.")
  }
  .sec_elution_volume_factor(elution_units, flow_rate)
  recipes::add_step(
    recipe,
    step_sec_detector_broadening_new(
      reference = reference,
      broadening = broadening,
      elution_units = elution_units,
      flow_rate = flow_rate,
      role = role,
      trained = trained,
      skip = skip,
      id = id
    )
  )
}

step_sec_detector_broadening_new <- function(
  reference,
  broadening,
  elution_units,
  flow_rate,
  role,
  trained,
  skip,
  id
) {
  recipes::step(
    subclass = "sec_detector_broadening",
    reference = reference,
    broadening = broadening,
    elution_units = elution_units,
    flow_rate = flow_rate,
    role = role,
    trained = trained,
    skip = skip,
    id = id
  )
}

#' Standard deviation to add to each detector to reach the broadest one
#' @noRd
.sec_added_broadening <- function(reference, broadening) {
  variance <- c(
    stats::setNames(0, reference),
    sign(broadening) * broadening^2
  )
  sqrt(max(variance) - variance)
}

#' @export
prep.step_sec_detector_broadening <- function(x, training, info = NULL, ...) {
  check_for_measure(training)
  columns <- c(x$reference, names(x$broadening))
  absent <- setdiff(columns, find_measure_cols(training))
  if (length(absent) > 0) {
    cli::cli_abort("Measure column{?s} {.val {absent}} not found.")
  }
  x$trained <- TRUE
  x
}

#' @export
bake.step_sec_detector_broadening <- function(object, new_data, ...) {
  added <- .sec_added_broadening(object$reference, object$broadening) /
    .sec_elution_volume_factor(object$elution_units, object$flow_rate)
  for (col in names(added)[added > 0]) {
    column <- new_data[[col]]
    blurred <- lapply(column, function(m) {
      if (is.null(m) || nrow(m) < 2) {
        return(m)
      }
      order <- order(m$location)
      m$value[order] <- .sec_gaussian_blur(
        m$location[order],
        m$value[order],
        added[[col]]
      )
      m
    })
    output <- new_measure_list(blurred)
    kept <- setdiff(names(attributes(column)), names(attributes(output)))
    attributes(output)[kept] <- attributes(column)[kept]
    new_data[[col]] <- output
  }
  tibble::as_tibble(new_data)
}

#' @export
print.step_sec_detector_broadening <- function(
  x,
  width = max(20, options()$width - 30),
  ...
) {
  cat(
    "SEC detector broadening match to ",
    x$reference,
    ": ",
    paste(names(x$broadening), collapse = ", "),
    "\n",
    sep = ""
  )
  invisible(x)
}

#' @rdname tidy.step_sec
#' @export
#' @keywords internal
tidy.step_sec_detector_broadening <- function(x, ...) {
  added <- .sec_added_broadening(x$reference, x$broadening)
  tibble::tibble(
    measure = names(added),
    added_broadening = unname(added),
    id = x$id
  )
}

#' @rdname required_pkgs.step_sec
#' @export
#' @keywords internal
required_pkgs.step_sec_detector_broadening <- function(x, ...) {
  c("measure.sec", "measure")
}
