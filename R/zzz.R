# ==============================================================================
# Package Registration
#
# Registers measure.sec with the measure package on load.
# ==============================================================================

.onLoad <- function(libname, pkgname) {
  if (requireNamespace("measure", quietly = TRUE)) {
    # Register as a technique pack (use pkgname for portability)
    supports_pack_app <- "applicability" %in%
      names(formals(measure::register_measure_pack)) &&
      exists(
        "measure_pack_applicability",
        envir = asNamespace("measure"),
        inherits = FALSE
      )

    if (supports_pack_app) {
      pack_app_fn <- get(
        "measure_pack_applicability",
        envir = asNamespace("measure"),
        inherits = FALSE
      )
      measure::register_measure_pack(
        pack_name = pkgname,
        technique = "SEC/GPC",
        description = "Size Exclusion / Gel Permeation Chromatography",
        applicability = pack_app_fn(
          data_formats = c("measure_list", "tabular_long"),
          ndim = "1d",
          maturity = "stable"
        )
      )
    } else {
      measure::register_measure_pack(
        pack_name = pkgname,
        technique = "SEC/GPC",
        description = "Size Exclusion / Gel Permeation Chromatography"
      )
    }

    # Register all SEC steps
    .register_sec_steps(pkgname)

    # Register SEC-specific peak detection algorithms
    .register_sec_peak_algorithms(pkgname)
  }
}

#' Register SEC/GPC Steps
#'
#' Registers all steps from this package with the measure registry.
#'
#' @param pkgname Package name (passed from .onLoad).
#' @noRd
.register_sec_steps <- function(pkgname) {
  # Step registration data
  # Format: list(step_name, category, description)
  steps <- list(
    # Preprocessing
    list(
      "step_sec_detector_delay",
      "preprocessing",
      "Correct inter-detector volume delays"
    ),
    list(
      "step_sec_flow_marker",
      "alignment",
      "Align elution between runs using a flow marker"
    ),

    # Detector processing
    list("step_sec_ri", "detector", "RI detector with dn/dc handling"),
    list("step_sec_uv", "detector", "UV detector with extinction coefficient"),
    list(
      "step_sec_dad",
      "detector",
      "Diode array detector processing (multi-wavelength UV)"
    ),
    list(
      "step_sec_mals",
      "detector",
      "Multi-angle light scattering for absolute MW"
    ),
    list("step_sec_lals", "detector", "Low-angle light scattering (LALS)"),
    list("step_sec_rals", "detector", "Right-angle light scattering (RALS)"),
    list(
      "step_sec_triple_detection",
      "detector",
      "Molecular weight, viscosity and size from triple detection"
    ),
    list(
      "step_sec_detector_broadening",
      "detector",
      "Match peak broadening between detectors"
    ),
    list("step_sec_dls", "detector", "Dynamic light scattering (DLS)"),
    list(
      "step_sec_viscometer",
      "detector",
      "Differential viscometer processing"
    ),
    list(
      "step_sec_concentration",
      "calculation",
      "Convert signal to concentration"
    ),
    list(
      "step_sec_intrinsic_visc",
      "calculation",
      "Intrinsic viscosity from viscometer"
    ),

    # Baseline correction
    list("step_sec_baseline", "baseline", "SEC-optimized baseline correction"),

    # Band broadening correction
    list(
      "step_sec_band_broadening",
      "signal-processing",
      "Axial dispersion (band broadening) correction"
    ),

    # Composition analysis
    list(
      "step_sec_uv_ri_ratio",
      "composition",
      "UV/RI ratio for heterogeneity"
    ),
    list(
      "step_sec_composition",
      "composition",
      "Copolymer composition from UV/RI"
    ),
    list(
      "step_sec_conjugate",
      "composition",
      "Conjugate and copolymer absolute MW from MALS/UV/RI"
    ),

    # Molecular weight calculations
    list(
      "step_sec_mw_averages",
      "calculation",
      "Calculate Mn, Mw, Mz, dispersity"
    ),
    list("step_sec_mw_fractions", "calculation", "Calculate MW fractions"),
    list(
      "step_sec_mw_distribution",
      "processing",
      "Generate MW distribution curves"
    ),

    # Protein SEC
    list(
      "step_sec_aggregates",
      "protein",
      "Aggregate and fragment quantitation"
    ),
    list(
      "step_sec_oligomer",
      "protein",
      "Detailed oligomeric species analysis"
    ),
    list(
      "step_sec_protein",
      "protein",
      "Protein SEC workflow (baseline + aggregates + oligomer)"
    ),

    # Calibration
    list(
      "step_sec_conventional_cal",
      "calibration",
      "Conventional calibration using narrow standards"
    ),
    list(
      "step_sec_universal_cal",
      "calibration",
      "Universal calibration using Mark-Houwink"
    ),
    list(
      "step_sec_broad_standard",
      "calibration",
      "Calibration using one broad standard with known averages"
    ),

    # Peak detection
    list(
      "step_sec_peaks_detect",
      "peaks",
      "SEC-optimized peak detection with finderskeepers algorithm"
    ),

    # Integration
    list(
      "step_sec_integration_window",
      "integration",
      "Define integration window for MW calculations"
    ),

    # Exclusion regions
    list(
      "step_sec_exclude_regions",
      "preprocessing",
      "Mark regions for exclusion from baseline/integration"
    ),

    # Peak boundary refinement
    list(
      "step_sec_peaks_refine",
      "peaks",
      "Refine peak boundaries using height fraction method"
    ),

    # Peak deconvolution
    list(
      "step_sec_peaks_deconvolve",
      "peaks",
      "SEC-optimized peak deconvolution with EMG model"
    )
  )

  supports_step_app <- "applicability" %in%
    names(formals(measure::register_measure_step)) &&
    exists(
      "measure_step_applicability",
      envir = asNamespace("measure"),
      inherits = FALSE
    )

  if (supports_step_app) {
    step_app_fn <- get(
      "measure_step_applicability",
      envir = asNamespace("measure"),
      inherits = FALSE
    )
    app_for <- function(step_name, category) {
      min_channels <- if (
        step_name %in% c("step_sec_triple_detection", "step_sec_conjugate")
      ) {
        3L
      } else if (
        step_name %in%
          c(
            "step_sec_detector_delay",
            "step_sec_detector_broadening",
            "step_sec_uv_ri_ratio",
            "step_sec_composition",
            "step_sec_mals",
            "step_sec_lals",
            "step_sec_rals",
            "step_sec_intrinsic_visc"
          )
      ) {
        2L
      } else {
        1L
      }
      required_roles <- character()
      required_columns <- if (
        step_name %in% c("step_sec_peaks_refine", "step_sec_peaks_deconvolve")
      ) {
        ".peaks"
      } else {
        character()
      }
      min_points <- if (
        step_name %in%
          c(
            "step_sec_baseline",
            "step_sec_band_broadening",
            "step_sec_peaks_detect"
          )
      ) {
        10L
      } else if (
        step_name %in%
          c(
            "step_sec_dls",
            "step_sec_oligomer",
            "step_sec_peaks_refine",
            "step_sec_triple_detection"
          )
      ) {
        5L
      } else if (
        step_name %in%
          c("step_sec_flow_marker", "step_sec_peaks_deconvolve")
      ) {
        3L
      } else if (
        step_name %in%
          c(
            "step_sec_concentration",
            "step_sec_detector_delay",
            "step_sec_detector_broadening",
            "step_sec_mw_averages",
            "step_sec_mw_distribution",
            "step_sec_mw_fractions",
            "step_sec_integration_window",
            "step_sec_aggregates",
            "step_sec_protein"
          )
      ) {
        2L
      } else {
        1L
      }
      effect <- switch(
        category,
        alignment = "align_axis",
        baseline = "baseline_correct",
        calibration = "calibrate_axis",
        peaks = if (identical(step_name, "step_sec_peaks_detect")) {
          "detect_peaks"
        } else {
          "quantify_peaks"
        },
        calculation = if (identical(step_name, "step_sec_concentration")) {
          "calculate_concentration"
        } else if (identical(step_name, "step_sec_intrinsic_visc")) {
          "calculate_intrinsic_viscosity"
        } else {
          "calculate_mw"
        },
        composition = "combine_channels",
        "transform_signal"
      )
      step_app_fn(
        data_format = "measure_list",
        ndim = "1d",
        min_points = min_points,
        min_channels = min_channels,
        required_roles = required_roles,
        required_columns = required_columns,
        effect = effect,
        requires_before = if (length(required_columns) > 0L) {
          c("io", "peaks")
        } else {
          "io"
        },
        maturity = "stable"
      )
    }

    for (s in steps) {
      measure::register_measure_step(
        s[[1]],
        pkgname,
        s[[2]],
        s[[3]],
        applicability = app_for(s[[1]], s[[2]])
      )
    }
  } else {
    for (s in steps) {
      measure::register_measure_step(s[[1]], pkgname, s[[2]], s[[3]])
    }
  }
}

#' Register SEC-specific Peak Detection Algorithms
#'
#' Registers SEC-specific peak detection algorithms with the measure registry.
#' Currently registers the finderskeepers algorithm.
#'
#' @param pkgname Package name (passed from .onLoad).
#' @noRd
.register_sec_peak_algorithms <- function(pkgname) {
  # Note: The finderskeepers algorithm is implemented directly in
  # step_sec_peaks_detect.R rather than registered with measure's registry.
  # This is because the algorithm has SEC-specific parameters (loess_span,
  # ist_points, ist_nonlinearity) that don't fit the standard measure
  # algorithm interface. The step handles algorithm selection internally.
  #
  # If measure's registry adds support for technique-specific parameter
  # sets in the future, this function could register finderskeepers there.

  invisible(NULL)
}
