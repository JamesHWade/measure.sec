# A step that adds a column must not replace one that is already in the data.

output_steps <- list(
  conventional_cal = function(recipe, ...) {
    step_sec_conventional_cal(
      recipe,
      measures = "ri",
      standards = data.frame(volume = 5:10, log_mw = 8:3),
      fit_type = "linear",
      ...
    )
  },
  universal_cal = function(recipe, ...) {
    step_sec_universal_cal(
      recipe,
      measures = "ri",
      calibration = data.frame(retention = 5:10, log_mw = 8:3),
      K_sample = 0.0128,
      a_sample = 0.69,
      ...
    )
  },
  broad_standard = function(recipe, ...) {
    step_sec_broad_standard(
      recipe,
      measures = "ri",
      broad_standard = data.frame(
        volume = seq(5, 10, by = 0.1),
        value = dnorm(seq(5, 10, by = 0.1), 7.5, 0.5)
      ),
      known_mn = 1e5,
      known_mw = 2e5,
      ...
    )
  },
  composition = function(recipe, ...) {
    step_sec_composition(
      recipe,
      uv_col = "uv",
      ri_col = "ri",
      component_a_uv = 1,
      component_a_ri = 0.19,
      component_b_uv = 0.01,
      component_b_ri = 0.09,
      ...
    )
  },
  uv_ri_ratio = function(recipe, ...) {
    step_sec_uv_ri_ratio(recipe, uv_col = "uv", ri_col = "ri", ...)
  },
  viscometer = function(recipe, ...) {
    step_sec_viscometer(recipe, dp_col = "dp", ...)
  },
  intrinsic_visc = function(recipe, ...) {
    step_sec_intrinsic_visc(
      recipe,
      specific_visc_col = "dp",
      concentration_col = "ri",
      concentration_unit = "mg/mL",
      ...
    )
  }
)

output_defaults <- c(
  conventional_cal = "mw",
  universal_cal = "mw_universal",
  broad_standard = "mw",
  composition = "composition_a",
  uv_ri_ratio = "uv_ri_ratio",
  viscometer = "specific_visc",
  intrinsic_visc = "intrinsic_visc"
)

triple_step <- function(recipe) {
  step_sec_triple_detection(
    recipe,
    scattering_cols = c(rals = "uv"),
    visc_col = "dp",
    dn_dc = 0.2,
    calibration_constants = c(rals = 1)
  )
}

output_data <- function() {
  volume <- seq(5, 10, by = 0.05)
  peak <- measure::new_measure_list(list(
    measure::new_measure_tbl(location = volume, value = dnorm(volume, 7.5, 0.4))
  ))
  tibble::tibble(sample_id = "a", ri = peak, uv = peak, dp = peak)
}

test_that("no step replaces a column that is already in the data", {
  for (id in names(output_steps)) {
    name <- output_defaults[[id]]
    step <- output_steps[[id]]
    data <- output_data()
    data[[name]] <- 123
    recipe <- recipes::recipe(~., data = data)

    expect_error(
      suppressMessages(recipes::prep(step(recipe))),
      paste0("\"", name, "\" already exists in training data"),
      info = id
    )

    # Under another name, both columns are returned.
    result <- step(recipe, output_col = "added") |>
      recipes::prep() |>
      recipes::bake(new_data = NULL) |>
      suppressMessages() |>
      suppressWarnings()
    expect_identical(result[[name]], 123, info = id)
    expect_s3_class(result$added, "measure_list")
  }
})

test_that("steps with several outputs check each of them", {
  steps <- list(
    lals = function(recipe) {
      step_sec_lals(recipe, "ri", concentration_col = "ri", dn_dc = 0.2)
    },
    rals = function(recipe) {
      step_sec_rals(recipe, "ri", concentration_col = "ri", dn_dc = 0.2)
    },
    mals = function(recipe) {
      step_sec_mals(
        recipe,
        mals_col = c("ri", "uv"),
        angles = c(45, 90),
        concentration_col = "ri",
        dn_dc = 0.2,
        calibration_constant = 1,
        output_rg = "rg",
        output_summary = "details"
      )
    },
    dls = function(recipe) step_sec_dls(recipe, "ri"),
    conjugate = function(recipe) {
      step_sec_conjugate(
        recipe,
        dn_dc_a = 0.18,
        dn_dc_b = 0.09,
        ext_a = 1000,
        ext_b = 10,
        mals_col = c("ri", "uv"),
        angles = c(45, 90),
        output_rg = "rg"
      )
    },
    triple_detection = triple_step
  )
  outputs <- list(
    lals = "mw_lals",
    rals = "mw_rals",
    mals = c("mw_mals", "rg", "details"),
    dls = c("rh", "diffusion_coef"),
    conjugate = c(
      "mw_total",
      "mw_a",
      "mw_b",
      "fraction_a",
      "conc_total",
      "rg",
      ".conjugate_summary"
    ),
    triple_detection = c(
      "mw_triple",
      "intrinsic_visc",
      "rg",
      "rh",
      ".triple_detection"
    )
  )
  for (id in names(steps)) {
    for (name in outputs[[id]]) {
      data <- output_data()
      data[[name]] <- 123
      recipe <- steps[[id]](recipes::recipe(~., data = data))
      expect_error(
        suppressMessages(recipes::prep(recipe)),
        paste0("\"", name, "\" already exists in training data"),
        fixed = TRUE,
        info = paste(id, name)
      )
    }
  }
})

test_that("the error lists the columns and the arguments that rename them", {
  # Both columns are in `sec_branched`.
  data <- output_data()
  data$rg <- 10
  data$intrinsic_visc <- 0.5
  recipe <- triple_step(recipes::recipe(~., data = data))
  message <- tryCatch(
    suppressMessages(recipes::prep(recipe)),
    error = function(e) gsub("\\s+", " ", conditionMessage(e$parent))
  )
  expect_match(message, '"intrinsic_visc" and "rg" already exist in training')
  expect_match(message, "`output_iv` and `output_rg`")
})

test_that("a second calibration does not replace the first", {
  recipe <- recipes::recipe(~., data = output_data())
  calibrate <- output_steps$conventional_cal
  twice <- recipe |> calibrate() |> calibrate()
  expect_error(
    suppressMessages(recipes::prep(twice)),
    "\"mw\" already exists in training data"
  )
})
