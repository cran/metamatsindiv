# Tests for plot functions

# --- plot.ModelObject Tests ---
test_that("plot.ModelObject returns ggplot object", {
  model <- test_model_simple()

  p <- plot(model)

  expect_s3_class(p, "ggplot")
})

test_that("plot.ModelObject requires data with PT at diagnosis", {
  model <- test_model_simple(with_data = FALSE)

  # plot.ModelObject requires PT at diagnosis
  expect_error(plot(model), class = "err_data_missing_pt")
})

# --- plot_meta_distrib Tests ---

test_that("plot_meta_distrib returns ggplot object", {
  # Create model with metastasis data
  tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L),
    time = c(0, 365, 365),
    value = diam2cell(c(15, 5, 8))
  )
  data <- DataIndiv(tumor_data = tumor_data)
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)

  p <- plot_meta_distrib(model, time = 365, panel_width = 10)

  expect_s3_class(p, "ggplot")
})

test_that("plot_meta_distrib validates time parameter", {
  # Create model with metastasis data
  tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L),
    time = c(0, 365),
    value = diam2cell(c(15, 5))
  )
  data <- DataIndiv(tumor_data = tumor_data)
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)

  expect_error(
    plot_meta_distrib(model, time = "invalid", panel_width = 10),
    class = "err_invalid_arg"
  )
})

test_that("plot_meta_distrib validates panel_width parameter", {
  model <- test_model_simple()

  expect_error(
    plot_meta_distrib(model, time = 365, panel_width = "invalid"),
    class = "err_invalid_arg"
  )
})

# --- plot_meta_distrib_circle Tests ---

test_that("plot_meta_distrib_circle returns ggplot object", {
  # Create data with metastases at time=365
  tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L),
    time = c(0, 365, 365),
    value = diam2cell(c(15, 5, 8))
  )
  data <- DataIndiv(tumor_data = tumor_data)
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)

  p <- plot_meta_distrib_circle(model, time = 365, panel_width = 10)

  expect_s3_class(p, "ggplot")
})

test_that("plot_meta_distrib_circle validates parameters", {
  model <- test_model_simple()

  # When time is invalid (non-numeric string), the function first validates
  # that it can find the time in data, resulting in err_data_time_not_found
  expect_error(
    plot_meta_distrib_circle(model, time = "invalid", panel_width = 10)
  )
})

# --- plot_meta_number Tests ---

test_that("plot_meta_number returns ggplot object", {
  model <- test_model_simple()

  p <- plot_meta_number(model, panel_width = 10)

  expect_s3_class(p, "ggplot")
})

test_that("plot_meta_number validates panel_width parameter", {
  model <- test_model_simple()

  expect_error(
    plot_meta_number(model, panel_width = "invalid"),
    class = "err_invalid_arg"
  )
})

# --- plot_cumulative_size_distribution Tests ---

test_that("plot_cumulative_size_distribution returns ggplot with data", {
  tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L, 3L),
    time = c(0, 365, 365, 365),
    value = diam2cell(c(15, 5, 8, 3))
  )
  data <- DataIndiv(tumor_data = tumor_data)
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)

  p <- plot_cumulative_size_distribution(model, time = 365, panel_width = 10)

  expect_s3_class(p, "ggplot")
})

test_that("plot_cumulative_size_distribution draws on a pdf device", {
  # pdf() encodes text in Latin-1 by default: a non-Latin-1 character in a label (a Unicode "≥") gave a conversion warning, an error in R CMD check's examples.
  withr::local_pdf(withr::local_tempfile(fileext = ".pdf"))
  model <- Model_Gompertz_resection(alpha = 0.02, mu = 5e-9, gamma = 0.67, K = 1e12, data = breast_simple)
  expect_no_warning(print(plot_cumulative_size_distribution(model, time = 1095)))
})

test_that("plot_cumulative_size_distribution validates time parameter", {
  model <- test_model_simple()

  expect_error(
    plot_cumulative_size_distribution(model, time = "invalid", panel_width = 10),
    class = "err_invalid_arg"
  )
})

test_that("plot_cumulative_size_distribution errors when time not in data", {
  tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L),
    time = c(0, 365, 365),
    value = diam2cell(c(15, 5, 8))
  )
  data <- DataIndiv(tumor_data = tumor_data)
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)

  expect_error(
    plot_cumulative_size_distribution(model, time = 730, panel_width = 10),  # 730 not in data
    class = "err_data_time_not_found"
  )
})

# --- Integration Tests ---

test_that("All predefined models can be plotted", {
  simple <- test_model_simple()
  exp_model <- test_model_exponential()
  dormancy <- test_model_dormancy()

  p1 <- plot(simple)
  p2 <- plot(exp_model)
  p3 <- plot(dormancy)

  expect_s3_class(p1, "ggplot")
  expect_s3_class(p2, "ggplot")
  expect_s3_class(p3, "ggplot")
})
