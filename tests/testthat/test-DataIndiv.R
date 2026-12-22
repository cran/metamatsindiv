# Tests for DataIndiv class

# --- Constructor Tests ---

test_that("DataIndiv creates valid object with tumor_data only", {
  data <- DataIndiv(tumor_data = test_pt_data())

  expect_s3_class(data, "DataIndiv")
  expect_true(tibble::is_tibble(data$tumor_data))
  expect_true(tibble::is_tibble(data$tte_data))
})

test_that("DataIndiv creates valid object with both tumor and TTE data", {
  data <- DataIndiv(
    tumor_data = test_pt_data(),
    tte_data = test_tte_data()
  )

  expect_s3_class(data, "DataIndiv")
  expect_true(nrow(data$tumor_data) > 0)
  expect_true(nrow(data$tte_data) > 0)
})

test_that("DataIndiv creates empty object when no arguments provided", {
  data <- DataIndiv()

  expect_s3_class(data, "DataIndiv")
  expect_equal(nrow(data$tumor_data), 0)
  expect_equal(nrow(data$tte_data), 0)
})

test_that("DataIndiv adds dim column if missing", {
  tumor <- tibble::tibble(
    tumor_id = 0L,
    time = 0,
    value = diam2cell(15)
  )
  data <- DataIndiv(tumor_data = tumor)

  expect_true("dim" %in% colnames(data$tumor_data))
  expect_equal(data$tumor_data$dim, 1)
})

test_that("DataIndiv preserves existing dim column", {
  tumor <- tibble::tibble(
    tumor_id = 0L,
    time = 0,
    value = diam2cell(15),
    dim = 2L
  )
  data <- DataIndiv(tumor_data = tumor)

  expect_equal(data$tumor_data$dim, 2)
})

# --- Validation Tests ---

test_that("DataIndiv rejects invalid tumor_data type", {
  expect_error(
    DataIndiv(tumor_data = "not a data frame"),
    class = "err_invalid_arg"
  )
})

test_that("DataIndiv rejects tumor_data missing required columns", {
  invalid_data <- tibble::tibble(
    tumor_id = 0L,
    time = 0
    # missing 'value' column
  )

  expect_error(
    DataIndiv(tumor_data = invalid_data),
    class = "err_validation"
  )
})

# --- .minimal_pt_data Tests ---

test_that(".minimal_pt_data passes for valid PT at diagnosis", {
  data <- DataIndiv(tumor_data = test_pt_data())

  expect_true(.minimal_pt_data(data))
})

test_that(".minimal_pt_data errors when PT at diagnosis is missing", {
  # No tumor_id = 0 at time = 0
  tumor <- tibble::tibble(
    tumor_id = 1L,
    time = 0,
    value = diam2cell(5)
  )
  data <- DataIndiv(tumor_data = tumor)

  expect_error(
    .minimal_pt_data(data),
    class = "err_data_missing_pt"
  )
})

test_that(".minimal_pt_data errors when multiple PT at diagnosis", {
  tumor <- tibble::tibble(
    tumor_id = c(0L, 0L),
    time = c(0, 0),
    value = c(diam2cell(15), diam2cell(16))
  )
  data <- DataIndiv(tumor_data = tumor)

  expect_error(
    .minimal_pt_data(data),
    class = "err_data_missing_pt"
  )
})

# --- .minimal_tumor_data Tests ---

test_that(".minimal_tumor_data passes for valid complete data", {
  tumor <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L),
    time = c(0, 365, 365),
    value = diam2cell(c(15, 5, 8))
  )
  data <- DataIndiv(tumor_data = tumor)

  expect_true(.minimal_tumor_data(data))
})

test_that(".minimal_tumor_data errors when no metastases", {
  data <- DataIndiv(tumor_data = test_pt_data())

  expect_error(
    .minimal_tumor_data(data),
    class = "err_data_missing_meta"
  )
})

test_that(".minimal_tumor_data errors when PT at diagnosis missing", {
  tumor <- tibble::tibble(
    tumor_id = c(1L, 2L),
    time = c(365, 365),
    value = diam2cell(c(5, 8))
  )
  data <- DataIndiv(tumor_data = tumor)

  expect_error(
    .minimal_tumor_data(data),
    class = "err_data_missing_pt"
  )
})

# --- get_data_tumor Tests ---

test_that("get_data_tumor returns tumor_data tibble", {
  data <- DataIndiv(tumor_data = test_pt_data())

  result <- get_data_tumor(data)

  expect_true(tibble::is_tibble(result))
  expect_equal(nrow(result), 1)
})

test_that("get_data_tumor returns empty tibble for empty data", {
  data <- DataIndiv()

  result <- get_data_tumor(data)

  expect_equal(nrow(result), 0)
})

# --- get_data_tte Tests ---

test_that("get_data_tte returns tte_data tibble", {
  data <- DataIndiv(
    tumor_data = test_pt_data(),
    tte_data = test_tte_data()
  )

  result <- get_data_tte(data)

  expect_true(tibble::is_tibble(result))
  expect_true(nrow(result) > 0)
})

test_that("get_data_tte returns empty tibble when no TTE data", {
  data <- DataIndiv(tumor_data = test_pt_data())

  result <- get_data_tte(data)

  expect_equal(nrow(result), 0)
})

# --- set_data_tumor Tests ---

test_that("set_data_tumor updates tumor_data", {
  data <- DataIndiv(tumor_data = test_pt_data())
  new_tumor <- tibble::tibble(
    tumor_id = c(0L, 1L),
    time = c(0, 365),
    value = diam2cell(c(20, 5))
  )

  data <- set_data_tumor(data, new_tumor)

  expect_equal(nrow(data$tumor_data), 2)
  expect_equal(data$tumor_data$value[1], diam2cell(20))
})

test_that("set_data_tumor validates new data", {
  data <- DataIndiv(tumor_data = test_pt_data())

  expect_error(
    set_data_tumor(data, "not a data frame"),
    class = "err_invalid_arg"
  )
})

# --- set_data_tte Tests ---

test_that("set_data_tte updates tte_data", {
  data <- DataIndiv(tumor_data = test_pt_data())
  tte <- tibble::tibble(
    event_id = 1,
    time = 500,
    event = 1
  )

  data <- set_data_tte(data, tte)

  expect_equal(nrow(data$tte_data), 1)
  expect_equal(data$tte_data$time, 500)
})

# --- set_data Tests ---

test_that("set_data updates both tumor and TTE data", {
  data <- DataIndiv()
  new_tumor <- test_pt_data()
  new_tte <- test_tte_data()

  data <- set_data(data, tumor = new_tumor, tte = new_tte)

  expect_true(nrow(data$tumor_data) > 0)
  expect_true(nrow(data$tte_data) > 0)
})

test_that("set_data updates only tumor when tte not provided", {
  data <- DataIndiv()
  new_tumor <- test_pt_data()

  data <- set_data(data, tumor = new_tumor)

  expect_true(nrow(data$tumor_data) > 0)
  expect_equal(nrow(data$tte_data), 0)
})

test_that("set_data errors when neither tumor nor tte provided", {
  data <- DataIndiv(tumor_data = test_pt_data())

  expect_error(
    set_data(data),
    class = "err_data_missing_arg"
  )
})

# --- print/toString Tests ---

test_that("toString produces readable output", {
  data <- test_data_indiv_full()

  result <- toString(data)

  expect_type(result, "character")
  expect_match(result, "DataIndiv")
  expect_match(result, "PT obs")
  expect_match(result, "meta obs")
})

test_that("print returns object invisibly", {
  data <- test_data_indiv_pt()

  expect_output(result <- print(data))
  expect_identical(result, data)
})

test_that("print shows PT observations", {
  data <- test_data_indiv_pt()

  output <- capture.output(print(data))

  expect_true(any(grepl("PT observations", output)))
})

test_that("print shows meta observations when present", {
  data <- test_data_indiv_full()

  output <- capture.output(print(data))

  expect_true(any(grepl("Meta observations", output)))
})

# --- summary Tests ---

test_that("summary produces detailed output", {
  data <- test_data_indiv_full()

  output <- capture.output(summary(data))

  expect_true(any(grepl("DataIndiv Summary", output)))
  expect_true(any(grepl("Primary Tumor", output)))
  expect_true(any(grepl("Metastases", output)))
})

test_that("summary shows size at diagnosis", {
  data <- test_data_indiv_pt()

  output <- capture.output(summary(data))

  expect_true(any(grepl("Size at diagnosis", output)))
})

test_that("summary returns object invisibly", {
  data <- test_data_indiv_pt()

  expect_output(result <- summary(data))
  expect_identical(result, data)
})

# --- Edge Cases ---

test_that("DataIndiv handles multiple PT timepoints", {
  tumor <- tibble::tibble(
    tumor_id = c(0L, 0L, 0L),
    time = c(-100, -50, 0),
    value = diam2cell(c(5, 10, 15))
  )
  data <- DataIndiv(tumor_data = tumor)

  expect_equal(nrow(data$tumor_data), 3)
  expect_true(.minimal_pt_data(data))
})

