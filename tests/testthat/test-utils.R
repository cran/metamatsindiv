# Tests for utility functions

# --- cell2diam Tests ---

test_that("cell2diam handles vector inputs", {
  cells <- c(1e6, 1e9, 1e12)

  diams <- cell2diam(cells)

  expect_length(diams, 3)
  # Larger cell counts should give larger diameters
  expect_lt(diams[1], diams[2])
  expect_lt(diams[2], diams[3])
})

test_that("cell2diam of 1 cell is very small", {
  diam <- cell2diam(1)

  expect_lt(diam, 0.1)  # Less than 0.1 mm (cell is tiny)
})

# --- diam2cell Tests ---

test_that("diam2cell handles vector inputs", {
  diams <- c(1, 5, 10, 20)

  cells <- diam2cell(diams)

  expect_length(cells, 4)
  # Larger diameters should give larger cell counts
  expect_lt(cells[1], cells[2])
  expect_lt(cells[2], cells[3])
  expect_lt(cells[3], cells[4])
})

test_that("diam2cell and cell2diam use spheres of 1e6 cells/mm3", {
  # A sphere of diameter D mm has volume pi/6 * D^3 mm3.
  expect_equal(diam2cell(10), pi / 6 * 10^3 * 1e6)
  expect_equal(diam2cell(1), pi / 6 * 1e6)
  expect_equal(cell2diam(pi / 6 * 10^3 * 1e6), 10)
  expect_equal(cell2diam(1e9), (6e3 / pi)^(1 / 3))
})

# --- Inverse Property Tests ---

test_that("diam2cell and cell2diam are inverses", {
  original_cells <- 1e9

  diam <- cell2diam(original_cells)
  recovered_cells <- diam2cell(diam)

  expect_equal(recovered_cells, original_cells, tolerance = 1e-6)
})

test_that("inverse property holds for vector inputs", {
  original_diams <- c(5, 10, 15, 20)

  cells <- diam2cell(original_diams)
  recovered_diams <- cell2diam(cells)

  expect_equal(recovered_diams, original_diams, tolerance = 1e-6)
})

# --- alpha_from_doubling_time Tests ---
# Note: alpha_from_doubling_time takes a ModelObject and doubling_time

test_that("alpha_from_doubling_time modifies model alpha parameter", {
  model <- test_model_simple()
  original_alpha <- model$parameters_value[1]

  result <- alpha_from_doubling_time(model, doubling_time = 50)

  # Alpha should be updated based on doubling time
  new_alpha <- result$parameters_value[1]
  expect_true(is.numeric(new_alpha))
  expect_gt(new_alpha, 0)
})

# --- trans_tumor Tests ---
# Note: trans_tumor is a scales::trans object, not a function

test_that("trans_tumor transform converts cells to diameters", {
  cells <- 1e9
  result <- trans_tumor$transform(cells)

  # Result should be similar to cell2diam
  expect_equal(result, cell2diam(cells))
})

# --- trans_year Tests ---
# Note: trans_year is a scales::trans object, not a function

test_that("trans_year transform converts days to years", {
  days <- 365.25

  years <- trans_year$transform(days)

  expect_equal(years, 1)
})

test_that("trans_year inverse converts years to days", {
  years <- 2

  days <- trans_year$inverse(years)

  expect_equal(days, 2 * 365.25)
})
