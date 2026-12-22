# Tests for natural_history() and plot_natural_history()

# Figure-like model: a few metastases before and after diagnosis
test_model_natural_history <- function() {
  Model_Gompertz_dormancy(alpha = 0.03, mu = 1.5e-4, gamma = 0.1, tau = 0, K = 1e12)
}

test_scenarios <- list(
  untreated = identity,
  partial = function(m) with_resection(m, complete = FALSE, remaining_fraction_value = 0.05^(1/3)),
  resection = function(m) with_resection(m)
)

t_diag <- 5 * 365 + 110
t_max <- 8.5 * 365

# --- natural_history ---

test_that("natural_history anchors the diagnosis at t_diag without data", {
  history <- natural_history(test_model_natural_history(), t_max = t_max, t_diag = t_diag)

  expect_s3_class(history, "tbl_df")
  expect_named(history, c("scenario", "t_diag", "tumor_id", "tumor_type", "birth_time", "phase", "time", "size", "parent_size"))
  expect_equal(unique(history$t_diag), t_diag, tolerance = 1e-6)
  expect_equal(levels(history$scenario), "untreated")
})

test_that("natural_history uses the diagnosis of the tumor data by default", {
  model <- test_model_simple()

  history <- natural_history(model, t_max = 2 * get_t_diag(model))

  expect_equal(unique(history$t_diag), get_t_diag(model))
})

test_that("natural_history needs data or t_diag", {
  expect_error(
    natural_history(test_model_natural_history(), t_max = t_max),
    class = "err_data_size_diag"
  )
})

test_that("natural_history PT curve connects at diagnosis", {
  history <- natural_history(test_model_natural_history(), t_max = t_max, t_diag = t_diag)
  pt <- history[history$tumor_type == "PT", ]

  at_diag <- pt[abs(pt$time - pt$t_diag) < 1e-9, ]
  expect_equal(sort(as.character(at_diag$phase)), c("post", "pre"))
  expect_equal(at_diag$size[1], at_diag$size[2])
  expect_true(all(pt$time[pt$phase == "pre"] <= pt$t_diag[1]))
  expect_true(all(pt$time[pt$phase == "post"] >= pt$t_diag[1]))
})

test_that("natural_history metastases start at their birth from the PT size at birth", {
  model <- test_model_natural_history()
  history <- natural_history(model, t_max = t_max, t_diag = t_diag)
  metas <- history[history$tumor_type == "meta", ]
  first <- metas[!duplicated(metas$tumor_id), ]

  expect_equal(first$birth_time, sort(first$birth_time))
  expect_equal(first$time, first$birth_time)
  expect_equal(first$size, rep(1, nrow(first)))
  expect_equal(
    first$parent_size,
    growth(model, first$birth_time, birth_time = 0, t_diag = t_diag, type = "PT")
  )
  expect_equal(as.character(first$phase), ifelse(first$birth_time <= t_diag, "pre", "post"))
})

test_that("natural_history splits a metastasis born before diagnosis at diagnosis", {
  history <- natural_history(test_model_natural_history(), t_max = t_max, t_diag = t_diag)
  metas <- history[history$tumor_type == "meta", ]
  early <- metas[metas$tumor_id == metas$tumor_id[metas$birth_time <= metas$t_diag][1], ]
  late <- metas[metas$birth_time > metas$t_diag, ]

  at_diag <- early[abs(early$time - early$t_diag) < 1e-9, ]
  expect_equal(sort(as.character(at_diag$phase)), c("post", "pre"))
  expect_equal(at_diag$size[1], at_diag$size[2])
  expect_true(all(early$time[early$phase == "pre"] <= early$t_diag[1]))
  expect_true(all(early$time[early$phase == "post"] >= early$t_diag[1]))
  expect_true(all(late$phase == "post"))
})

test_that("natural_history seeding depends on the treatment scenario", {
  history <- natural_history(test_model_natural_history(), t_max = t_max, t_diag = t_diag, scenarios = test_scenarios)
  n_post <- function(scenario) {
    metas <- history[history$scenario == scenario & history$tumor_type == "meta", ]
    length(unique(metas$tumor_id[metas$birth_time > metas$t_diag]))
  }

  expect_equal(levels(history$scenario), names(test_scenarios))
  expect_gt(n_post("untreated"), 0)
  expect_equal(n_post("resection"), 0)
  expect_gt(n_post("partial"), n_post("resection"))
  expect_lt(n_post("partial"), n_post("untreated"))
})

test_that("natural_history PT follows the resection", {
  history <- natural_history(test_model_natural_history(), t_max = t_max, t_diag = t_diag, scenarios = test_scenarios)
  pt_after <- function(scenario) {
    history$size[history$scenario == scenario & history$tumor_type == "PT" & history$time > history$t_diag]
  }
  size_diag <- history$size[history$scenario == "untreated" & history$tumor_type == "PT" & history$phase == "pre"]
  size_diag <- size_diag[length(size_diag)]

  expect_true(all(pt_after("resection") == 0))
  expect_equal(pt_after("partial"), rep(0.05 * size_diag, length(pt_after("partial"))))
})

test_that("natural_history validates scenarios", {
  model <- test_model_natural_history()

  expect_error(natural_history(model, t_max = t_max, t_diag = t_diag, scenarios = list(identity)), class = "err_validation")
  expect_error(natural_history(model, t_max = t_max, t_diag = t_diag, scenarios = list(a = identity, a = identity)), class = "err_validation")
  expect_error(natural_history(model, t_max = t_max, t_diag = t_diag, scenarios = list(a = 1)), class = "err_validation")
  expect_error(natural_history(model, t_max = t_max, t_diag = t_diag, scenarios = list(a = function(m) 1)), class = "err_validation")
  expect_error(natural_history(model, t_max = "a", t_diag = t_diag), class = "err_invalid_arg")
})

# --- plot_natural_history ---

test_that("plot_natural_history draws every PT and the metastases of one scenario", {
  model <- test_model_natural_history()
  history <- natural_history(model, t_max = t_max, t_diag = t_diag, scenarios = test_scenarios)

  p <- plot_natural_history(model, t_max = t_max, t_diag = t_diag, scenarios = test_scenarios)
  lines <- p$data

  expect_s3_class(p, "ggplot")
  expect_s3_class(p$facet, "FacetNull")
  expect_setequal(as.character(unique(lines$scenario[lines$tumor_type == "PT"])), names(test_scenarios))
  expect_equal(as.character(unique(lines$scenario[lines$tumor_type == "meta"])), "untreated")
  expect_equal(
    length(unique(lines$tumor_id[lines$tumor_type == "meta"])),
    max(history$tumor_id[history$scenario == "untreated"])
  )
})

test_that("plot_natural_history makes one panel per seeding scenario", {
  model <- test_model_natural_history()

  p <- plot_natural_history(model, t_max = t_max, t_diag = t_diag, scenarios = test_scenarios, seeding = names(test_scenarios))

  post_metas <- p$data[p$data$tumor_type == "meta" & p$data$birth_time > p$data$t_diag, ]

  expect_s3_class(p$facet, "FacetWrap")
  expect_setequal(as.character(unique(p$data$scenario)), names(test_scenarios))
  expect_setequal(as.character(unique(post_metas$scenario)), c("untreated", "partial"))
})

test_that("plot_natural_history draws the PT before diagnosis in every panel", {
  p <- plot_natural_history(test_model_natural_history(), t_max = t_max, t_diag = t_diag, scenarios = test_scenarios, seeding = names(test_scenarios))
  pt_pre <- p$data[p$data$tumor_type == "PT" & p$data$phase == "pre", ]

  expect_setequal(as.character(unique(pt_pre$scenario)), names(test_scenarios))
})

test_that("plot_natural_history draws one seeding arrow per metastasis, typed by its birth", {
  model <- test_model_natural_history()
  history <- natural_history(model, t_max = t_max, t_diag = t_diag)
  metas <- history[history$tumor_type == "meta" & !duplicated(history$tumor_id), ]

  p <- plot_natural_history(model, t_max = t_max, t_diag = t_diag)
  arrows <- p$layers[[which(purrr::map_lgl(p$layers, function(l) inherits(l$geom, "GeomSegment")))]]$data

  expect_equal(nrow(arrows), nrow(metas))
  expect_equal(as.character(arrows$phase), ifelse(metas$birth_time <= t_diag, "pre", "post"))
})

test_that("plot_natural_history draws a resected tumor down to the lower size limit", {
  p <- plot_natural_history(test_model_natural_history(), t_max = t_max, t_diag = t_diag, scenarios = test_scenarios, size_limits = c(0.5, NA))
  resected <- p$data[p$data$scenario == "resection" & p$data$tumor_type == "PT" & p$data$phase == "post", ]

  expect_equal(nrow(resected), 2)
  expect_equal(resected$size[2], 0.5)
})

test_that("plot_natural_history draws the seeding arrows only when asked", {
  model <- test_model_natural_history()
  n_segments <- function(p) sum(purrr::map_lgl(p$layers, function(l) inherits(l$geom, "GeomSegment")))

  expect_equal(n_segments(plot_natural_history(model, t_max = t_max, t_diag = t_diag)), 1)
  expect_equal(n_segments(plot_natural_history(model, t_max = t_max, t_diag = t_diag, show_seeding = FALSE)), 0)
})

test_that("plot_natural_history validates seeding", {
  expect_error(
    plot_natural_history(test_model_natural_history(), t_max = t_max, t_diag = t_diag, seeding = "unknown"),
    class = "err_validation"
  )
})
