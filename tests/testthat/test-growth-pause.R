# Gompertz growth with a pause between two clinical times (e.g. a treatment
# that stops metastatic growth): the growth clock stops during the pause.

pause_param <- c(alpha = 0.03, K = 1e12, pause_start = 20, pause_end = 140)
plain_param <- c(alpha = 0.03, K = 1e12)
pause_growth <- Growth_Gompertz_pause_alpha_K(c(1, 2, 3, 4))
plain_growth <- Growth_Gompertz_alpha_K(c(1, 2))
t_diag <- 1000

test_that("growth stops during the pause and resumes shifted by its length", {
  birth <- 600  # simulation time: 400 days before diagnosis
  ages <- c(100, 420, 450, 540, 700)  # before / during / during / after / after the pause
  # Pause in age coordinates: [20 + 1000 - 600, 140 + 1000 - 600] = [420, 540].
  effective <- c(100, 420, 420, 420, 580)
  expect_equal(growth(pause_growth, ages, birth_time = birth, t_diag = t_diag, param = pause_param),
               growth(plain_growth, effective, param = plain_param))
})

test_that("time to reach a size adds the pause when the size is reached after it starts", {
  birth <- 600
  V <- growth(plain_growth, c(300, 600), param = plain_param)  # reached at age 300 / 600 without pause
  expect_equal(time_to_growth(pause_growth, V, birth_time = birth, t_diag = t_diag, param = pause_param),
               c(300, 600 + 120))
  # Inverse of the growth.
  ages <- c(100, 600, 900)
  expect_equal(time_to_growth(pause_growth, growth(pause_growth, ages, birth_time = birth, t_diag = t_diag, param = pause_param),
                              birth_time = birth, t_diag = t_diag, param = pause_param), ages, tolerance = 1e-8)
})

test_that("a metastasis born during the pause only starts growing at its end", {
  birth <- 1050  # clinical time 50, inside [20, 140]
  expect_equal(growth(pause_growth, 200, birth_time = birth, t_diag = t_diag, param = pause_param),
               growth(plain_growth, 200 - 90, param = plain_param))
  V <- growth(plain_growth, 50, param = plain_param)
  expect_equal(time_to_growth(pause_growth, V, birth_time = birth, t_diag = t_diag, param = pause_param), 50 + 90)
})

test_that("no pause when t_diag is unknown (computing the age of the PT)", {
  expect_equal(growth(pause_growth, 700, birth_time = 0, t_diag = -1, param = pause_param),
               growth(plain_growth, 700, param = plain_param))
  expect_equal(time_to_growth(pause_growth, 1e9, birth_time = 0, t_diag = -1, param = pause_param),
               time_to_growth(plain_growth, 1e9, param = plain_param))
})
