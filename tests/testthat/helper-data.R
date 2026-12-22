# Helper functions for creating test data fixtures
# These are automatically loaded before tests run

# Minimal valid primary tumor data at diagnosis (time = 0)
test_pt_data <- function(size_mm = 15) {
  tibble::tibble(
    tumor_id = 0L,
    time = 0,
    value = diam2cell(size_mm)
  )
}

# Metastasis data at diagnosis
test_meta_data <- function(n = 5, seed = 42) {
  set.seed(seed)
  tibble::tibble(
    tumor_id = seq_len(n),
    time = rep(0, n),
    value = diam2cell(runif(n, 1, 10))
  )
}

# Combined tumor data (PT + metastases)
test_combined_tumor_data <- function(n_meta = 5, seed = 42) {
  dplyr::bind_rows(
    test_pt_data(),
    test_meta_data(n = n_meta, seed = seed)
  )
}

# Time-to-event data
test_tte_data <- function() {
  tibble::tibble(
    event_id = c(1L, 1L, 1L),
    time = c(100, 200, 400),
    event = c(1, 1, 0)
  )
}

# Create a DataIndiv with PT data
test_data_indiv_pt <- function(size_mm = 15) {
  DataIndiv(tumor_data = test_pt_data(size_mm))
}

# Create a DataIndiv with PT and meta data
test_data_indiv_full <- function(n_meta = 5, seed = 42) {
  DataIndiv(tumor_data = test_combined_tumor_data(n_meta, seed))
}
