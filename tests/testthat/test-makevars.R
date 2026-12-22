# Tests guarding src/Makevars against drift from the actual source tree

test_that("Makevars OBJECTS list matches the actual .cpp files in src/", {
  # src/Makevars lists its objects explicitly ($(wildcard) is a non-portable GNU Make extension), so a .cpp file missing from OBJECTS would silently not be compiled.
  # Skipped against an installed package, which does not ship src/.
  makevars_path <- testthat::test_path("..", "..", "src", "Makevars")
  skip_if_not(
    file.exists(makevars_path),
    "src/Makevars not available (not running against the source tree)"
  )

  src_dir <- dirname(makevars_path)
  makevars_lines <- readLines(makevars_path)

  objects_start <- grep("^OBJECTS\\s*=", makevars_lines)
  expect_length(objects_start, 1)

  # Collect the OBJECTS = ... continuation block (lines ending in "\")
  block_end <- objects_start
  while (grepl("\\\\\\s*$", makevars_lines[block_end])) {
    block_end <- block_end + 1
  }
  block <- paste(makevars_lines[objects_start:block_end], collapse = " ")

  declared_objects <- strsplit(sub("^OBJECTS\\s*=\\s*", "", block), "[\\\\[:space:]]+")[[1]]
  declared_objects <- declared_objects[nzchar(declared_objects)]
  declared_sources <- sub("\\.o$", ".cpp", declared_objects)

  actual_sources <- list.files(src_dir, pattern = "\\.cpp$", recursive = TRUE)

  missing_from_makevars <- setdiff(actual_sources, declared_sources)
  missing_from_disk <- setdiff(declared_sources, actual_sources)

  expect_equal(
    missing_from_makevars, character(0),
    info = paste(
      ".cpp files present in src/ but not listed in Makevars' OBJECTS -- they",
      "will silently not be compiled:",
      paste(missing_from_makevars, collapse = ", ")
    )
  )
  expect_equal(
    missing_from_disk, character(0),
    info = paste(
      "Makevars' OBJECTS references .cpp files that no longer exist on disk:",
      paste(missing_from_disk, collapse = ", ")
    )
  )
})
