library(testthat)

if (dir.exists("tests/testthat")) {
  test_dir("tests/testthat")
} else {
  test_dir("testthat")
}
