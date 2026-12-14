test_that("extreme truncated draws stay in the requested tail", {
  set.seed(5)
  for (a in c(10, -41)) {
    x <- RTN(100, a, a + 1)
    expect_true(all(x > a & x < a + 1))
  }
})
