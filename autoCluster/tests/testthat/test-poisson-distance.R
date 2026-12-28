test_that("unit-weight Poisson distances match the weighted calculation", {
  set.seed(1835)
  for (n in c(63L, 64L, 65L, 127L, 256L)) {
    y <- matrix(as.double(rpois(8L*n, 12)), n, 8L)
    y[1:6, 7] <- 0
    y[, 8] <- y[, 1]
    size <- c(colSums(y)[1:6], 1e-3, sum(y[, 1]))
    scalar <- poissondist_cpp(y, rep(1, n), size, 1L)
    fast <- poissondist_cpp(y, 1, size, 1L)
    expect_equal(fast, scalar, tolerance = 1e-12)
    expect_identical(fast, poissondist_cpp(y, 1, size, 2L))
    expect_true(all(fast >= 0))
    y[1, 1] <- NA_real_
    expect_identical(poissondist_cpp(y, 1, size, 1L),
                     poissondist_cpp(y, rep(1, n), size, 1L))
  }
})
