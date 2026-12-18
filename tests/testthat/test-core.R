test_that("cutoff matches exact binomial rejection threshold", {
  k <- cutoff(0.01)
  expect_equal(k, 8)
  for (j in 1:40) {
    expect_equal(stats::binom.test(j, j, 0.5)$p.value <= 0.01, j >= k)
  }
})

test_that("mix_power boundary cases and exchange identity hold", {
  expect_equal(mix_power(10, 10, 0, 1, k = 8), 1)
  expect_equal(mix_power(7, 7, 1, 0, k = 8), 0)

  ex <- exchange(30, 0, p = 0.30, g = 0.20, k = 8)
  expect_lt(abs(ex$formula - ex$direct), 1e-12)
})

test_that("break_even inverts mix_power accurately", {
  g_star <- break_even(20, 20, p = 0.44, k = 8, t = 0.80)
  expect_lt(abs(mix_power(20, 20, 0.44, g_star, k = 8) - 0.80), 1e-10)
})

test_that("general_power reduces to tailB when control positivity is zero", {
  expect_lt(max(abs(general_power(50, 0.44, 0, a = 0.01) - tailB(1:50, 0.44, k = 8))), 1e-12)
})

test_that("joint_power preserves nested and marginal binomial probabilities", {
  J <- joint_power(100, c(0.56, 0.33, 0, 0.11), k = 9)
  expect_lt(max(abs(J[, "both"] - tailB(1:100, 0.11, k = 9))), 1e-11)
  expect_lt(max(abs(J[, "either"] - tailB(1:100, 0.44, k = 9))), 1e-11)
})
