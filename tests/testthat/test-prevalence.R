test_that("Clopper-Pearson agrees with stats::binom.test", {
  for (n in c(1, 5, 10, 100, 666)) {
    for (k in unique(round(c(0, 1, 2, n / 2, n - 1, n)))) {
      if (k < 0 || k > n) next
      ours <- clopper_pearson(k, n)
      theirs <- stats::binom.test(k, n, conf.level = 0.95)$conf.int
      expect_equal(ours$ci_low, theirs[1], tolerance = 1e-12,
                   info = sprintf("k=%d n=%d lower", k, n))
      expect_equal(ours$ci_high, theirs[2], tolerance = 1e-12,
                   info = sprintf("k=%d n=%d upper", k, n))
    }
  }
})

test_that("the boundary and zero cases match the values worked out by hand", {
  # 0/100: two-sided upper is 1-(alpha/2)^(1/n), one-sided is 1-alpha^(1/n)
  z <- clopper_pearson(0, 100)
  expect_equal(z$ci_low, 0)
  expect_equal(z$ci_high, 1 - (0.025)^(1 / 100), tolerance = 1e-12)
  expect_equal(z$ci_high, 0.03621669, tolerance = 1e-7)
  expect_equal(zero_upper_one_sided(100), 1 - 0.05^(1 / 100), tolerance = 1e-12)
  expect_equal(zero_upper_one_sided(100), 0.02951305, tolerance = 1e-7)
  # the two are different quantities and must not be confused
  expect_true(zero_upper_one_sided(100) < z$ci_high)
  # k = n
  f <- clopper_pearson(10, 10)
  expect_equal(f$ci_low, 0.025^(1 / 10), tolerance = 1e-12)
  expect_equal(f$ci_high, 1)
})

test_that("no interval is produced where one would be meaningless", {
  expect_true(is.na(clopper_pearson(0, 0)$ci_low))
  expect_true(is.na(clopper_pearson(NA, 100)$ci_low))
  expect_true(is.na(clopper_pearson(5, NA)$ci_high))
  expect_true(is.na(zero_upper_one_sided(0)))
  expect_error(clopper_pearson(5, 3), "0 <= k <= n")
  expect_error(clopper_pearson(1, 10, conf_level = 0), "strictly between")
  expect_error(clopper_pearson(1, 10, conf_level = 1), "strictly between")
  expect_error(clopper_pearson(1, 10, conf_level = NA), "strictly between")
})

test_that("donor sets round-trip and deduplicate", {
  expect_equal(decode_donor_set(encode_donor_set(c(5L, 1L, 5L, 3L))),
               c(1L, 3L, 5L))
  expect_equal(encode_donor_set(integer(0)), "")
  expect_equal(decode_donor_set(""), integer(0))
  expect_equal(decode_donor_set(NA_character_), integer(0))
})
