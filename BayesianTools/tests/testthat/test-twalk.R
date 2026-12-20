context("Twalk sampler")

library(BayesianTools)

test_that("Twalk Gfun equals the negative log density of the hop and blow proposals (#291)", {
  x <- c(0.3, -1.2, 2, 0.5, 1.1)
  x2 <- c(1.5, 0.4, -0.7, 0.9, 2.3)
  pSel <- c(TRUE, FALSE, TRUE, TRUE, FALSE)
  h <- c(0.9, -1.2, 1.4, 0.2, 1.1) # unselected parameters keep the value of x

  # hop: centred on x, sd = max |x2 - x| over selected parameters / 3
  sigma <- max(pSel * abs(x2 - x)) / 3
  expect_equal(BayesianTools:::Gfun("hop", sum(pSel), pSel, h, x, x2),
               -sum(dnorm(h[pSel], x[pSel], sigma, log = TRUE)))

  # blow: centred on x2, sd = max |x2 - x| over selected parameters
  sigma <- max(pSel * abs(x2 - x))
  expect_equal(BayesianTools:::Gfun("blow", sum(pSel), pSel, h, x, x2),
               -sum(dnorm(h[pSel], x2[pSel], sigma, log = TRUE)))
})

test_that("Twalk restart appends the new samples without a second burn-in (#291)", {
  set.seed(1)
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
  o1 <- runMCMC(bs, "Twalk", list(iterations = 4000, burnin = 1000, message = FALSE))
  o2 <- runMCMC(o1, settings = list(iterations = 2000, message = FALSE))
  expect_equal(nrow(getSample(o1)), 2000)
  expect_equal(nrow(getSample(o2)), 4000)
  for (i in 1:2) expect_equal(unname(o2$chain[[i]][1:1000, ]), unname(o1$chain[[i]][1:1000, ]))
  o3 <- runMCMC(o1) # previous settings: 4000 iterations, burn-in not applied again
  expect_equal(nrow(getSample(o3)), 6000)
})

test_that("Twalk() called directly completes partial settings with the defaults (#350)", {
  set.seed(1)
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2))
  out <- Twalk(bs, settings = list(iterations = 300, message = FALSE))
  expect_equal(nrow(out$chain[[1]]), 150)
  expect_equal(out$settings$Ptrav, applySettingsDefault(sampler = "Twalk")$Ptrav)
  out <- runMCMC(bs, "Twalk", settings = list(iterations = 300, message = FALSE))
  out2 <- Twalk(out, settings = list(iterations = 200, message = FALSE)) # continued run
  expect_equal(nrow(out2$chain[[1]]), 250)
})
