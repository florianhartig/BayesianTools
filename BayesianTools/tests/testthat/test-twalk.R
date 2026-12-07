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

test_that("Twalk hop moves sample a standard normal (#291)", {
  set.seed(1)
  bs <- createBayesianSetup(function(x) dnorm(x, log = TRUE), lower = -10, upper = 10)
  out <- runMCMC(bs, "Twalk", list(iterations = 20000, Ptrav = 0, Pwalk = 0,
                                    Pblow = 0, message = FALSE))
  x <- getSample(out, start = 1000)[, 1]
  expect_equal(mean(x), 0, tolerance = 0.3)
  expect_equal(sd(x), 1, tolerance = 0.1) # was 2.6 with the wrong hop density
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
