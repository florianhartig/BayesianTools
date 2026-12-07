# Regression test for #281 (continuing a one-element mcmcSamplerList)
for (sampler in c("DEzs", "DREAMzs")) {
  testthat::test_that(paste(sampler, "resumes singleton and longer sampler lists"), {
    set.seed(1)
    setup <- createBayesianSetup(
      likelihood = function(x) sum(dnorm(x, log = TRUE)),
      lower = rep(-10, 2),
      upper = rep(10, 2)
    )
    fit <- runMCMC(
      setup, sampler = sampler,
      settings = list(iterations = 30, burnin = 0, nrChains = 1,
                      startValue = 3, message = FALSE)
    )
    testthat::expect_s3_class(fit, "mcmcSampler")

    for (settings in list(NULL, list(iterations = 15, burnin = 0,
                                    message = FALSE))) {
      # A singleton list should resume just like the first entry of a longer list.
      set.seed(2)
      longer <- runMCMC(createMcmcSamplerList(list(fit, fit)), settings = settings)
      set.seed(2)
      singleton <- runMCMC(createMcmcSamplerList(list(fit)), settings = settings)

      testthat::expect_s3_class(singleton, "mcmcSamplerList")
      testthat::expect_length(singleton, 1L)
      testthat::expect_s3_class(longer, "mcmcSamplerList")
      testthat::expect_length(longer, 2L)
      testthat::expect_identical(singleton[[1]]$chain, longer[[1]]$chain)
      testthat::expect_identical(singleton[[1]]$X, longer[[1]]$X)
      testthat::expect_identical(singleton[[1]]$Z, longer[[1]]$Z)

      for (output in list(singleton, longer)) {
        for (i in seq_along(output)) {
          testthat::expect_s3_class(output[[i]], "mcmcSampler")
          for (j in seq_along(fit$chain)) {
            before <- as.matrix(fit$chain[[j]])
            after <- as.matrix(output[[i]]$chain[[j]])
            testthat::expect_gt(nrow(after), nrow(before))
            testthat::expect_identical(
              unname(after[seq_len(nrow(before)), , drop = FALSE]), unname(before)
            )
          }
        }
      }
    }
  })
}

# #302: a list restart dropped NULL settings, and settings$Z then matched ZupdateFrequency
testthat::test_that("DREAMzs restart via a sampler list equals a direct restart", {
  set.seed(1)
  setup <- createBayesianSetup(
    likelihood = function(x) sum(dnorm(x, log = TRUE)),
    lower = rep(-10, 2), upper = rep(10, 2)
  )
  fit <- runMCMC(setup, sampler = "DREAMzs",
                 settings = list(iterations = 300, startValue = 3, message = FALSE))
  cont <- list(iterations = 150, message = FALSE)

  set.seed(2)
  direct <- runMCMC(fit, settings = cont)
  set.seed(2)
  viaList <- runMCMC(createMcmcSamplerList(list(fit)), settings = cont)

  testthat::expect_identical(viaList[[1]]$chain, direct$chain)
  testthat::expect_true("Z" %in% names(viaList[[1]]$settings))
  testthat::expect_true("Z" %in% names(runMCMC(fit)$settings))
})
