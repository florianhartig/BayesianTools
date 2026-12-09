context("Test Settings Default")

skip_on_cran()
skip_on_ci()

set.seed(1)
library(BayesianTools)

test_that("Default works in principle",{
  settings <- list(iterations = 20000, adapt = T, DRlevels = 2, optimize = T, burnin=1000, adaptationInterval=10)
  x = applySettingsDefault(settings = settings, sampler = "Metropolis", check = FALSE)
  expect_type(x, "list")
  applySettingsDefault(settings = settings, sampler = "Metropolis", check = TRUE)
  }
)



test_that("Wrong inputs are caught",{
  skip_on_cran()

  #####################
  # Adaptation before burnin 
  
  settings <- list(iterations = 20000, adapt = T, DRlevels = 2, optimize = T, burnin=7000, adaptationInterval=10)  
  
  # burnin >= adaptationNotBefore is checked when a new adaptive run is created (test-recording.R),
  # because a continued run may have a burn-in beyond adaptationNotBefore
  expect_type(applySettingsDefault(settings = settings, sampler = "Metropolis"), "list")
  
  # should not throw an error if the sampler doesn't adapt 
  applySettingsDefault(settings = settings, sampler = "DE")    

  
  #####################
  # Burnin larger than iterations
  
  settings <- list(iterations = 2000, adapt = T, DRlevels = 2, optimize = T, burnin=2500, adaptationInterval=10)  
  
  expect_error( applySettingsDefault(settings = settings, sampler = "Metropolis") )
  expect_error( applySettingsDefault(settings = settings, sampler = "DE") )  
  


  
  
  
  
  
}
)



