## The default settings of a sampler
str(applySettingsDefault(sampler = "DEzs"))

## Given settings are kept, missing ones get their default; with check = TRUE,
## a message lists the settings that the sampler does not use
settings <- applySettingsDefault(settings = list(iterations = 5000, pSnooker = 0.2),
                                 sampler = "Metropolis", check = TRUE)
settings$iterations
settings$adapt
