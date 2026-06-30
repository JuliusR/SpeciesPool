# Regression test for SpeciesPool() species-list cutoff selection.
#
# For each cutoff, sp.pool.list should be sized by the matching estimator
# column in the SpeciesPool() result.

suppressPackageStartupMessages({
  library(SpeciesPool)
  library(sp)
})

presence_absence <- rbind(
  p2 = c(1, 1, 0, 0),
  p10 = c(1, 0, 1, 0),
  p1 = c(0, 1, 1, 1),
  p3 = c(1, 1, 1, 0)
)
colnames(presence_absence) <- c("a", "b", "c", "d")

input_data <- as.data.frame(as.table(presence_absence), stringsAsFactors = FALSE)
input_data <- input_data[input_data$Freq > 0, ]
names(input_data) <- c("RELEVE", "SPECIES", "cover")

mij_input <- as.data.frame(as.table(presence_absence), stringsAsFactors = FALSE)
names(mij_input) <- c("RELEVE", "SPECIES", "cover")
Mij <- Mij.calc_binary_input(mij_input, verbose = FALSE)

coords <- SpatialPointsDataFrame(
  coords = data.frame(
    lon = c(0, 0.001, 0.002, 0.003),
    lat = c(0, 0, 0, 0)
  ),
  data = data.frame(
    id = c("p2", "p10", "p1", "p3"),
    area = c(20, 100, 10, 30),
    stringsAsFactors = FALSE
  ),
  proj4string = CRS("+proj=longlat +datum=WGS84")
)

run_cutoff <- function(cutoff) {
  SpeciesPool(
    input.data = input_data,
    coords = coords,
    Mij = Mij,
    rows = 1,
    t.radius = 1000000,
    t.bray = 1,
    t.plot.number = 3L,
    cutoff = cutoff,
    verbose = FALSE,
    species.list = TRUE,
    lonlat = TRUE
  )
}

iChao2_result <- run_cutoff("iChao2")
gompertz_result <- run_cutoff("Gompertz")
factor_gompertz_result <- run_cutoff(factor("Gompertz"))

actual <- nrow(iChao2_result$sp.pool.list[[1]])
expected <- round(as.numeric(iChao2_result$iChao2[1]))
if (actual != expected) {
  stop("iChao2 species list should use the iChao2 column for its size.")
}

actual <- nrow(gompertz_result$sp.pool.list[[1]])
expected <- round(as.numeric(gompertz_result$gomp.Asym[1]))
if (actual != expected) {
  stop("Gompertz species list should use the gomp.Asym column for its size.")
}

actual <- nrow(factor_gompertz_result$sp.pool.list[[1]])
expected <- round(as.numeric(factor_gompertz_result$gomp.Asym[1]))
if (actual != expected) {
  stop("Factor-valued Gompertz cutoff should use the gomp.Asym column for its size.")
}

legacy_michaelis <- try(run_cutoff("Michaelis"), silent = TRUE)
if (!inherits(legacy_michaelis, "try-error")) {
  stop('Legacy cutoff = "Michaelis" should stop instead of silently choosing an estimator.')
}
if (!grepl('cutoff = "Michaelis" is rejected', legacy_michaelis, fixed = TRUE)) {
  stop('Legacy cutoff = "Michaelis" error should explain the migration path.')
}

legacy_michaelis_factor <- try(run_cutoff(factor("Michaelis")), silent = TRUE)
if (!inherits(legacy_michaelis_factor, "try-error")) {
  stop('Legacy factor cutoff = "Michaelis" should stop instead of silently choosing an estimator.')
}
if (!grepl('cutoff = "Michaelis" is rejected', legacy_michaelis_factor, fixed = TRUE)) {
  stop('Legacy factor cutoff = "Michaelis" error should explain the migration path.')
}

michaelis_menten_result <- run_cutoff("Michaelis-Menten")
asymptotic_result <- run_cutoff("Asymptotic")

michaelis_round <- round(as.numeric(michaelis_menten_result$mm.Vm[1]))
asymp_round <- round(as.numeric(asymptotic_result$Asymp[1]))
if (michaelis_round == asymp_round) {
  stop("Test fixture no longer distinguishes Michaelis-Menten from Asymp.")
}

actual <- nrow(michaelis_menten_result$sp.pool.list[[1]])
expected <- michaelis_round
if (actual != expected) {
  stop(
    paste(
      "Michaelis-Menten species list should use the mm.Vm column for its size.",
      paste("Expected rows:", expected),
      paste("Actual rows:", actual),
      sep = "\n"
    )
  )
}

actual <- nrow(asymptotic_result$sp.pool.list[[1]])
expected <- asymp_round
if (actual != expected) {
  stop("Asymptotic species list should use the Asymp column for its size.")
}

multi_cutoff <- try(run_cutoff(c("iChao2", "Gompertz")), silent = TRUE)
if (!inherits(multi_cutoff, "try-error")) {
  stop("Explicit multi-value cutoff should stop instead of silently using the default.")
}
if (!grepl("cutoff should be a single value", multi_cutoff, fixed = TRUE)) {
  stop("Explicit multi-value cutoff error should explain that cutoff is scalar.")
}

empty_cutoff <- try(run_cutoff(character(0)), silent = TRUE)
if (!inherits(empty_cutoff, "try-error")) {
  stop("Empty cutoff should stop instead of failing with a base R condition.")
}
if (!grepl("cutoff should be a single value", empty_cutoff, fixed = TRUE)) {
  stop("Empty cutoff error should explain that cutoff is scalar.")
}
