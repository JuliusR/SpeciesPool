# Regression test for SpeciesPool() area ordering.
#
# reshape2::acast() orders SAR matrix rows by plot ID. AREA must be matched to
# that row order, not passed in the original coordinate-table order.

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

Mij <- Mij.calc_binary_input(input_data, verbose = FALSE)

coords_data <- data.frame(
  id = c("p2", "p10", "p1", "p3"),
  area = c(20, 100, 10, 30),
  stringsAsFactors = FALSE
)
coords <- SpatialPointsDataFrame(
  coords = data.frame(
    lon = c(0, 0.001, 0.002, 0.003),
    lat = c(0, 0, 0, 0)
  ),
  data = coords_data,
  proj4string = CRS("+proj=longlat +datum=WGS84")
)

result <- SpeciesPool(
  input.data = input_data,
  coords = coords,
  Mij = Mij,
  rows = 1,
  t.radius = 1000000,
  t.bray = 1,
  t.plot.number = 3L,
  verbose = FALSE,
  species.list = FALSE,
  lonlat = TRUE
)

analysis_matrix <- presence_absence[sort(rownames(presence_absence)), , drop = FALSE]
area_by_plot <- setNames(coords_data$area, coords_data$id)

fit_michaelis_menten <- function(areas) {
  rarefaction <- SAR.IIIb(analysis_matrix, areas, n = 99)
  y <- rarefaction$Pooled.Richness
  x1 <- rarefaction$Sum.area
  coef(nls(y ~ SSmicmen(x1, Vm, K)))[["Vm"]]
}

expected <- fit_michaelis_menten(unname(area_by_plot[rownames(analysis_matrix)]))
positional <- fit_michaelis_menten(coords_data$area)

if (isTRUE(all.equal(expected, positional, tolerance = 1e-8))) {
  stop("Test fixture does not distinguish matched areas from positional areas.")
}

if (!isTRUE(all.equal(result$mm.Vm[[1]], expected, tolerance = 1e-8))) {
  stop("SpeciesPool() should match AREA to SAR matrix rows by plot ID.")
}
