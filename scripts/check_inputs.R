# Inspect the cleaned measurements before starting any model fits.
# The first line of each table must list the expected columns in order.

columns <- list(
  meta_box = "boxlabel precipitation robinia soiltype culture species_mix",
  meta_tree = "tree_id treelabel species boxlabel",
  box_soilwater = "boxlabel date swc",
  swp_daily = "boxlabel date accepted_records swp_kpa",
  harvest_masses = "tree_id shoot_biomass root_biomass",
  spring_dates = "tree_id Stage1 Stage2 Stage3 Stage4",
  tree_growth = "tree_id date field value",
  tree_chlorophyll = "tree_id date chl",
  tree_quantum_yield = "tree_id date qy",
  tree_condition = "tree_id date score",
  tree_senescence = "tree_id date percent_senesced chl1 chl2"
)

# The eleven tables above are required for the models and soil-water plots.
paths <- file.path("data/clean", paste0(names(columns), ".csv"))
missing <- paths[!file.exists(paths)]
if (length(missing)) stop("Missing measurements: ", paste(missing, collapse = ", "))

# Inspect one table at a time so an error identifies the file to check.
read_measurements <- function(name) {
  filename <- file.path("data/clean", paste0(name, ".csv"))
  data <- read.csv(filename, na.strings = c("", "NA"))
  expected <- strsplit(columns[[name]], " ", fixed = TRUE)[[1]]
  if (!identical(names(data), expected)) stop("Check column names in ", filename)
  if ("date" %in% names(data) && anyNA(as.Date(data$date))) {
    stop("Check measurement dates in ", filename)
  }
  data
}

# Every measured tree belongs to one container in the planting plan.
boxes <- read_measurements("meta_box")
trees <- read_measurements("meta_tree")
stopifnot(
  nrow(boxes) == 72L, !anyDuplicated(boxes$boxlabel),
  nrow(trees) == 792L, !anyDuplicated(trees$tree_id),
  all(trees$boxlabel %in% boxes$boxlabel)
)

# The key is a tree or a container, plus the date for repeated measurements.
# For growth, height and diameter can both occur on the same date.
for (name in setdiff(names(columns), c("meta_box", "meta_tree"))) {
  data <- read_measurements(name)
  if ("tree_id" %in% names(data) && !all(data$tree_id %in% trees$tree_id)) {
    stop("Unknown tree in ", name)
  }
  if ("boxlabel" %in% names(data) && !all(data$boxlabel %in% boxes$boxlabel)) {
    stop("Unknown container in ", name)
  }
  key <- intersect(names(data), c("tree_id", "boxlabel", "date", "field"))
  if (anyDuplicated(data[key])) stop("Duplicate measurement in ", name)
}

# Check the weather series for Figure 2 and include it in the input log.
source("scripts/functions/weather.R", local = TRUE)
weather <- read_weather()
paths <- c(paths, weather_path)
