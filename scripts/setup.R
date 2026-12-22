# Shared setup for all study scripts ---------------------------------------
# Start R in the directory containing run_all.R. Packages are installed once
# with renv::restore() as described in the README.
root <- getwd()
if (!file.exists("scripts/setup.R")) stop("Open the study project at its root.")
if (!identical(Sys.getenv("RENV_PROJECT"), root)) source(".Rprofile")

# These packages handle tables, dates, plots and multi-panel figures.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

# Keep all generated products separate from the measurements.
build <- file.path(root, "output")
tables <- file.path(build, "data", "plant")
model_dir <- file.path(build, "models")
for (folder in c("main", "si", "models", "data", "data/water", "data/plant",
                 "data/observed", "si/tables", "si/note_s1")) {
  dir.create(file.path(build, folder), recursive = TRUE, showWarnings = FALSE)
}

# A missing table should tell the reader which earlier step to run.
read_table_file <- function(folder, name, step) {
  path <- file.path(folder, paste0(name, ".csv"))
  if (!file.exists(path)) stop("Missing ", path, ". ", step, call. = FALSE)
  read_csv(path, show_col_types = FALSE, progress = FALSE)
}

read_clean <- function(name) {
  read_table_file("data/clean", name, "Check the cleaned data supplied with the project.")
}

read_observed <- function(name) {
  derived <- c("tree_growth", "tree_phenology_transitions", "tree_senescence", "tree_condition")
  if (!name %in% derived) return(read_clean(name))
  read_table_file(file.path(build, "data/observed"), name, "Run scripts/01_prepare.R first.")
}

# Use the same scales and fonts for all species and figures.
options(device = function(...) grDevices::pdf(file = NULL, ...))
source("scripts/functions/style.R", local = TRUE)
