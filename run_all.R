# Robinia addition, water supply and stand composition ---------------------
#
# Open alien_invasion.Rproj and run this file from the top.
# The first section checks the package versions and the cleaned measurements.
# Sections 2 and 3 calculate growth and fit all 35 models.
# Once the models exist, rerun any figure script directly to change its layout.
# All generated files go into output/. Nothing here publishes files to GitHub.


# 1. Check the R environment and inputs ------------------------------------

# RStudio loads the project automatically. Command-line runs may skip it.
if (!file.exists("renv.lock")) stop("Start R in the study directory.")
if (!identical(Sys.getenv("RENV_PROJECT"), getwd()) || !"renv" %in% loadedNamespaces()) {
  source(".Rprofile")
}

# The lockfile lists the R and package versions used for the paper.
lock <- renv::lockfile_read("renv.lock")
if (as.character(getRversion()) != lock$R$Version) {
  stop("This study uses R ", lock$R$Version, ". Check the README before continuing.")
}

# Restore missing or different packages in the project library.
renv::restore(prompt = FALSE)

# Verify recommended packages supplied by R as well as installed packages.
expected <- vapply(lock$Packages, function(x) x$Version, character(1))
installed <- installed.packages(noCache = TRUE)
versions <- installed[match(names(expected), installed[, "Package"]), "Version"]
if (anyNA(versions) || any(versions != expected)) {
  stop("Check the project library with renv::status().")
}

# List the inputs up front so a missing table is caught before fitting models.
# This check also matches tree IDs to containers and checks the dates.
inputs <- new.env(parent = globalenv())
source("scripts/check_inputs.R", local = inputs)
paths <- inputs$paths

# Record what this run used. The files make comparisons between runs easier.
dir.create("output", showWarnings = FALSE)
write.csv(data.frame(package = names(expected), version = unname(versions)),
          "output/software_versions.csv", row.names = FALSE)
write.csv(data.frame(file = paths, md5 = unname(tools::md5sum(paths))),
          "output/input_files.csv", row.names = FALSE)

# Each step gets its own workspace. It reads saved inputs explicitly, so the
# same script can be run by itself in RStudio once its prerequisites exist.
run_step <- function(path) {
  message("\nRunning ", path)
  source(path, local = new.env(parent = globalenv()), encoding = "UTF-8")
  invisible(NULL)
}


# 2. Calculate responses from individual measurements ----------------------

# Pair height and diameter readings, estimate shoot mass and calculate growth.
# Also prepare spring stages, vitality and the percentage of green foliage.
run_step("scripts/01_prepare.R")


# 3. Fit the models and save treatment estimates ----------------------------

# One soil water model gives the trajectories and the two periods in Fig. 2.
run_step("scripts/models/02_soil_water.R")

# Fit each plant response separately for beech and oak (32 models).
# This is the longest step. See the console for the current species and trait.
run_step("scripts/models/03_plants.R")

# Two additional models compare root mass at the same shoot mass (Fig. S8).
run_step("scripts/models/04_root_mass.R")


# 4. Draw the main figures -------------------------------------------------

# Figure 1 is supplied artwork. The data figures start with Figure 2.
run_step("scripts/figures/main/fig_02.R")  # Weather and soil water
run_step("scripts/figures/main/fig_03.R")  # Observed growth and quantum yield
run_step("scripts/figures/main/fig_04.R")  # Overall treatment effects
run_step("scripts/figures/main/fig_05.R")  # Treatment effects by date
run_step("scripts/figures/main/fig_06.R")  # Quantum yield and soil water


# 5. Draw the supplementary figures ---------------------------------------

run_step("scripts/figures/supplementary/fig_s1.R")   # Measurement schedule
run_step("scripts/figures/supplementary/fig_s2.R")   # Soil water potential
run_step("scripts/figures/supplementary/fig_s3.R")   # Robinia growth and condition
run_step("scripts/figures/supplementary/fig_s4.R")   # Allometry against harvest
run_step("scripts/figures/supplementary/fig_s5.R")   # Height and diameter
run_step("scripts/figures/supplementary/fig_s6.R")   # Effects on growth measures
run_step("scripts/figures/supplementary/fig_s7.R")   # Harvested biomass
run_step("scripts/figures/supplementary/fig_s8.R")   # Roots at equal shoot mass
run_step("scripts/figures/supplementary/fig_s9.R")   # Physiology and senescence
run_step("scripts/figures/supplementary/fig_s10.R")  # Spring phenology

# The photographs in Figure S11 appear in the published supplement.
run_step("scripts/figures/supplementary/fig_s12.R")  # Direct physiological effects
run_step("scripts/figures/supplementary/fig_s13.R")  # Growth and quantum yield interactions
run_step("scripts/figures/supplementary/fig_s14.R")  # Physiological interactions


# 6. Generate Table S1 and the soil comparisons in Note S1 ----------------

run_step("scripts/tables/table_s1.R")               # R² and prediction errors
run_step("scripts/tables/note_s1.R")                # Soil differences and intervals
run_step("scripts/figures/supplementary/fig_n1.R")  # Soil interaction heatmap

# Check the files just produced and report the output folder.
run_step("scripts/check_results.R")
message("\nFinished. Open ", normalizePath("output"), " to see the results.")
