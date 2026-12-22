# Keep renv's links to base R packages local to this project as well.
if (!nzchar(Sys.getenv("RENV_PATHS_SANDBOX"))) {
  Sys.setenv(RENV_PATHS_SANDBOX = file.path(getwd(), "renv", "sandbox"))
}
source("renv/activate.R")
