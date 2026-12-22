# Link each tree to its container and assigned treatments.
figure_dir <- file.path(build, "si")
data_dir <- file.path(build, "data/observed")
save_data <- function(x, name) {
  write_csv(x, file.path(data_dir, paste0(name, ".csv")))
}

# Join the tree and container records ----

# Robinia can occur alongside either native monoculture or the mixed native stand.
metadata <- read_observed("meta_tree") |>
  left_join(read_observed("meta_box"), by = "boxlabel", relationship = "many-to-one") |>
  mutate(
    native_stand = case_when(
      culture == "mixed" ~ "mixed",
      startsWith(species_mix, "fagus") ~ "fagus",
      startsWith(species_mix, "quercus") ~ "quercus"
    ),
    # The first part of the container name identifies its block.
    block = sub("-.*", "", boxlabel),
    roof_group = sub("-[^-]+$", "", boxlabel)
  )

stopifnot(!anyNA(metadata), nrow(metadata) == 792)
