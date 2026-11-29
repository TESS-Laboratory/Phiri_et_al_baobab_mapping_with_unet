# =============================================================================
# 01_prepare_transfer
# Experiment: site transferability at 0.9 m (July imagery). Four runs:
#     A  trained on Kremetart,  tested on Kremetart   (within-site, out-of-fold)
#     B  trained on Mapungubwe, tested on Mapungubwe  (within-site, out-of-fold)
#     C  trained on Kremetart,  tested on Mapungubwe  (transfer)
#     D  trained on Mapungubwe, tested on Kremetart   (transfer)
#   The same five models per training site serve the within-site run (each
#   tree predicted by the model that never saw its fold) and the transfer run
#   (mean of the five models over the other site).
# Purpose : For each training site, (1) band statistics from that site's
#           0.9 m image only, so nothing from the test site enters training,
#           and (2) the list of that site's 0.9 m chips (made by script 03).
# =============================================================================

library(terra)

# --- setup ---------------------------------------------------

setwd("~/Chafika/Phiri_et_al_baobab_mapping_with_unet/October_2026/") # project folder (same in every script)
settings <- list(
  resolution    = 0.9,                               # the one spatial grain of this experiment (m)
  sites         = c("kremetart", "mapungubwe"),      # each site is used once as the training site
  folder_transfer_data   = file.path("Data", "transfer"),
  folder_transfer_models = file.path("models", "transfer"),
  folder_transfer_out    = file.path("outputs", "transfer"),
  sample_cells  = 200000L                            # pixels sampled for band statistics (as script 01)
)

# =============================================================================
# Main
# =============================================================================
dir.create(settings$folder_transfer_data, recursive = TRUE, showWarnings = FALSE)
terraOptions(progress = 0)
catalogue    <- read.csv(file.path("Data", "imagery", "imagery_catalogue.csv"))
patch_index  <- read.csv(file.path("Data", "patches", "patch_index.csv"))
crowns       <- vect(file.path("Data", "reference", "crowns.gpkg"))
band_names   <- strsplit(catalogue$band_names[1], " ")[[1]]
design_rows  <- list()

for (site in settings$sites) {
  # (1) Band statistics from this site's image only (regular sample, no labels)
  entry <- catalogue[catalogue$site == site & abs(catalogue$resolution - settings$resolution) < 1e-9, ]
  image <- rast(entry$path)
  NAflag(image) <- entry$nodata_value
  set.seed(2026L)
  values <- spatSample(image, min(settings$sample_cells, ncell(image)), method = "regular")
  names(values) <- band_names
  stats <- data.frame(resolution = settings$resolution, band = band_names, band_index = seq_along(band_names),
                      mean = sapply(values, mean, na.rm = TRUE), sd = sapply(values, sd, na.rm = TRUE))
  write.csv(stats, file.path(settings$folder_transfer_data, paste0("band_statistics_", site, ".csv")), row.names = FALSE)
  
  # (2) This site's 0.9 m chips (all chip types made by script 03)
  chips <- patch_index[patch_index$site == site & abs(patch_index$resolution - settings$resolution) < 1e-9, ]
  if (nrow(chips) == 0) stop(site, ": no 0.9 m chips; run script 03 first")
  write.csv(chips, file.path(settings$folder_transfer_data, paste0("chips_", site, ".csv")), row.names = FALSE)
  
  design_rows[[site]] <- data.frame(
    site = site, resolution = settings$resolution,
    reference_baobabs = sum(crowns$site == site & crowns$class == 1),
    chips = nrow(chips), baobab_chips = sum(chips$type == "baobab"),
    negative_chips = sum(chips$type == "negative"), nonbaobab_tree_chips = sum(chips$type == "nonbaobab_tree"))
  message(site, ": ", nrow(chips), " chips; band statistics from ", nrow(values), " pixels")
}
design <- do.call(rbind, design_rows)
write.csv(design, file.path(settings$folder_transfer_data, "transfer_design.csv"), row.names = FALSE)
print(design)
