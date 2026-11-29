# =============================================================================
# 02_prepare_reference_trees_feb_july_16_band
# -----------------------------------------------------------------------------
# PRODUCT: Kremetart 16-band stack: July 8 bands + February 8 bands
# Every file this script writes carries the prefix "feb_july_16_band_" so nothing
# from the July 8-band run is overwritten.
# -----------------------------------------------------------------------------
# Purpose : Prepares the reference data for this image by REUSING the July
#           run's reference products (crowns, negatives, spatial blocks,
#           folds and visited area), so this image is trained and evaluated
#           on exactly the same folds and trees as the July image. Only
#           crowns and negatives that fall on real pixels of this image
#           are kept.
# =============================================================================

library(terra)                                       # vectors and rasters

# --- Settings for this step ---------------------------------------------------
setwd("~/Chafika/Phiri_et_al_baobab_mapping_with_unet/October_2026/") # project folder (same in every script)
prefix <- "feb_july_16_band_"                                # added to every product name
settings <- list(
  folder_ref     = file.path("Data", "reference"),
  folder_outputs = "outputs"
)

# =============================================================================
# Functions
# =============================================================================

# -----------------------------------------------------------------------------
# on_real_pixels(): TRUE for each point that falls on a pixel holding a value
# in every band of the image (not NoData, not outside the image).
# -----------------------------------------------------------------------------
on_real_pixels <- function(points, image) {
  values <- extract(image, points, ID = FALSE)       # one row per point, one column per band
  rowSums(is.na(values)) == 0
}

# =============================================================================
# Main
# =============================================================================
dir.create(settings$folder_ref, recursive = TRUE, showWarnings = FALSE)
dir.create(settings$folder_outputs, recursive = TRUE, showWarnings = FALSE)
terraOptions(progress = 0)

catalogue <- read.csv(file.path("Data", "imagery", paste0(prefix, "imagery_catalogue.csv"))) # this product
july_crowns    <- vect(file.path("Data", "reference", "crowns.gpkg"))         # July run
july_negatives <- vect(file.path("Data", "reference", "negatives.gpkg"))
july_blocks    <- vect(file.path("Data", "reference", "blocks.gpkg"))
july_block_tab <- read.csv(file.path("Data", "reference", "blocks.csv"))
july_areas     <- vect(file.path("Data", "reference", "visited_area.gpkg"))
design         <- read.csv(file.path("Data", "reference", "cv_design.csv"))

sites <- unique(catalogue$site)                      # sites covered by this image
originals <- catalogue[catalogue$resolution == min(catalogue$resolution), ] # 0.3 m image(s)
crowns_all <- list(); negatives_all <- list(); areas_all <- list()

for (site in sites) {
  info  <- originals[originals$site == site, ]
  image <- rast(info$path)
  NAflag(image) <- info$nodata_value
  stopifnot(same.crs(image, crs(july_crowns)))       # same projection as the July products
  
  crowns    <- july_crowns[july_crowns$site == site]
  negatives <- july_negatives[july_negatives$site == site]
  
  # Keep crowns whose centre, and negatives whose point, lie on real pixels
  centres <- vect(cbind(crowns$centre_x, crowns$centre_y), crs = crs(crowns))
  keep_crown <- on_real_pixels(centres, image)
  keep_negative <- if (length(negatives) > 0) on_real_pixels(negatives, image) else logical(0)
  message(site, ": ", sum(keep_crown), " of ", length(crowns), " crowns (",
          sum(crowns$class[keep_crown] == design$target_class), " baobabs) and ",
          sum(keep_negative), " of ", length(negatives), " negatives lie on this image")
  crowns_all[[site]]    <- crowns[keep_crown]
  negatives_all[[site]] <- negatives[keep_negative]
  
  # Visited area: the July one, limited to this image's extent
  area <- crop(july_areas[july_areas$site == site], ext(image))
  area$area_km2 <- expanse(area) / 1e6
  message(site, ": visited area on this image ", round(area$area_km2, 1), " km2")
  areas_all[[site]] <- area
}

crowns    <- do.call(rbind, unname(crowns_all))
negatives <- do.call(rbind, unname(negatives_all))
areas     <- do.call(rbind, unname(areas_all))
blocks    <- july_blocks[july_blocks$site %in% sites]               # same blocks and folds as July
block_tab <- july_block_tab[july_block_tab$site %in% sites, ]

# --- Save (crown_id, fold and block anchors are the July values) ----------------------
writeVector(crowns,    file.path(settings$folder_ref, paste0(prefix, "crowns.gpkg")),       overwrite = TRUE)
writeVector(negatives, file.path(settings$folder_ref, paste0(prefix, "negatives.gpkg")),    overwrite = TRUE)
writeVector(blocks,    file.path(settings$folder_ref, paste0(prefix, "blocks.gpkg")),       overwrite = TRUE)
writeVector(areas,     file.path(settings$folder_ref, paste0(prefix, "visited_area.gpkg")), overwrite = TRUE)
write.csv(block_tab,   file.path(settings$folder_ref, paste0(prefix, "blocks.csv")), row.names = FALSE)
write.csv(design,      file.path(settings$folder_ref, paste0(prefix, "cv_design.csv")), row.names = FALSE)

crown_table <- as.data.frame(crowns); negative_table <- as.data.frame(negatives)
summary_table <- expand.grid(fold = seq_len(design$folds), site = sites)
summary_table$baobabs <- mapply(function(f, s) sum(crown_table$class == 1 & crown_table$fold == f &
                                                     crown_table$site == s), summary_table$fold, summary_table$site)
summary_table$class_2_background <- mapply(function(f, s) sum(crown_table$class == 2 & crown_table$fold == f &
                                                                crown_table$site == s), summary_table$fold, summary_table$site)
summary_table$negatives <- mapply(function(f, s) sum(negative_table$fold == f & negative_table$site == s),
                                  summary_table$fold, summary_table$site)
print(summary_table)
write.csv(summary_table, file.path(settings$folder_outputs, paste0(prefix, "fold_summary.csv")), row.names = FALSE)

# --- Map of folds --------------------------------------------------------------------------
fold_colours <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d")
png(file.path(settings$folder_outputs, paste0(prefix, "fold_maps.png")), width = 1400, height = 1100, res = 150)
par(mfrow = c(1, length(sites)), mar = c(2, 2, 3, 1))
for (site in sites) {
  b <- blocks[blocks$site == site]
  plot(b, col = adjustcolor(fold_colours[b$fold], 0.35), border = "grey60",
       main = paste0(prefix, site, ": spatial blocks (", design$block_size_m, " m) by fold"))
  plot(areas[areas$site == site], col = adjustcolor("grey30", 0.15), border = NA, add = TRUE) # visited area
  site_baobabs   <- crowns[crowns$site == site & crowns$class == 1]
  site_negatives <- negatives[negatives$site == site]
  if (length(site_baobabs) > 0) plot(site_baobabs, add = TRUE, col = "black", border = NA)
  if (length(site_negatives) > 0) plot(site_negatives, add = TRUE, pch = 4, col = "red", cex = 0.7)
  text(centroids(b), labels = b$fold, cex = 0.6, col = "grey30")
}
invisible(dev.off())
