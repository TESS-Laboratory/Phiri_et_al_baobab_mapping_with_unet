# =============================================================================
# 02_prepare_reference
# Purpose : Cleans the crown polygons and negative points, builds a grid of
#           spatial blocks for each site and assigns every block, crown and
#           negative to one of k folds.
# =============================================================================

library(terra)                                       # vectors and rasters
library(readxl)                                      # reads the Excel file of negatives

# --- Setup

setwd("~/Chafika/Phiri_et_al_baobab_mapping_with_unet/October_2026/") # project folder 

settings <- list(
  polygons = c(                                      
    kremetart  = file.path("Data", "tree_polygons", "Full_dry_Kremetart_tree_polygons_Updated_2026.gpkg"),
    mapungubwe = file.path("Data", "tree_polygons", "Full_dry_mapungubwe_tree_polygons_Updated_2026.gpkg")),
  negatives = c(                                     # non-baobab look-alikes (Latitude/Longitude)
    kremetart  = file.path("Data", "tree_polygons", "Kremetart_Negatives_Updated_2026.csv"),
    mapungubwe = file.path("Data", "tree_polygons", "Mapungubwe_Negatives_October_2026.xlsx")),
  class_field   = "Class",                           # attribute holding the class code
  target_class  = 1L,                                # baobab; every other class is background
  other_class   = 2L,                                # kept as reference, treated as background
  visited_areas = list(                              # polygons of the ground you surveyed (survey
    kremetart  = NULL,                               # blocks, buffered GPS tracks), one file per site;
    mapungubwe = NULL),                              # NULL: use the buffer rule below instead
  visited_buffer_m = 100,                            # without a file: ground within 100 m of any
  # recorded crown or negative counts as visited
  folds         = 5L,                                # k in k-fold cross-validation
  block_size_m  = 1000,                              # block side; larger than spatial autocorrelation range
  seed          = 2026L,                             # base seed, passed on to scripts 03 and 04
  folder_ref    = file.path("Data", "reference"),
  folder_outputs = "outputs"
)

# =============================================================================
# Functions
# =============================================================================

# -----------------------------------------------------------------------------
# read_negatives(): reads negative points from CSV or Excel into UTM points.
# -----------------------------------------------------------------------------
read_negatives <- function(path, crs_out) {
  table <- if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) {
    as.data.frame(read_excel(path))                  # Excel sheet
  } else {
    read.csv(path)                                   # comma-separated text
  }
  names(table) <- tolower(names(table))              # accept Latitude or latitude
  points <- vect(table[, c("longitude", "latitude")],  # coordinates only (an 'fid' column
                 geom = c("longitude", "latitude"),    # would clash when saving to GeoPackage)
                 crs = "EPSG:4326")                    # GPS coordinates
  points$negative_id <- seq_len(nrow(points))        # row number in the source file
  project(points, crs_out)                           # to metres (UTM 35S)
}

# -----------------------------------------------------------------------------
# read_crowns(): crowns of one site, repaired and projected. Classes 1
# (baobab) and 2 (other, background) are kept; other codes are dropped.
# -----------------------------------------------------------------------------
read_crowns <- function(path, site, crs_out, settings) {
  crowns <- vect(path)                               # first layer of the GeoPackage
  crowns <- makeValid(crowns)                        # repair self-intersecting outlines
  crowns <- project(crowns, crs_out)                 # degrees -> metres
  code   <- crowns[[settings$class_field]][[1]]      # class column as a vector
  keep   <- code %in% c(settings$target_class, settings$other_class)
  if (any(!keep)) message(site, ": ", sum(!keep), " polygon(s) without class 1 or 2 dropped")
  crowns <- crowns[keep]
  crowns$class   <- as.integer(crowns[[settings$class_field]][[1]])
  crowns$site    <- site
  crowns$area_m2 <- expanse(crowns)                  # crown area in square metres
  centres <- crds(centroids(crowns, inside = TRUE))  # a point guaranteed inside each crown
  crowns$centre_x <- centres[, 1]
  crowns$centre_y <- centres[, 2]
  crowns[, c("site", "class", "area_m2", "centre_x", "centre_y")]
}

# -----------------------------------------------------------------------------
# block_of(): spatial block (row, column) of coordinates. Blocks are squares
# of block_size_m metres anchored at the image's top-left corner.
# -----------------------------------------------------------------------------
block_of <- function(x, y, origin_x, origin_y, block_size_m) {
  data.frame(block_row = floor((origin_y - y) / block_size_m),
             block_col = floor((x - origin_x) / block_size_m))
}

# -----------------------------------------------------------------------------
# assign_block_folds(): gives every block to one of k folds. Blocks with
# baobabs are visited from most to fewest and go to the fold holding the
# fewest baobabs so far; empty blocks go to the fold with fewest blocks.
# Ties are broken at random. Each fold therefore contains both sites and
# similar numbers of baobabs.
# -----------------------------------------------------------------------------
assign_block_folds <- function(blocks, k, seed) {
  set.seed(seed)
  blocks$fold <- NA_integer_
  for (site in unique(blocks$site)) {
    rows <- which(blocks$site == site)
    rows <- rows[order(-blocks$baobabs[rows], runif(length(rows)))] # most baobabs first, random ties
    load_trees <- numeric(k); load_blocks <- numeric(k)
    for (r in rows) {
      candidates <- if (blocks$baobabs[r] > 0) which(load_trees == min(load_trees)) else seq_len(k)
      candidates <- candidates[load_blocks[candidates] == min(load_blocks[candidates])] # then fewest blocks
      chosen <- candidates[sample.int(length(candidates), 1)]
      blocks$fold[r] <- chosen
      load_trees[chosen]  <- load_trees[chosen] + blocks$baobabs[r]
      load_blocks[chosen] <- load_blocks[chosen] + 1
    }
  }
  blocks
}

# =============================================================================
# Main
# =============================================================================
dir.create(settings$folder_ref, recursive = TRUE, showWarnings = FALSE)
dir.create(settings$folder_outputs, recursive = TRUE, showWarnings = FALSE)

catalogue <- read.csv(file.path("Data", "imagery", "imagery_catalogue.csv"))
originals <- catalogue[catalogue$resolution == min(catalogue$resolution), ] # 0.3 m images
crowns_all <- list(); negatives_all <- list(); blocks_all <- list(); areas_all <- list()

for (site in names(settings$polygons)) {
  info <- originals[originals$site == site, ]
  pixel <- info$resolution
  image_extent <- ext(info$xmin, info$xmin + info$cols * pixel,   # image outline from the catalogue
                      info$ymax - info$rows * pixel, info$ymax)
  crowns    <- read_crowns(settings$polygons[[site]], site, info$crs, settings)
  negatives <- read_negatives(settings$negatives[[site]], info$crs)
  negatives$site <- site
  
  # --- Checks -----------------------------------------------------------------
  
  off_image <- !relate(vect(cbind(crowns$centre_x, crowns$centre_y), crs = info$crs), # crowns whose
                       image_extent, "intersects")[, 1]                           # centre is off the image
  if (any(off_image)) message(site, ": ", sum(off_image), " crown(s) outside the image dropped")
  crowns <- crowns[!off_image]
  outside <- !relate(negatives, image_extent, "intersects")[, 1]  # negatives off the image
  if (any(outside)) message(site, ": ", sum(outside), " negative(s) outside the image dropped")
  negatives <- negatives[!outside]
  baobabs <- crowns[crowns$class == settings$target_class]
  conflict <- apply(relate(negatives, baobabs, "intersects"), 1, any) # negative inside a baobab crown?
  if (any(conflict)) message(site, ": ", sum(conflict), " negative(s) inside baobab crowns dropped")
  negatives <- negatives[!conflict]
  
  # --- Visited area: where labels can be trusted ------------------------------
  # Only ground that was surveyed is known to hold no undigitised baobabs.

  if (!is.null(settings$visited_areas[[site]])) {
    area <- project(vect(settings$visited_areas[[site]]), info$crs)  # surveyed polygons
  } else {
    area <- rbind(buffer(crowns[, 0], settings$visited_buffer_m),     # around every crown outline
                  buffer(negatives[, 0], settings$visited_buffer_m))  # and every negative point
  }
  area <- crop(aggregate(makeValid(area)), image_extent)             # one dissolved outline per site
  area$site <- site
  area$area_km2 <- expanse(area) / 1e6
  message(site, ": visited area ", round(area$area_km2, 1), " km2")
  
  # --- Block grid --------------------------------------------------------------
  n_block_rows <- ceiling((ymax(image_extent) - ymin(image_extent)) / settings$block_size_m)
  n_block_cols <- ceiling((xmax(image_extent) - xmin(image_extent)) / settings$block_size_m)
  grid <- rast(nrows = n_block_rows, ncols = n_block_cols, crs = info$crs,
               xmin = info$xmin, xmax = info$xmin + n_block_cols * settings$block_size_m,
               ymax = info$ymax, ymin = info$ymax - n_block_rows * settings$block_size_m)
  values(grid) <- seq_len(ncell(grid))               # one id per block
  blocks <- as.polygons(grid)                        # block outlines
  names(blocks) <- "cell"
  blocks$block_row <- rowFromCell(grid, blocks$cell) - 1 # same numbering as block_of()
  blocks$block_col <- colFromCell(grid, blocks$cell) - 1
  blocks$site <- site
  blocks$origin_x <- info$xmin                       # grid anchor, stored for later scripts
  blocks$origin_y <- info$ymax
  
  centre_block <- block_of(baobabs$centre_x, baobabs$centre_y, info$xmin, info$ymax, settings$block_size_m)
  counts <- table(paste(centre_block$block_row, centre_block$block_col)) # baobabs per block
  key <- paste(blocks$block_row, blocks$block_col)
  blocks$baobabs <- as.integer(ifelse(key %in% names(counts), counts[key], 0))
  
  crowns_all[[site]] <- crowns; negatives_all[[site]] <- negatives
  blocks_all[[site]] <- blocks; areas_all[[site]] <- area
}

crowns    <- do.call(rbind, unname(crowns_all))      # join sites
negatives <- do.call(rbind, unname(negatives_all))
blocks    <- do.call(rbind, unname(blocks_all))
areas     <- do.call(rbind, unname(areas_all))

# --- Folds ----------------------------------------------------------------------------
block_table <- assign_block_folds(as.data.frame(blocks), settings$folds, settings$seed)
blocks$fold <- block_table$fold
lookup <- setNames(block_table$fold, paste(block_table$site, block_table$block_row,
                                           block_table$block_col, sep = "_"))

# fold_at(): fold of points from their block
fold_at <- function(site, x, y) {
  info <- originals[originals$site == site, ]
  b <- block_of(x, y, info$xmin, info$ymax, settings$block_size_m)
  unname(lookup[paste(site, b$block_row, b$block_col, sep = "_")])
}
crowns$fold <- NA_integer_; negatives$fold <- NA_integer_
for (site in names(settings$polygons)) {
  i <- which(crowns$site == site)
  crowns$fold[i] <- fold_at(site, crowns$centre_x[i], crowns$centre_y[i]) # crown fold = block of its centre
  j <- which(negatives$site == site)
  xy <- crds(negatives[j])
  negatives$fold[j] <- fold_at(site, xy[, 1], xy[, 2])
}
crowns$crown_id <- seq_len(nrow(crowns))             # permanent identifier

# --- Save --------------------------------------------------------------------------------
writeVector(crowns,    file.path(settings$folder_ref, "crowns.gpkg"),         overwrite = TRUE)
writeVector(negatives, file.path(settings$folder_ref, "negatives.gpkg"),      overwrite = TRUE)
writeVector(blocks,    file.path(settings$folder_ref, "blocks.gpkg"),         overwrite = TRUE)
writeVector(areas,     file.path(settings$folder_ref, "visited_area.gpkg"), overwrite = TRUE)
write.csv(block_table, file.path(settings$folder_ref, "blocks.csv"), row.names = FALSE)
write.csv(data.frame(folds = settings$folds, block_size_m = settings$block_size_m,
                     seed = settings$seed, target_class = settings$target_class),
          file.path(settings$folder_ref, "cv_design.csv"), row.names = FALSE) # design for later scripts

crown_table <- as.data.frame(crowns); negative_table <- as.data.frame(negatives)
summary_table <- expand.grid(fold = seq_len(settings$folds), site = names(settings$polygons))
summary_table$baobabs <- mapply(function(f, s) sum(crown_table$class == 1 & crown_table$fold == f &
                                                     crown_table$site == s), summary_table$fold, summary_table$site)
summary_table$class_2_background <- mapply(function(f, s) sum(crown_table$class == 2 & crown_table$fold == f &
                                                                crown_table$site == s), summary_table$fold, summary_table$site)
summary_table$negatives <- mapply(function(f, s) sum(negative_table$fold == f & negative_table$site == s),
                                  summary_table$fold, summary_table$site)
print(summary_table)
write.csv(summary_table, file.path(settings$folder_outputs, "fold_summary.csv"), row.names = FALSE)

# --- Map of folds --------------------------------------------------------------------------
fold_colours <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d")
png(file.path(settings$folder_outputs, "fold_maps.png"), width = 2400, height = 1100, res = 150)
par(mfrow = c(1, length(settings$polygons)), mar = c(2, 2, 3, 1))
for (site in names(settings$polygons)) {
  b <- blocks[blocks$site == site]
  plot(b, col = adjustcolor(fold_colours[b$fold], 0.35), border = "grey60",
       main = paste0(site, ": spatial blocks (", settings$block_size_m, " m) by fold"))
  plot(areas[areas$site == site], col = adjustcolor("grey30", 0.15), border = NA, add = TRUE) # visited area
  site_baobabs <- crowns[crowns$site == site & crowns$class == 1]
  site_negatives <- negatives[negatives$site == site]
  if (length(site_baobabs) > 0) plot(site_baobabs, add = TRUE, col = "black", border = NA)
  if (length(site_negatives) > 0) plot(site_negatives, add = TRUE, pch = 4, col = "red", cex = 0.7)
  text(centroids(b), labels = b$fold, cex = 0.6, col = "grey30")
}
invisible(dev.off())
