# =============================================================================
# 02_prepare_reference_trees_february
# -----------------------------------------------------------------------------
# PRODUCT: Kremetart February 8-band WorldView-3 image
# Every file this script writes carries the prefix "february_" so nothing
# from the July 8-band run is overwritten.
# -----------------------------------------------------------------------------
# Purpose : Prepares the reference data for the February image from the
#           crown polygons digitised on the February image (not the July
#           crowns). 
# =============================================================================

library(terra)                                       # vectors and rasters
library(readxl)                                      # reads an Excel file of negatives


# --- setup ---------------------------------------------------

setwd("~/Chafika/Phiri_et_al_baobab_mapping_with_unet/October_2026/") # project folder (same in every script)
prefix <- "february_"                                # added to every product name
settings <- list(
  polygons = c(                                      # February crowns; column 'Class': 1 = baobab, 2 = other
    kremetart = file.path("Data", "tree_polygons",
                          "february_kremetart_tree_polygons.gpkg")), # <- SET to your February file name
  negatives = list(                                  # February negatives (CSV or Excel, Latitude/Longitude);
    kremetart = NULL),                               # NULL: reuse the July negatives of this site
  class_field   = "Class",                           # attribute holding the class code
  target_class  = 1L,                                # baobab; every other class is background
  other_class   = 2L,                                # kept as reference, treated as background
  visited_buffer_m = 100,                            # ground within 100 m of any crown or negative is visited
  reuse_july_folds = TRUE,                           # TRUE: July block grid and folds (needs the July
  # script 02 outputs); FALSE: new folds from February
  folds         = 5L,                                # used only when reuse_july_folds = FALSE
  block_size_m  = 1000,                              # used only when reuse_july_folds = FALSE
  seed          = 2026L,                             # used only when reuse_july_folds = FALSE
  folder_ref     = file.path("Data", "reference"),
  folder_outputs = "outputs"
)

# =============================================================================
# Functions
# =============================================================================

# -----------------------------------------------------------------------------
# read_negatives(): reads negative points from CSV or Excel into UTM points.
# (as in the July script 02)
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
# (as in the July script 02)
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
# on_real_pixels(): TRUE for each point that falls on a pixel holding a value
# in every band of the image (not NoData, not outside the image).
# -----------------------------------------------------------------------------
on_real_pixels <- function(points, image) {
  if (length(points) == 0) return(logical(0))
  values <- extract(image, points, ID = FALSE)       # one row per point, one column per band
  rowSums(is.na(values)) == 0
}

# -----------------------------------------------------------------------------
# block_of(): spatial block (row, column) of coordinates. Blocks are squares
# of block_size_m metres anchored at the grid's top-left corner.
# -----------------------------------------------------------------------------
block_of <- function(x, y, origin_x, origin_y, block_size_m) {
  data.frame(block_row = floor((origin_y - y) / block_size_m),
             block_col = floor((x - origin_x) / block_size_m))
}

# -----------------------------------------------------------------------------
# assign_block_folds(): gives every block to one of k folds, balancing
# baobabs per fold (as in the July script 02). Used only when
# reuse_july_folds = FALSE.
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

# -----------------------------------------------------------------------------
# count_baobabs(): number of baobab crown centres in each block.
# -----------------------------------------------------------------------------
count_baobabs <- function(blocks, baobabs, origin_x, origin_y, block_size_m) {
  b <- block_of(baobabs$centre_x, baobabs$centre_y, origin_x, origin_y, block_size_m)
  counts <- table(paste(b$block_row, b$block_col))   # baobabs per block
  key <- paste(blocks$block_row, blocks$block_col)
  as.integer(ifelse(key %in% names(counts), counts[key], 0))
}

# =============================================================================
# Main
# =============================================================================
dir.create(settings$folder_ref, recursive = TRUE, showWarnings = FALSE)
dir.create(settings$folder_outputs, recursive = TRUE, showWarnings = FALSE)
terraOptions(progress = 0)

catalogue <- read.csv(file.path("Data", "imagery", paste0(prefix, "imagery_catalogue.csv"))) # this product
originals <- catalogue[catalogue$resolution == min(catalogue$resolution), ]               # 0.3 m image
sites     <- names(settings$polygons)
stopifnot(all(sites %in% originals$site))            # each polygon file needs its February image

if (settings$reuse_july_folds) {                     # July block grid and folds
  july_blocks    <- vect(file.path("Data", "reference", "blocks.gpkg"))
  july_block_tab <- read.csv(file.path("Data", "reference", "blocks.csv"))
  design         <- read.csv(file.path("Data", "reference", "cv_design.csv"))
} else {                                             # new design from the settings
  design <- data.frame(folds = settings$folds, block_size_m = settings$block_size_m,
                       seed = settings$seed, target_class = settings$target_class)
}
stopifnot(design$target_class == settings$target_class)
crowns_all <- list(); negatives_all <- list(); blocks_all <- list(); areas_all <- list()

for (site in sites) {
  info  <- originals[originals$site == site, ]
  image <- rast(info$path)
  NAflag(image) <- info$nodata_value
  pixel <- info$resolution
  image_extent <- ext(info$xmin, info$xmin + info$cols * pixel,   # image outline from the catalogue
                      info$ymax - info$rows * pixel, info$ymax)
  
  # --- February crowns ----------------------------------------------------------
  crowns <- read_crowns(settings$polygons[[site]], site, info$crs, settings)
  centres <- vect(cbind(crowns$centre_x, crowns$centre_y), crs = info$crs)
  on_image <- on_real_pixels(centres, image)         # centre on a real February pixel?
  if (any(!on_image)) message(site, ": ", sum(!on_image), " crown(s) off the image or on NoData dropped")
  crowns <- crowns[on_image]
  baobabs <- crowns[crowns$class == settings$target_class]
  
  # --- Negatives: February file, or the July negatives of this site --------------
  if (is.null(settings$negatives[[site]])) {
    negatives <- vect(file.path("Data", "reference", "negatives.gpkg"))     # July script 02
    negatives <- negatives[negatives$site == site, "negative_id"]           # fold is set again below
    message(site, ": July negatives reused (", length(negatives), ")")
  } else {
    negatives <- read_negatives(settings$negatives[[site]], info$crs)
  }
  negatives$site <- rep(site, length(negatives))
  on_image <- on_real_pixels(negatives, image)
  if (any(!on_image)) message(site, ": ", sum(!on_image), " negative(s) off the image or on NoData dropped")
  negatives <- negatives[on_image]
  if (length(negatives) > 0 && length(baobabs) > 0) {
    conflict <- apply(relate(negatives, baobabs, "intersects"), 1, any) # negative inside a February baobab?
    if (any(conflict)) message(site, ": ", sum(conflict), " negative(s) inside baobab crowns dropped")
    negatives <- negatives[!conflict]
  }
  
  # --- Visited area: 100 m around every February crown and negative ---------------
  area <- buffer(crowns[, 0], settings$visited_buffer_m)
  if (length(negatives) > 0) area <- rbind(area, buffer(negatives[, 0], settings$visited_buffer_m))
  area <- crop(aggregate(makeValid(area)), image_extent)             # one dissolved outline
  area$site <- site
  area$area_km2 <- expanse(area) / 1e6
  message(site, ": visited area ", round(area$area_km2, 1), " km2")
  
  # --- Block grid ------------------------------------------------------------------
  if (settings$reuse_july_folds) {
    blocks <- july_blocks[july_blocks$site == site]                  # July outlines, July folds
    if (length(blocks) == 0) stop(site, ": no July blocks; set reuse_july_folds = FALSE")
    origin <- july_block_tab[july_block_tab$site == site, c("origin_x", "origin_y")][1, ] # July anchor
  } else {
    origin <- data.frame(origin_x = info$xmin, origin_y = info$ymax) # February image's top-left corner
    n_block_rows <- ceiling((ymax(image_extent) - ymin(image_extent)) / design$block_size_m)
    n_block_cols <- ceiling((xmax(image_extent) - xmin(image_extent)) / design$block_size_m)
    grid <- rast(nrows = n_block_rows, ncols = n_block_cols, crs = info$crs,
                 xmin = info$xmin, xmax = info$xmin + n_block_cols * design$block_size_m,
                 ymax = info$ymax, ymin = info$ymax - n_block_rows * design$block_size_m)
    values(grid) <- seq_len(ncell(grid))             # one id per block
    blocks <- as.polygons(grid)
    names(blocks) <- "cell"
    blocks$block_row <- rowFromCell(grid, blocks$cell) - 1
    blocks$block_col <- colFromCell(grid, blocks$cell) - 1
    blocks$site <- site
    blocks$origin_x <- origin$origin_x
    blocks$origin_y <- origin$origin_y
  }
  blocks$baobabs <- count_baobabs(blocks, baobabs, origin$origin_x, origin$origin_y,
                                  design$block_size_m) # February baobabs per block
  
  crowns_all[[site]] <- crowns; negatives_all[[site]] <- negatives
  blocks_all[[site]] <- blocks; areas_all[[site]] <- area
}

crowns    <- do.call(rbind, unname(crowns_all))      # join sites
negatives <- do.call(rbind, unname(negatives_all))
blocks    <- do.call(rbind, unname(blocks_all))
areas     <- do.call(rbind, unname(areas_all))

# --- Folds ----------------------------------------------------------------------------
block_table <- as.data.frame(blocks)
if (!settings$reuse_july_folds) {                    # new folds, balanced on February baobabs
  block_table <- assign_block_folds(block_table, design$folds, design$seed)
  blocks$fold <- block_table$fold
}
lookup <- setNames(block_table$fold, paste(block_table$site, block_table$block_row,
                                           block_table$block_col, sep = "_"))

# fold_at(): fold of points from their block (NA if outside the block grid)
fold_at <- function(site, x, y) {
  anchor <- block_table[block_table$site == site, c("origin_x", "origin_y")][1, ]
  b <- block_of(x, y, anchor$origin_x, anchor$origin_y, design$block_size_m)
  unname(lookup[paste(site, b$block_row, b$block_col, sep = "_")])
}
crowns$fold <- NA_integer_; negatives$fold <- NA_integer_
for (site in sites) {
  i <- which(crowns$site == site)
  crowns$fold[i] <- fold_at(site, crowns$centre_x[i], crowns$centre_y[i]) # crown fold = block of its centre
  j <- which(negatives$site == site)
  if (length(j) > 0) {
    xy <- crds(negatives[j])
    negatives$fold[j] <- fold_at(site, xy[, 1], xy[, 2])
  }
}
no_fold <- is.na(crowns$fold)                        # centre outside the (July) block grid
if (any(no_fold)) message(sum(no_fold), " crown(s) outside the block grid dropped")
crowns <- crowns[!no_fold]
no_fold <- is.na(negatives$fold)
if (any(no_fold)) message(sum(no_fold), " negative(s) outside the block grid dropped")
negatives <- negatives[!no_fold]
crowns$crown_id <- seq_len(nrow(crowns))             # February identifiers (not the July ones)

# --- Save --------------------------------------------------------------------------------
writeVector(crowns,    file.path(settings$folder_ref, paste0(prefix, "crowns.gpkg")),       overwrite = TRUE)
writeVector(negatives, file.path(settings$folder_ref, paste0(prefix, "negatives.gpkg")),    overwrite = TRUE)
writeVector(blocks,    file.path(settings$folder_ref, paste0(prefix, "blocks.gpkg")),       overwrite = TRUE)
writeVector(areas,     file.path(settings$folder_ref, paste0(prefix, "visited_area.gpkg")), overwrite = TRUE)
write.csv(block_table, file.path(settings$folder_ref, paste0(prefix, "blocks.csv")), row.names = FALSE)
write.csv(design[, c("folds", "block_size_m", "seed", "target_class")],      # design for later scripts
          file.path(settings$folder_ref, paste0(prefix, "cv_design.csv")), row.names = FALSE)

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
if (any(summary_table$baobabs == 0)) warning("a fold holds no February baobab; its model cannot be validated or tested")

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