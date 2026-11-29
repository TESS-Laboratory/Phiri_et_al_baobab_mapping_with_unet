# =============================================================================
# 03_creating_patches_feb_july_16_band
# -----------------------------------------------------------------------------
# PRODUCT: Kremetart 16-band stack: July 8 bands + February 8 bands
# Every file this script reads or writes carries the prefix "feb_july_16_band_" so
# nothing from the July 8-band run is overwritten.
# -----------------------------------------------------------------------------
# Purpose : Cuts 256 x 256 chips at every resolution, each with its baobab
#           label, a mask of usable pixels and the fold of every pixel.

# =============================================================================

library(terra)

# --- Settings for this step ---------------------------------------------------
setwd("~/Chafika/Phiri_et_al_baobab_mapping_with_unet/October_2026/") # project folder (same in every script)
prefix <- "feb_july_16_band_"                              # added to every product name
settings <- list(
  patch_size = 256L,                                 # pixels per side, at every resolution
  background_patches_per_site = 0L,                  # extra baobab-free chips per site and resolution,
  # centred on random points in the visited area.
  # 0 = none (as in Wagner et al. 2019): background
  # comes from the non-baobab pixels of the other
  # chips. Set e.g. 150L to test adding them.
  background_attempts = 20L,                         # rounds of drawing before accepting fewer
  nonbaobab_tree_chips = TRUE,                       # chips centred on class-2 crowns
  nonbaobab_tree_share = 0.30,                       # share of class-2 crowns used, sampled per
  # site and fold (1 = all of them)
  nonbaobab_tree_chips_pure = FALSE,                 # TRUE: keep only those with no baobab in the chip
  negative_clearance_m = NULL,                       # NULL: a negative is kept only if its own chip
  # (half-width 128 pixels x resolution) holds no
  # baobab; or a fixed half-width in metres, e.g.
  # 1037 to apply the 8.1 m chip at all resolutions
  folder_patches = file.path("Data", "patches"),     # chips go to Data/patches/<prefix><resolution>/
  folder_outputs = "outputs"
)

# =============================================================================
# Functions
# =============================================================================

resolution_label <- function(resolution) sprintf("%.1fm", resolution) # 0.3 -> "0.3m"

# reflect_index(): mirrors indices outside 1..n back inside (mirror padding at image edges)
reflect_index <- function(index, n) {
  index[index < 1] <- 2 - index[index < 1]           # mirror across the first row/column
  index[index > n] <- 2 * n - index[index > n]       # mirror across the last row/column
  pmin(pmax(index, 1), n)                            # clamp if the window is wider than the image
}

# -----------------------------------------------------------------------------
# restore_partial_nodata(): a pixel is empty only when every band is
# missing; a band missing on its own held a genuine reading equal to the
# NoData value (for example a saturated band), which is put back.
# -----------------------------------------------------------------------------
restore_partial_nodata <- function(values, nodata_value) {
  missing <- is.na(values)
  empty <- missing[, , 1]
  for (b in seq_len(dim(values)[3])[-1]) empty <- empty & missing[, , b]
  for (b in seq_len(dim(values)[3])) values[, , b][missing[, , b] & !empty] <- nodata_value
  values
}

# -----------------------------------------------------------------------------
# read_window(): reads a rows x cols x bands block starting at (row_start,
# col_start); parts outside the image are mirrored. Returns the values
# (NA = no data) and a mask of pixels truly inside the image. The
# image must carry its NoData value (NAflag), set from the catalogue.
# -----------------------------------------------------------------------------
read_window <- function(image, row_start, col_start, n_rows, n_cols) {
  rows_wanted <- row_start + 0:(n_rows - 1)
  cols_wanted <- col_start + 0:(n_cols - 1)
  rows_real <- reflect_index(rows_wanted, nrow(image))
  cols_real <- reflect_index(cols_wanted, ncol(image))
  r0 <- min(rows_real); r1 <- max(rows_real); c0 <- min(cols_real); c1 <- max(cols_real)
  readStart(image); on.exit(readStop(image))
  block <- readValues(image, row = r0, nrows = r1 - r0 + 1, col = c0, ncols = c1 - c0 + 1, mat = TRUE)
  values <- array(NA_real_, c(r1 - r0 + 1, c1 - c0 + 1, nlyr(image)))
  for (b in seq_len(nlyr(image))) values[, , b] <- matrix(block[, b], nrow = r1 - r0 + 1, byrow = TRUE)
  values <- values[rows_real - r0 + 1, cols_real - c0 + 1, , drop = FALSE] # mirrored layout
  values <- restore_partial_nodata(values, NAflag(image)[1]) # NoData read from the image
  inside <- outer(rows_wanted >= 1 & rows_wanted <= nrow(image),
                  cols_wanted >= 1 & cols_wanted <= ncol(image), "&")
  list(values = values, inside = inside)
}

# all_bands_present(): TRUE where every band of a pixel holds a value
all_bands_present <- function(values) {
  present <- is.finite(values[, , 1])
  for (b in seq_len(dim(values)[3])[-1]) present <- present & is.finite(values[, , b])
  present
}

# window_template(): empty raster covering a window of a larger image
window_template <- function(image, row_start, col_start, n_rows, n_cols) {
  pixel <- res(image)[1]
  rast(nrows = n_rows, ncols = n_cols, crs = crs(image),
       xmin = xmin(image) + (col_start - 1) * pixel, xmax = xmin(image) + (col_start - 1 + n_cols) * pixel,
       ymax = ymax(image) - (row_start - 1) * pixel, ymin = ymax(image) - (row_start - 1 + n_rows) * pixel)
}

# -----------------------------------------------------------------------------
# label_matrix(): 1 where a baobab crown covers at least half of the pixel,
# plus the pixel at each crown's centre (so small crowns survive at coarse
# resolution); 0 elsewhere, including class-2 crowns.
# -----------------------------------------------------------------------------
label_matrix <- function(template, baobabs) {
  label <- matrix(0L, nrow(template), ncol(template))
  in_window <- baobabs[relate(baobabs, ext(template), "intersects")[, 1]]
  if (length(in_window) > 0) {
    cover <- as.matrix(rasterize(in_window, template, cover = TRUE, background = 0), wide = TRUE)
    label[cover >= 0.5] <- 1L                        # majority-covered pixels
  }
  cells <- cellFromXY(template, cbind(baobabs$centre_x, baobabs$centre_y))
  cells <- cells[!is.na(cells)]
  label[cbind(rowFromCell(template, cells), colFromCell(template, cells))] <- 1L # centre pixels
  label
}

# -----------------------------------------------------------------------------
# fold_matrix(): fold of every pixel of a window. Pixels take their block's
# fold, except pixels inside a reference crown, which take that crown's
# fold, so each tree is held out as one unit even across a block edge.
# A block row depends only on y and a block column only on x, so the grid
# is built from one vector of rows and one of columns.
# -----------------------------------------------------------------------------
fold_matrix <- function(template, site, origin_x, origin_y, block_size_m, lookup, crowns_site) {
  block_rows <- floor((origin_y - yFromRow(template, seq_len(nrow(template)))) / block_size_m)
  block_cols <- floor((xFromCol(template, seq_len(ncol(template))) - origin_x) / block_size_m)
  unique_rows <- unique(block_rows); unique_cols <- unique(block_cols)
  small <- outer(unique_rows, unique_cols, function(a, b) unname(lookup[paste(site, a, b, sep = "_")]))
  fold <- small[match(block_rows, unique_rows), match(block_cols, unique_cols), drop = FALSE]
  near <- crowns_site[relate(crowns_site, ext(template), "intersects")[, 1]]
  if (length(near) > 0) {
    crown_fold <- as.matrix(rasterize(near, template, field = "fold", touches = TRUE), wide = TRUE)
    fold[!is.na(crown_fold)] <- crown_fold[!is.na(crown_fold)] # crown fold wins
  }
  fold
}

# -----------------------------------------------------------------------------
# chip_is_free(): TRUE for each point whose square chip (half-width in
# metres) touches no baobab crown. One pixel is added to the half-width,
# because a chip is snapped to the pixel grid and can reach one pixel
# further on one side than its centre point suggests.
# -----------------------------------------------------------------------------
chip_is_free <- function(points, baobabs, half_width_m, pixel_m) {
  if (length(points) == 0) return(logical(0))
  footprint <- buffer(points, half_width_m + pixel_m, capstyle = "square") # square chip outline
  !apply(relate(footprint, baobabs, "intersects"), 1, any)
}

# -----------------------------------------------------------------------------
# sample_background(): up to n chip centres in the visited area whose
# chips hold no baobab. Points are drawn where no crown lies within the
# half-width (a round buffer), then each square chip is checked exactly.
# Draws repeat until n are found or the attempts run out; at coarse
# resolution the baobab-free area is small, so fewer may be returned.
# -----------------------------------------------------------------------------
sample_background <- function(area, baobabs, half_width_m, pixel_m, n, attempts) {
  kept <- NULL
  if (n <= 0) return(kept)                           # background chips switched off
  candidates <- erase(area, buffer(baobabs, half_width_m)) # far enough from every crown
  if (length(candidates) == 0 || sum(expanse(candidates)) == 0) return(kept)
  for (attempt in seq_len(attempts)) {
    points <- spatSample(candidates, 2 * n, method = "random")
    points <- points[chip_is_free(points, baobabs, half_width_m, pixel_m)]
    kept <- if (is.null(kept)) points else rbind(kept, points)
    if (length(kept) >= n) break
  }
  if (length(kept) > n) kept <- kept[seq_len(n)]
  kept
}

# -----------------------------------------------------------------------------
# object_boxes(): bounding box (xmin, xmax, ymin, ymax) of each crown polygon.
# -----------------------------------------------------------------------------
object_boxes <- function(polygons) {
  g <- geom(polygons)                                # vertex table: geom id, x, y
  data.frame(xmin = tapply(g[, "x"], g[, "geom"], min), xmax = tapply(g[, "x"], g[, "geom"], max),
             ymin = tapply(g[, "y"], g[, "geom"], min), ymax = tapply(g[, "y"], g[, "geom"], max))
}

# -----------------------------------------------------------------------------
# place_chip(): chooses where a size x size chip starts. The chip is centred
# on the object when that chip lies wholly on real imagery. Otherwise (at the
# image edge, or beside empty NoData areas) it is moved, by as little as
# possible, to the position with the most real pixels, while the whole
# object (crown box, or point) stays inside the chip with a small margin.
# Counting real pixels for every candidate position uses a summed-area table.
# Returns the chosen start, the chip's pixels and its shift from the centre.
# -----------------------------------------------------------------------------
place_chip <- function(image, box, x, y, size, margin = 2L) {
  pixel <- res(image)[1]
  to_row <- function(yy) floor((ymax(image) - yy) / pixel) + 1  # map y -> row
  to_col <- function(xx) floor((xx - xmin(image)) / pixel) + 1  # map x -> column
  centre_row <- to_row(y) - size / 2                 # centred start
  centre_col <- to_col(x) - size / 2
  top <- to_row(box$ymax); bottom <- to_row(box$ymin)  # object's rows and columns
  left <- to_col(box$xmin); right <- to_col(box$xmax)
  
  # starts that keep the object inside the chip AND the chip inside the image
  row_lo <- max(1, bottom + margin - size + 1); row_hi <- min(nrow(image) - size + 1, top - margin)
  col_lo <- max(1, right + margin - size + 1);  col_hi <- min(ncol(image) - size + 1, left - margin)
  if (row_lo > row_hi) row_lo <- row_hi <- min(max(centre_row, 1), nrow(image) - size + 1) # fallback
  if (col_lo > col_hi) col_lo <- col_hi <- min(max(centre_col, 1), ncol(image) - size + 1)
  
  big <- read_window(image, row_lo, col_lo, row_hi - row_lo + size, col_hi - col_lo + size)
  valid <- big$inside & all_bands_present(big$values) # real, non-empty pixels
  table <- matrix(0, nrow(valid) + 1, ncol(valid) + 1) # summed-area table with a zero border
  table[-1, -1] <- t(apply(apply(valid, 2, cumsum), 1, cumsum))
  i <- seq_len(row_hi - row_lo + 1); j <- seq_len(col_hi - col_lo + 1)
  counts <- table[i + size, j + size, drop = FALSE] - table[i, j + size, drop = FALSE] -
    table[i + size, j, drop = FALSE] + table[i, j, drop = FALSE] # real pixels per position
  distance <- outer((row_lo + i - 1 - centre_row)^2, (col_lo + j - 1 - centre_col)^2, "+")
  best <- which(counts == max(counts))               # most real pixels ...
  pick <- best[which.min(distance[best])]            # ... then closest to centred
  bi <- row(counts)[pick]; bj <- col(counts)[pick]
  rows <- bi - 1 + seq_len(size); cols <- bj - 1 + seq_len(size)
  list(row_start = row_lo + bi - 1, col_start = col_lo + bj - 1,
       pixels = list(values = big$values[rows, cols, , drop = FALSE], inside = big$inside[rows, cols]),
       shift_rows = row_lo + bi - 1 - centre_row, shift_cols = col_lo + bj - 1 - centre_col)
}

# =============================================================================
# Main
# =============================================================================
terraOptions(progress = 0)
dir.create(settings$folder_outputs, recursive = TRUE, showWarnings = FALSE)

catalogue <- read.csv(file.path("Data", "imagery", paste0(prefix, "imagery_catalogue.csv")))   # script 01
crowns    <- vect(file.path("Data", "reference", paste0(prefix, "crowns.gpkg")))               # script 02
negatives <- vect(file.path("Data", "reference", paste0(prefix, "negatives.gpkg")))
areas     <- vect(file.path("Data", "reference", paste0(prefix, "visited_area.gpkg")))
blocks    <- read.csv(file.path("Data", "reference", paste0(prefix, "blocks.csv")))
design    <- read.csv(file.path("Data", "reference", paste0(prefix, "cv_design.csv")))
lookup    <- setNames(blocks$fold, paste(blocks$site, blocks$block_row, blocks$block_col, sep = "_"))
size      <- settings$patch_size
index     <- list(); chips_kept <- list()

# Class-2 crowns for non-baobab tree chips: a fixed share, sampled at random
# within every site x fold, so the folds stay balanced. Drawn once and used
# at every resolution.
# The July run's selection is reused when it exists (same crowns, so the
# products differ only in their imagery); crown_id values are the July ids.
others_all <- as.data.frame(crowns[crowns$class != design$target_class])
july_selection_file <- file.path("Data", "patches", "nonbaobab_tree_selection.csv")
if (file.exists(july_selection_file)) {
  july_selection <- read.csv(july_selection_file)
  selected_ids <- intersect(july_selection$crown_id[july_selection$site %in% others_all$site],
                            others_all$crown_id)      # July choice, crowns on this image only
  message("class-2 selection reused from the July run: ", length(selected_ids), " crowns")
} else {
  set.seed(design$seed)
  groups     <- split(others_all$crown_id, paste(others_all$site, others_all$fold))
  selected_ids <- unlist(lapply(groups, function(ids) {
    n <- round(settings$nonbaobab_tree_share * length(ids)) # e.g. 30 % of this site x fold
    ids[sample.int(length(ids), n)]
  }), use.names = FALSE)
}
selection <- others_all[others_all$crown_id %in% selected_ids, c("site", "fold", "crown_id")]
dir.create(settings$folder_patches, recursive = TRUE, showWarnings = FALSE)
write.csv(selection, file.path(settings$folder_patches, paste0(prefix, "nonbaobab_tree_selection.csv")), row.names = FALSE)
print(table(site = selection$site, fold = selection$fold))  # class-2 chips per site and fold

for (resolution in sort(unique(catalogue$resolution))) {
  folder <- file.path(settings$folder_patches, paste0(prefix, resolution_label(resolution)))
  unlink(folder, recursive = TRUE); dir.create(folder, recursive = TRUE)
  chip_side_m <- size * resolution                   # ground width of a chip (77 m to 2.07 km)
  
  for (site in unique(catalogue$site)) {
    entry <- catalogue[catalogue$site == site & catalogue$resolution == resolution, ]
    image <- rast(entry$path)
    NAflag(image) <- entry$nodata_value
    origin <- blocks[blocks$site == site, c("origin_x", "origin_y")][1, ] # block grid anchor
    crowns_site <- crowns[crowns$site == site]
    baobabs <- crowns_site[crowns_site$class == design$target_class]
    
    # Negative rule: kept only if its chip holds no baobab crown
    negs <- negatives[negatives$site == site]
    clearance <- if (is.null(settings$negative_clearance_m)) chip_side_m / 2 else settings$negative_clearance_m
    free <- chip_is_free(negs, baobabs, clearance, resolution)
    
    # Background rule: random centres whose chips hold no baobab crown
    set.seed(design$seed + round(resolution * 10) + match(site, unique(catalogue$site)))
    random <- sample_background(areas[areas$site == site], baobabs, chip_side_m / 2, resolution,
                                settings$background_patches_per_site, settings$background_attempts)
    n_random <- if (is.null(random)) 0L else length(random)
    background <- data.frame(site = rep(site, n_random), type = rep("background", n_random),
                             id = seq_len(n_random),
                             x = if (n_random > 0) crds(random)[, 1] else numeric(0),
                             y = if (n_random > 0) crds(random)[, 2] else numeric(0))
    
    # Non-baobab tree chips: centred on class-2 crowns (other tree species)
    others <- crowns_site[crowns_site$class != design$target_class &
                            crowns_site$crown_id %in% selected_ids]   # the sampled share only
    if (!settings$nonbaobab_tree_chips) others <- others[0]
    if (settings$nonbaobab_tree_chips_pure && length(others) > 0) {
      others <- others[chip_is_free(vect(cbind(others$centre_x, others$centre_y), crs = crs(others)),
                                    baobabs, chip_side_m / 2, resolution)]
    }
    
    point_box <- function(px, py) data.frame(xmin = px, xmax = px, ymin = py, ymax = py)
    neg_xy <- crds(negs)[free, , drop = FALSE]
    todo <- rbind(
      cbind(data.frame(site = site, type = "baobab", id = baobabs$crown_id,      # every baobab, centred
                       x = baobabs$centre_x, y = baobabs$centre_y), object_boxes(baobabs)),
      cbind(data.frame(site = rep(site, length(others)), type = rep("nonbaobab_tree", length(others)),
                       id = others$crown_id, x = others$centre_x, y = others$centre_y),
            if (length(others) > 0) object_boxes(others) else point_box(numeric(0), numeric(0))),
      cbind(data.frame(site = rep(site, sum(free)), type = rep("negative", sum(free)), # may be none
                       id = negs$negative_id[free], x = neg_xy[, 1], y = neg_xy[, 2]),
            point_box(neg_xy[, 1], neg_xy[, 2])),
      cbind(background, point_box(background$x, background$y)))
    discarded <- 0L                                  # non-baobab chips dropped by the final check
    
    for (i in seq_len(nrow(todo))) {
      # Crown chips: centred on the crown (pixel 129 of 256) unless that chip
      # runs off the image or into empty areas; then moved, keeping the whole
      # crown inside. Negative and background chips stay centred: their
      # centred position is the one checked to be baobab-free.
      if (todo$type[i] %in% c("baobab", "nonbaobab_tree")) {
        placed <- place_chip(image, todo[i, c("xmin", "xmax", "ymin", "ymax")],
                             todo$x[i], todo$y[i], size)
      } else {
        start_row <- floor((ymax(image) - todo$y[i]) / resolution) + 1 - size / 2
        start_col <- floor((todo$x[i] - xmin(image)) / resolution) + 1 - size / 2
        placed <- list(row_start = start_row, col_start = start_col,
                       pixels = read_window(image, start_row, start_col, size, size),
                       shift_rows = 0, shift_cols = 0)
      }
      row_start <- placed$row_start
      col_start <- placed$col_start
      pixels    <- placed$pixels
      template <- window_template(image, row_start, col_start, size, size)
      label    <- label_matrix(template, baobabs)
      must_be_pure <- todo$type[i] %in% c("negative", "background") ||
        (todo$type[i] == "nonbaobab_tree" && settings$nonbaobab_tree_chips_pure)
      if (must_be_pure && any(label == 1)) {         # safety net: must be purely non-baobab
        discarded <- discarded + 1L; next
      }
      fold     <- fold_matrix(template, site, origin$origin_x, origin$origin_y,
                              design$block_size_m, lookup, crowns_site)
      has_data <- pixels$inside & all_bands_present(pixels$values)       # real, non-empty pixels
      visited  <- as.matrix(rasterize(areas[areas$site == site], template, background = 0),
                            wide = TRUE) == 1        # TRUE inside the visited area
      usable   <- has_data & !is.na(fold) & visited  # may enter the loss
      
      values <- aperm(pixels$values, c(3, 1, 2))     # bands x rows x columns
      values[!is.finite(values)] <- 0                # empty pixels; flagged by has_data
      if (!grepl("^FLT", entry$datatype)) storage.mode(values) <- "integer" # 4 bytes, not 8
      patch <- list(
        image    = values,                           # raw image values, all bands
        has_data = has_data,                         # FALSE = no data or mirrored padding
        label    = label,                            # 1 = baobab, 0 = everything else
        usable   = usable,                           # FALSE = no data, padding, unvisited ground
        fold     = fold)
      file <- file.path(folder, sprintf("%s_%s_%04d.rds", site, todo$type[i], todo$id[i]))
      saveRDS(patch, file)
      
      row <- data.frame(resolution = resolution, site = site, type = todo$type[i], id = todo$id[i],
                        x = todo$x[i], y = todo$y[i], centre_fold = fold[size / 2 + 1, size / 2 + 1],
                        shift_rows = placed$shift_rows, shift_cols = placed$shift_cols, # 0 = centred
                        real_share = mean(has_data), file = file, baobab_pixels = sum(label == 1 & usable))
      for (f in seq_len(design$folds)) {             # per fold: script 04 uses training folds only
        row[[paste0("usable_fold_", f)]] <- sum(usable & fold == f)
        row[[paste0("baobab_fold_", f)]] <- sum(usable & fold == f & label == 1)
      }
      index[[length(index) + 1]] <- row
    }
    chips_kept[[length(chips_kept) + 1]] <- data.frame(
      resolution = resolution, site = site, chip_side_m = chip_side_m,
      negatives = length(negs), negatives_kept = sum(free),
      background_requested = settings$background_patches_per_site, background_kept = n_random,
      nonbaobab_tree_chips = length(others),
      discarded_after_check = discarded)
    message(resolution_label(resolution), " ", site, ": ", nrow(todo) - discarded, " chips (",
            sum(free), " of ", length(negs), " negatives, ", n_random, " background, ",
            length(others), " non-baobab trees)")
  }
}

index <- do.call(rbind, index)
write.csv(index, file.path(settings$folder_patches, paste0(prefix, "patch_index.csv")), row.names = FALSE)
write.csv(data.frame(patch_size = size, folds = design$folds, seed = design$seed,   # passed to script 04
                     bands = catalogue$bands[1], band_names = catalogue$band_names[1],
                     input_scaling = "(value - band mean) / band sd, per resolution; empty pixels = 0"),
          file.path(settings$folder_patches, paste0(prefix, "patch_design.csv")), row.names = FALSE)
file.copy(file.path("Data", "imagery", paste0(prefix, "band_statistics.csv")),  # script 01 -> script 04
          file.path(settings$folder_patches, paste0(prefix, "band_statistics.csv")), overwrite = TRUE)
chips_kept <- do.call(rbind, chips_kept)
write.csv(chips_kept, file.path(settings$folder_outputs, paste0(prefix, "non_baobab_chips.csv")), row.names = FALSE)
print(chips_kept)
stopifnot(all(index$baobab_pixels[index$type %in% c("negative", "background")] == 0)) # pure chips
print(table(index$resolution, paste(index$site, index$type)))
