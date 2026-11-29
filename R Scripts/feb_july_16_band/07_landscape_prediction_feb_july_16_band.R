# =============================================================================
# 07_landscape_prediction_feb_july_16_band
# -----------------------------------------------------------------------------
# PRODUCT: Kremetart 16-band stack: July 8 bands + February 8 bands
# Every file this script reads or writes carries the prefix "feb_july_16_band_" so
# nothing from the July 8-band run is overwritten.
# -----------------------------------------------------------------------------
# Purpose : Full-landscape baobab maps for each site and resolution, using
#           the mean probability of the k fold models (an ensemble). Averaging
#           k models trained on different data is steadier than any one model.
# =============================================================================

library(terra)
library(torch)

# --- Settings for this step ---------------------------------------------------
setwd("~/Chafika/Phiri_et_al_baobab_mapping_with_unet/October_2026/") # project folder (same in every script)
prefix <- "feb_july_16_band_"                              # added to every product name
settings <- list(
  window_core       = 512L,                          # pixels kept from each prediction window
  window_margin     = 64L,                           # context added on each side, then discarded
  windows_per_batch = 4L,                            # windows sent to the network together
  display_bands     = c(red = 5L, green = 3L, blue = 2L), # true colour from the July bands 5, 3, 2
  # (use 13, 11, 10 for February true colour)
  folder_landscape  = file.path("outputs", "landscape")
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
# standardise_bands(): (value - band mean) / band sd for each band, empty
# pixels -> 0. Uses the statistics saved with the models, so prediction
# scales the imagery exactly as training did.
# -----------------------------------------------------------------------------
standardise_bands <- function(values, band_mean, band_sd) {
  for (b in seq_len(dim(values)[3])) values[, , b] <- (values[, , b] - band_mean[b]) / band_sd[b]
  values[!is.finite(values)] <- 0                    # missing pixels become the band mean
  values
}

# -----------------------------------------------------------------------------
# load_models(): the trained networks listed in the model catalogue for one
# resolution, in fold order, in evaluation mode (dropout off, batch
# normalisation fixed). Each file holds the whole model, so the U-Net code
# is not needed here.
# -----------------------------------------------------------------------------
load_models <- function(model_catalogue, resolution, device) {
  rows <- model_catalogue[abs(model_catalogue$resolution - resolution) < 1e-9, ]
  rows <- rows[order(rows$fold), ]
  lapply(rows$path, function(path) {
    model <- torch_load(path)
    model$to(device = device)
    model$eval()
    model
  })
}

# -----------------------------------------------------------------------------
# run_model(): probabilities for a batch of windows.
# batch is an R array (windows x 3 x height x width), already scaled.
# Returns an R array (windows x height x width) of values 0-1.
# -----------------------------------------------------------------------------
run_model <- function(model, batch, device) {
  x <- torch_tensor(batch, dtype = torch_float())$to(device = device)
  with_no_grad({
    probability <- torch_sigmoid(model(x))           # logits -> probability
  })
  array(as_array(probability$cpu()), dim = dim(batch)[c(1, 3, 4)]) # drop the channel dimension
}

# -----------------------------------------------------------------------------
# predict_region(): writes a probability map (0-100 %) for rows/columns of an
# image. Each window is window_core + 2 x window_margin pixels wide; only
# the core is kept, so every kept pixel had at least 'margin' pixels of
# context (Wagner et al. 2019 used the same crop-and-keep-centre approach).
#
# mode = "ensemble"     : mean probability of all fold models
# mode = "out_of_fold"  : each pixel predicted only by the model whose
#                         training never saw that pixel's fold (fold_of_core
#                         supplies the fold of every core pixel)
# -----------------------------------------------------------------------------
predict_region <- function(image, models, band_stats, settings, device, output_file,
                           rows = c(1, nrow(image)), cols = c(1, ncol(image)),
                           mode = c("ensemble", "out_of_fold"), fold_of_core = NULL) {
  mode   <- match.arg(mode)
  core   <- settings$window_core
  margin <- settings$window_margin
  size   <- core + 2 * margin
  n_rows <- rows[2] - rows[1] + 1
  n_cols <- cols[2] - cols[1] + 1
  
  output <- window_template(image, rows[1], cols[1], n_rows, n_cols) # georeferenced output grid
  names(output) <- "baobab_probability_percent"
  writeStart(output, output_file, overwrite = TRUE,  # open the file for writing in strips
             datatype = "INT1U", NAflag = 255,       # 0-100 %, 255 = no data
             gdal = "COMPRESS=DEFLATE")              # strips, not tiles: written row by row
  col_starts <- seq(cols[1], cols[2], by = core)     # left edge of each window core
  
  for (strip_start in seq(rows[1], rows[2], by = core)) {
    strip_rows <- min(core, rows[2] - strip_start + 1)
    strip <- matrix(NA_real_, strip_rows, n_cols)    # probabilities for this strip
    
    for (group in split(col_starts, ceiling(seq_along(col_starts) / settings$windows_per_batch))) {
      batch <- array(0, c(length(group), nlyr(image), size, size)) # windows x bands x H x W
      has_data <- vector("list", length(group))
      for (w in seq_along(group)) {
        pixels <- read_window(image, strip_start - margin, group[w] - margin, size, size)
        batch[w, , , ] <- aperm(standardise_bands(pixels$values, band_stats$mean, band_stats$sd),
                                c(3, 1, 2))
        has_data[[w]]  <- pixels$inside & all_bands_present(pixels$values)
      }
      
      if (mode == "ensemble") {
        probability <- Reduce(`+`, lapply(models, run_model, batch = batch, device = device)) /
          length(models)                # average of the k fold models
      } else {
        probability <- array(NA_real_, c(length(group), size, size))
        folds <- lapply(seq_along(group), function(w)  # fold of every pixel in each window
          fold_of_core(strip_start - margin, group[w] - margin, size))
        for (k in sort(unique(unlist(folds)))) {     # only models actually needed here
          p_k <- run_model(models[[k]], batch, device)
          for (w in seq_along(group)) {
            take <- !is.na(folds[[w]]) & folds[[w]] == k
            probability[w, , ][take] <- p_k[w, , ][take]
          }
        }
      }
      
      for (w in seq_along(group)) {                  # keep only the window core
        keep_cols <- group[w]:min(group[w] + core - 1, cols[2])
        inner_r <- margin + seq_len(strip_rows)
        inner_c <- margin + seq_along(keep_cols)
        p <- probability[w, inner_r, inner_c, drop = FALSE][1, , , drop = TRUE]
        p <- matrix(p, nrow = strip_rows)
        p[!has_data[[w]][inner_r, inner_c]] <- NA    # no prediction on empty pixels
        strip[, keep_cols - cols[1] + 1] <- p
      }
    }
    writeValues(output, as.vector(t(round(strip * 100))), # row by row, as percent
                start = strip_start - rows[1] + 1, nrows = strip_rows)
    message("  rows ", strip_start, "-", strip_start + strip_rows - 1, " of ", rows[2])
  }
  writeStop(output)
  rast(output_file)
}

# -----------------------------------------------------------------------------
# probability_to_objects(): connected groups of baobab pixels -> polygons.
# Eight-neighbour connection joins pixels that touch at corners, which keeps
# a crown whole when it is only a few pixels wide.
# -----------------------------------------------------------------------------
probability_to_objects <- function(probability, settings, area = NULL) {
  baobab <- ifel(probability >= settings$probability_threshold * 100, 1, NA) # 1 = baobab, else empty
  groups <- patches(baobab, directions = 8)          # number each connected group
  objects <- as.polygons(groups)                     # one polygon per group
  if (length(objects) == 0) return(objects)
  names(objects) <- "object_id"
  objects$area_m2 <- expanse(objects)
  objects <- objects[objects$area_m2 >= settings$min_object_area_m2]
  if (!is.null(area) && length(objects) > 0) {       # keep objects centred in the visited area
    inside <- relate(centroids(objects, inside = TRUE), area, "intersects")
    objects <- objects[apply(inside, 1, any)]
  }
  objects$mean_probability <- extract(probability, objects, fun = mean, na.rm = TRUE)[, 2] / 100
  objects
}

# =============================================================================
# Main
# =============================================================================
terraOptions(progress = 0)
device <- if (cuda_is_available()) torch_device("cuda") else torch_device("cpu")

catalogue       <- read.csv(file.path("Data", "imagery", paste0(prefix, "imagery_catalogue.csv")))      # script 01
model_catalogue <- read.csv(file.path("models", paste0(prefix, "model_catalogue.csv")))                 # script 04
band_statistics <- read.csv(file.path("models", paste0(prefix, "band_statistics.csv")))
evaluation      <- read.csv(file.path("outputs", "evaluation", paste0(prefix, "evaluation_design.csv"))) # script 06
settings$min_object_area_m2    <- evaluation$min_object_area_m2[1]
counts <- list()

for (resolution in sort(unique(model_catalogue$resolution))) {
  models <- load_models(model_catalogue, resolution, device)
  settings$probability_threshold <-                  # same threshold as the evaluation used
    evaluation$probability_threshold[abs(evaluation$resolution - resolution) < 1e-9]
  band_stats <- band_statistics[abs(band_statistics$resolution - resolution) < 1e-9, ]
  band_stats <- band_stats[order(band_stats$band_index), ]
  folder <- file.path(settings$folder_landscape, paste0(prefix, resolution_label(resolution)))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  
  for (site in unique(catalogue$site)) {
    entry <- catalogue[catalogue$site == site & abs(catalogue$resolution - resolution) < 1e-9, ]
    image <- rast(entry$path)
    NAflag(image) <- entry$nodata_value
    message(resolution_label(resolution), " ", site, ": landscape prediction")
    probability <- predict_region(image, models, band_stats, settings, device,
                                  output_file = file.path(folder, paste0(site, "_probability.tif")),
                                  mode = "ensemble")
    
    baobabs <- probability_to_objects(probability, settings)  # whole image, no area limit
    writeVector(baobabs, file.path(folder, paste0(site, "_baobabs.gpkg")), overwrite = TRUE)
    counts[[length(counts) + 1]] <- data.frame(
      resolution = resolution, site = site, predicted_baobabs = length(baobabs),
      crown_area_ha = if (length(baobabs) > 0) sum(baobabs$area_m2) / 1e4 else 0,
      image_area_km2 = entry$rows * entry$cols * resolution^2 / 1e6)
    
    # Map: coarsest true-colour image as backdrop, predicted baobabs as dots
    coarsest <- catalogue[catalogue$site == site, ]
    backdrop <- rast(coarsest$path[which.max(coarsest$resolution)])
    png(file.path(folder, paste0(site, "_map.png")), width = 2400, height = 1600, res = 200)
    plotRGB(backdrop, r = settings$display_bands[["red"]], g = settings$display_bands[["green"]],
            b = settings$display_bands[["blue"]], stretch = "lin", axes = TRUE,
            main = sprintf("%s: predicted baobabs from %s imagery (%d objects)",
                           site, resolution_label(resolution), length(baobabs)))
    if (length(baobabs) > 0) {
      points(crds(centroids(baobabs, inside = TRUE)), pch = 21, cex = 0.5,
             bg = "yellow", col = "black", lwd = 0.3)
    }
    bar_m <- signif((xmax(backdrop) - xmin(backdrop)) / 5, 1)  # scale bar about a fifth of the map width
    sbar(bar_m, xy = "bottomleft", type = "bar", divs = 4, below = "metres", cex = 0.8)
    north(xy = "topleft", type = 2)                  # north arrow
    legend("bottomright", legend = "Predicted baobab (crown centre)", pch = 21,
           pt.bg = "yellow", bg = "white", cex = 0.8)
    invisible(dev.off())
  }
}

counts <- do.call(rbind, counts)
print(counts)
write.csv(counts, file.path(settings$folder_landscape, paste0(prefix, "landscape_counts.csv")), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(settings$folder_landscape, paste0(prefix, "session_info.txt")))
