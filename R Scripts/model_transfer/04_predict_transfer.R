# =============================================================================
# 04_predict_transfer
# Experiment: site transferability at 0.9 m (see T1_prepare_transfer.R).
# Purpose : Probability maps (0-100 %) over each test site's visited area:
#             within-site (runs A, B): each pixel predicted by the model of the
#               training site whose training excluded that pixel's fold
#               (out-of-fold, as script 05)
#             transfer (runs C, D): mean of the five models of the other site
#               (ensemble, as script 07); that site was never seen in training
#           The imagery is scaled with the training site's band statistics.
# =============================================================================

library(terra)
library(torch)

# --- setup ---------------------------------------------------

setwd("~/Chafika/Phiri_et_al_baobab_mapping_with_unet/October_2026/") # project folder (same in every script)
settings <- list(
  resolution    = 0.9,                               # the one spatial grain of this experiment (m)
  sites         = c("kremetart", "mapungubwe"),      # each site is used once as the training site
  folder_transfer_data   = file.path("Data", "transfer"),
  folder_transfer_models = file.path("models", "transfer"),
  folder_transfer_out    = file.path("outputs", "transfer"),
  window_core       = 512L,                          # as script 05
  window_margin     = 64L,
  windows_per_batch = 4L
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
# context 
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

# =============================================================================
# Main
# =============================================================================
terraOptions(progress = 0)
device <- if (cuda_is_available()) torch_device("cuda") else torch_device("cpu")
dir.create(settings$folder_transfer_out, recursive = TRUE, showWarnings = FALSE)
catalogue <- read.csv(file.path("Data", "imagery", "imagery_catalogue.csv"))
crowns    <- vect(file.path("Data", "reference", "crowns.gpkg"))
areas     <- vect(file.path("Data", "reference", "visited_area.gpkg"))
blocks    <- read.csv(file.path("Data", "reference", "blocks.csv"))
design    <- read.csv(file.path("Data", "reference", "cv_design.csv"))
lookup    <- setNames(blocks$fold, paste(blocks$site, blocks$block_row, blocks$block_col, sep = "_"))
model_catalogue <- read.csv(file.path(settings$folder_transfer_models, "model_catalogue_transfer.csv"))
model_catalogue$resolution <- settings$resolution
predictions <- list()

for (train_site in settings$sites) {
  models <- load_models(model_catalogue[model_catalogue$train_site == train_site, ], settings$resolution, device)
  stopifnot(length(models) == design$folds)          # one model per fold
  band_stats <- read.csv(file.path(settings$folder_transfer_data, paste0("band_statistics_", train_site, ".csv")))
  band_stats <- band_stats[order(band_stats$band_index), ]
  
  for (test_site in settings$sites) {
    run <- if (test_site == train_site) "within_site" else "transfer"
    entry <- catalogue[catalogue$site == test_site & abs(catalogue$resolution - settings$resolution) < 1e-9, ]
    image <- rast(entry$path)
    NAflag(image) <- entry$nodata_value
    area  <- intersect(ext(areas[areas$site == test_site]), ext(image)) # visited area's box, within the image
    rows <- c(max(1, rowFromY(image, ymax(area) - 1e-6)), min(nrow(image), rowFromY(image, ymin(area) + 1e-6)))
    cols <- c(max(1, colFromX(image, xmin(area) + 1e-6)), min(ncol(image), colFromX(image, xmax(area) - 1e-6)))
    output_file <- file.path(settings$folder_transfer_out, sprintf("%s_on_%s_probability.tif", train_site, test_site))
    message(train_site, " -> ", test_site, " (", run, ")")
    
    if (run == "within_site") {                     # out-of-fold, as script 05
      origin <- blocks[blocks$site == test_site, c("origin_x", "origin_y")][1, ]
      crowns_site <- crowns[crowns$site == test_site]
      fold_of_core <- function(row_start, col_start, size) {
        template <- window_template(image, row_start, col_start, size, size)
        fold_matrix(template, test_site, origin$origin_x, origin$origin_y, design$block_size_m, lookup, crowns_site)
      }
      predict_region(image, models, band_stats, settings, device, output_file, rows = rows, cols = cols,
                     mode = "out_of_fold", fold_of_core = fold_of_core)
    } else {                                       # transfer: mean of the five models
      predict_region(image, models, band_stats, settings, device, output_file, rows = rows, cols = cols,
                     mode = "ensemble")
    }
    predictions[[length(predictions) + 1]] <- data.frame(train_site = train_site, test_site = test_site,
                                                         run = run, resolution = settings$resolution, path = output_file)
  }
}
write.csv(do.call(rbind, predictions), file.path(settings$folder_transfer_out, "prediction_catalogue_transfer.csv"),
          row.names = FALSE)
