# =============================================================================
# 01_aggregate_images_feb_july_16_band
# -----------------------------------------------------------------------------
# PRODUCT: Kremetart 16-band stack: July 8 bands + February 8 bands
# Every file this script writes carries the prefix "feb_july_16_band_" so
# nothing from the July or February 8-band runs is overwritten.
# -----------------------------------------------------------------------------
# Purpose : Stacks the July and February pan-sharpened 8-band WorldView-3
#           images of Kremetart into one 16-band image at 0.3 m (bands 1-8 =
#           July, 9-16 = February), writes it with its 0.9, 2.7 and 8.1 m
#           versions (3 x 3 means, three times, exactly as for the 8-band
#           images), and records per-band statistics for standardising.
# =============================================================================

library(terra)                                       # raster reading, writing and aggregation

# --- Setup

setwd("~/Chafika/Phiri_et_al_baobab_mapping_with_unet/October_2026/") # project folder (same in every script)

prefix <- "feb_july_16_band_"                        # added to every product name
wv3_bands <- c("coastal", "blue", "green", "yellow", # WorldView-3 multispectral band order
               "red", "red_edge", "nir1", "nir2")
settings <- list(
  site            = "kremetart",
  july_image      = file.path("Data", "Satellite_images", "krem_july_pansharpened.tif"),
  february_image  = file.path("Data", "Satellite_images", "krem_february_coreg.tif"), 
  band_names      = c(paste0("july_", wv3_bands), paste0("feb_", wv3_bands)), # 16 bands, July first
  resolutions        = c(0.3, 0.9, 2.7, 8.1),        # metres; first = original
  aggregation_factor = 3L,                           # 3 x 3 pixels averaged into one
  nodata_value       = NULL,                         # NULL: use the NoData value stored in each file
  february_partial_nodata_empty = TRUE,              # TRUE: a February pixel with NoData in ANY band
  # is empty (65535 is not a real reading)
  resample_method    = "near",                       # if the grids differ: nearest neighbour keeps
  # the original February values ("bilinear" smooths)
  working_crs        = "EPSG:32735",                 # WGS 84 / UTM 35S (metres)
  tile_size          = 64L,                          # GeoTIFF tile side; 64 keeps 16-band strips small in memory
  sample_cells       = 200000L,                      # cells per resolution for band statistics
  gdal_cache_mb      = 2048,                         # GDAL write cache (MB)
  folder_imagery     = file.path("Data", "imagery")
)

# =============================================================================
# Functions (as in 01_aggregate_imagery.R, plus the stacking step)
# =============================================================================

# resolution_label(): 0.3 -> "0.3m"; used in file names and tables
resolution_label <- function(resolution) sprintf("%.1fm", resolution)

# -----------------------------------------------------------------------------
# file_nodata(): the NoData value written in a GeoTIFF's header (NA if none).
# -----------------------------------------------------------------------------
file_nodata <- function(path) {
  line <- grep("NoData Value=", describe(path), value = TRUE)
  if (length(line) == 0) return(NA_real_)
  as.numeric(sub(".*NoData Value=", "", line[1]))
}

# -----------------------------------------------------------------------------
# restore_partial_nodata(): a pixel is empty only when every band is
# missing; a band missing on its own held a genuine reading equal to the
# NoData value (for example a saturated band), which is put back.
# -----------------------------------------------------------------------------
restore_partial_nodata <- function(values, nodata_value) {
  missing <- is.na(values)
  empty <- missing[, , 1]                            # TRUE where every band is missing
  for (b in seq_len(dim(values)[3])[-1]) empty <- empty & missing[, , b]
  for (b in seq_len(dim(values)[3])) {
    values[, , b][missing[, , b] & !empty] <- nodata_value
  }
  values
}

# -----------------------------------------------------------------------------
# block_mean_3x3(): mean of each 3 x 3 block of a matrix, ignoring NA.
# -----------------------------------------------------------------------------
block_mean_3x3 <- function(m) {
  nr <- ceiling(nrow(m) / 3) * 3; nc <- ceiling(ncol(m) / 3) * 3
  padded <- matrix(NA_real_, nr, nc)
  padded[seq_len(nrow(m)), seq_len(ncol(m))] <- m
  blocks <- aperm(array(padded, c(3, nr / 3, 3, nc / 3)), c(1, 3, 2, 4)) # 3 x 3 x block rows x block cols
  dim(blocks) <- c(9, (nr / 3) * (nc / 3))           # one column per block
  means <- colMeans(blocks, na.rm = TRUE)            # NaN where all nine are missing
  means[is.nan(means)] <- NA
  matrix(means, nr / 3, nc / 3)
}

# -----------------------------------------------------------------------------
# keep_off_nodata(): a value equal to the NoData value would be read back as
# empty; it is moved one step into the valid range.
# -----------------------------------------------------------------------------
keep_off_nodata <- function(values, nodata_value) {
  step <- if (nodata_value <= 0) 1 else -1           # NoData at the bottom (0) or top (e.g. 65535)
  values[!is.na(values) & values == nodata_value] <- nodata_value + step
  values
}

# write_options(): tiled, lossless, large-file-safe GeoTIFF
write_options <- function(settings) {
  c("COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES",
    paste0("BLOCKXSIZE=", settings$tile_size), paste0("BLOCKYSIZE=", settings$tile_size),
    "BIGTIFF=IF_SAFER")                              # files over 4 GB need BigTIFF
}

# -----------------------------------------------------------------------------
# write_stack_first_two(): one pass through both dates, strip by strip,
# writing the 16-band 0.3 m stack and its 0.9 m average together.
#   * bands 1-8 = July, 9-16 = February (already on the July grid)
#   * a pixel empty in either date is empty in all 16 bands
#   * a February value equal to the July NoData value (used for the stack)
#     is moved one step so it is not read back as empty
# A strip is 3 tiles tall, so whole tiles are written once each.
# -----------------------------------------------------------------------------
write_stack_first_two <- function(july, february, path_03, path_09, nodata_value,
                                  february_nodata, datatype, settings) {
  factor     <- settings$aggregation_factor
  strip_rows <- factor * settings$tile_size
  is_integer <- !grepl("^FLT", datatype)
  n_bands    <- nlyr(july) + nlyr(february)          # 16
  
  stack03 <- rast(july, nlyrs = n_bands)             # July grid, 16 layers
  names(stack03) <- settings$band_names
  coarse <- rast(nrows = ceiling(nrow(july) / factor), ncols = ceiling(ncol(july) / factor),
                 nlyrs = n_bands, crs = crs(july), xmin = xmin(july), ymax = ymax(july),
                 xmax = xmin(july) + ceiling(ncol(july) / factor) * factor * res(july)[1],
                 ymin = ymax(july) - ceiling(nrow(july) / factor) * factor * res(july)[2])
  names(coarse) <- settings$band_names
  
  writeStart(stack03, path_03, overwrite = TRUE, datatype = datatype,
             NAflag = nodata_value, gdal = write_options(settings))
  writeStart(coarse, path_09, overwrite = TRUE, datatype = datatype,
             NAflag = nodata_value, gdal = write_options(settings))
  readStart(july); readStart(february)
  for (first_row in seq(1, nrow(july), by = strip_rows)) {
    n <- min(strip_rows, nrow(july) - first_row + 1)
    july_block <- readValues(july, row = first_row, nrows = n, col = 1, ncols = ncol(july), mat = TRUE)
    feb_block  <- readValues(february, row = first_row, nrows = n, col = 1, ncols = ncol(july), mat = TRUE)
    if (settings$february_partial_nodata_empty) {   # February NoData in any band -> pixel empty
      feb_block[rowSums(is.na(feb_block)) > 0, ] <- NA
    }
    if (february_nodata != nodata_value) feb_block <- keep_off_nodata(feb_block, nodata_value) # real values
    # equal to the stack's NoData (July's) move one step
    empty <- rowSums(!is.na(july_block)) == 0 | rowSums(!is.na(feb_block)) == 0 # either date empty
    block <- cbind(july_block, feb_block); rm(july_block, feb_block)
    block[empty, ] <- NA
    writeValues(stack03, block, start = first_row, nrows = n) # 0.3 m stack
    
    values <- array(NA_real_, c(n, ncol(july), n_bands))
    for (b in seq_len(n_bands)) values[, , b] <- matrix(block[, b], nrow = n, byrow = TRUE)
    rm(block)
    values <- restore_partial_nodata(values, nodata_value)
    cells <- sapply(seq_len(n_bands), function(b) {
      m <- block_mean_3x3(values[, , b])
      if (is_integer) m <- floor(m + 0.5)            # round halves up, as in write_next()
      as.vector(t(keep_off_nodata(m, nodata_value)))  # row by row
    })
    writeValues(coarse, cells, start = (first_row - 1) / factor + 1, nrows = ceiling(n / factor))
  }
  readStop(july); readStop(february)
  writeStop(stack03)
  writeStop(coarse)
}

# -----------------------------------------------------------------------------
# write_next(): one further 3 x 3 averaging with terra (0.9 -> 2.7 -> 8.1).
# -----------------------------------------------------------------------------
write_next <- function(previous, path, nodata_value, datatype, settings) {
  coarser <- aggregate(previous, fact = settings$aggregation_factor, fun = "mean", na.rm = TRUE)
  if (!grepl("^FLT", datatype)) coarser <- floor(coarser + 0.5) # round halves up
  coarser <- classify(coarser, cbind(nodata_value,   # mean equal to NoData -> one step inside
                                     nodata_value + if (nodata_value <= 0) 1 else -1))
  writeRaster(coarser, path, overwrite = TRUE, datatype = datatype,
              NAflag = nodata_value, gdal = write_options(settings))
}

# =============================================================================
# Main
# =============================================================================
dir.create(settings$folder_imagery, recursive = TRUE, showWarnings = FALSE)
terraOptions(progress = 0)
setGDALconfig("GDAL_CACHEMAX", as.character(settings$gdal_cache_mb))
site <- settings$site

july     <- rast(settings$july_image)
february <- rast(settings$february_image)
for (image in list(july, february)) {                # both must be the 8-band 0.3 m product in UTM 35S
  stopifnot(nlyr(image) == length(wv3_bands))
  stopifnot(isTRUE(all.equal(res(image)[1], settings$resolutions[1], tolerance = 1e-6)))
  stopifnot(same.crs(image, settings$working_crs))
}
july_nodata <- if (is.null(settings$nodata_value)) file_nodata(settings$july_image) else settings$nodata_value
feb_nodata  <- if (is.null(settings$nodata_value)) file_nodata(settings$february_image) else settings$nodata_value
if (!is.finite(july_nodata) || !is.finite(feb_nodata)) {
  stop("a file stores no NoData value; set settings$nodata_value")
}
NAflag(july) <- july_nodata; NAflag(february) <- feb_nodata
datatype <- datatype(july)[1]
if (datatype(february)[1] != datatype) {
  stop("July (", datatype, ") and February (", datatype(february)[1], ") images differ in data type")
}
message("July: NoData = ", july_nodata, "; February: NoData = ", feb_nodata, "; ", datatype)

paths <- file.path(settings$folder_imagery,          # every resolution, 0.3 m included
                   paste0(prefix, site, "_", resolution_label(settings$resolutions), ".tif"))

if (all(file.exists(paths))) {                       # already done: skip (delete files to redo)
  message(site, ": images exist, skipped")
} else {
  # February on the July pixel grid (only if the grids differ)
  if (!compareGeom(july, february, stopOnError = FALSE)) {
    aligned_path <- file.path(settings$folder_imagery, paste0(prefix, "february_aligned_0.3m.tif"))
    message("February grid differs from July: resampling (", settings$resample_method, ") to ", aligned_path)
    february <- resample(february, july, method = settings$resample_method, filename = aligned_path,
                         overwrite = TRUE, wopt = list(datatype = datatype, NAflag = feb_nodata,
                                                       gdal = write_options(settings)))
    NAflag(february) <- feb_nodata
  }
  write_stack_first_two(july, february, paths[1], paths[2], july_nodata, feb_nodata, datatype, settings)
  message(site, ": written ", paths[1], " and ", paths[2])
  for (i in 3:length(paths)) {
    write_next(rast(paths[i - 1]), paths[i], july_nodata, datatype, settings)
    message(site, ": written ", paths[i])
  }
}

catalogue <- list(); samples <- list()
for (i in seq_along(paths)) {                        # record every image for later scripts
  image <- rast(paths[i])
  catalogue[[i]] <- data.frame(
    site = site, resolution = settings$resolutions[i], path = paths[i],
    rows = nrow(image), cols = ncol(image), bands = nlyr(image),
    band_names = paste(settings$band_names, collapse = " "),
    xmin = xmin(image), ymax = ymax(image),
    datatype = datatype, nodata_value = july_nodata, crs = settings$working_crs)
  set.seed(2026L + i)                                # regular sample for band statistics (no labels)
  values <- spatSample(image, min(settings$sample_cells, ncell(image)), method = "regular")
  names(values) <- settings$band_names
  samples[[i]] <- cbind(resolution = settings$resolutions[i], values)
}
catalogue <- do.call(rbind, catalogue)
write.csv(catalogue, file.path(settings$folder_imagery, paste0(prefix, "imagery_catalogue.csv")), row.names = FALSE)

samples <- do.call(rbind, samples)
band_statistics <- do.call(rbind, lapply(settings$resolutions, function(r) {
  s <- samples[samples$resolution == r, settings$band_names]
  data.frame(resolution = r, band = settings$band_names, band_index = seq_along(settings$band_names),
             mean = sapply(s, mean, na.rm = TRUE), sd = sapply(s, sd, na.rm = TRUE))
}))
write.csv(band_statistics, file.path(settings$folder_imagery, paste0(prefix, "band_statistics.csv")), row.names = FALSE)

print(catalogue[, c("site", "resolution", "rows", "cols", "bands", "datatype")])
print(band_statistics[band_statistics$resolution == settings$resolutions[1], ])