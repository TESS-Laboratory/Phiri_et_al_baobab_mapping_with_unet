# =============================================================================
# 09_prediction_maps
# Purpose : produces maps of predicted baobabs at 0.9 m, one per site
#           (Kremetart, Mapungubwe), on the July true-colour image
#           (WorldView-3 bands 5, 3, 2):
#             (a) the whole landscape, every predicted baobab as a dot
#                 (ensemble of the five fold models, script 07), with a red
#                 box marking the zoomed area
#             (b) the zoomed area at full 0.9 m detail, with the out-of-fold
#                 predictions of script 06 compared with the reference crowns:
#                   yellow  : predicted, matches a reference baobab (true positive)
#                   magenta : predicted, no reference baobab (false positive)
#                   red     : reference baobab not detected (false negative)
# =============================================================================

library(terra)                                       # imagery, vectors and map drawing

# --- setup ---------------------------------------------------

setwd("~/Chafika/Phiri_et_al_baobab_mapping_with_unet/October_2026/") # project folder (same in every script)
settings <- list(
  resolution     = 0.9,                              # pixel size mapped (m)
  sites          = c(kremetart = "Kremetart", mapungubwe = "Mapungubwe"), # file name -> printed name
  figure_numbers = c(kremetart = 1, mapungubwe = 2), # Figure S1, Figure S2
  display_bands  = c(red = 5, green = 3, blue = 2),  # WorldView-3 true colour
  zoom_size_m    = c(width = 450, height = 300),     # size of the zoomed area
  zoom_centres   = list(),                           # optional fixed centres, e.g.
  # list(kremetart = c(x = 712340, y = 7543210));
  # sites not listed: the window holding the most
  # reference baobabs inside the visited area
  colours        = c(true_pos = "#FFFF00", false_pos = "#FF00FF", false_neg = "#FF0000",
                     dots = "#FFFF00", box = "#FF0000"),
  font_family    = "Arial",
  text_size_pt   = 9,                                # body text of the map (Elsevier minimum 7 pt)
  width_mm       = 190,                              # full page width
  height_mm      = 235,
  dpi            = 600,                              # combination art: Elsevier minimum 500 dpi
  folder_figures = file.path("outputs", "figures")
)

# =============================================================================
# Functions
# =============================================================================

# -----------------------------------------------------------------------------
# match_objects(): the matching rule of script 06, unchanged: one-to-one pairs
# of predicted objects and reference crowns, highest overlap first; any
# overlap counts as a match. Returns which crowns and which objects matched.
# -----------------------------------------------------------------------------
match_objects <- function(predicted, reference) {
  ref_matched  <- rep(FALSE, length(reference))
  pred_matched <- rep(FALSE, length(predicted))
  if (length(predicted) == 0 || length(reference) == 0) {
    return(list(reference = ref_matched, predicted = pred_matched))
  }
  predicted$object_id <- seq_along(predicted); predicted$pred_area <- expanse(predicted)
  reference$ref_row   <- seq_along(reference); reference$ref_area  <- expanse(reference)
  pieces <- intersect(predicted[, c("object_id", "pred_area")], reference[, c("ref_row", "ref_area")])
  if (length(pieces) > 0) {
    pairs <- as.data.frame(pieces)
    pairs$overlap <- expanse(pieces)
    pairs <- aggregate(overlap ~ object_id + ref_row + pred_area + ref_area, pairs, sum)
    pairs$iou <- pairs$overlap / (pairs$pred_area + pairs$ref_area - pairs$overlap)
    pairs <- pairs[pairs$overlap > 0, ]
    pairs <- pairs[order(-pairs$iou), ]
    for (i in seq_len(nrow(pairs))) {                # greedy one-to-one assignment
      if (pred_matched[pairs$object_id[i]] || ref_matched[pairs$ref_row[i]]) next
      pred_matched[pairs$object_id[i]] <- TRUE
      ref_matched[pairs$ref_row[i]]    <- TRUE
    }
  }
  list(reference = ref_matched, predicted = pred_matched)
}

# -----------------------------------------------------------------------------
# choose_zoom(): extent of the zoomed area. A fixed centre from the settings
# if given; otherwise the window (zoom_size_m) centred on a reference baobab
# that holds the most reference baobabs, using only crowns inside the visited
# area and the image, and keeping the window inside the image.
# -----------------------------------------------------------------------------
choose_zoom <- function(site, baobabs, area, image, settings) {
  half <- settings$zoom_size_m / 2
  if (!is.null(settings$zoom_centres[[site]])) {
    centre <- settings$zoom_centres[[site]]
  } else {
    points <- vect(cbind(baobabs$centre_x, baobabs$centre_y), crs = crs(baobabs))
    usable <- relate(points, area, "intersects")[, 1] & relate(points, ext(image), "intersects")[, 1]
    xy <- cbind(baobabs$centre_x, baobabs$centre_y)[usable, , drop = FALSE]
    if (nrow(xy) == 0) stop(site, ": no reference baobabs inside the visited area and the image")
    counts <- sapply(seq_len(nrow(xy)), function(i)  # baobabs within the window around crown i
      sum(abs(xy[, 1] - xy[i, 1]) <= half[["width"]] & abs(xy[, 2] - xy[i, 2]) <= half[["height"]]))
    centre <- xy[which.max(counts), ]
  }
  x <- min(max(centre[[1]], xmin(image) + half[["width"]]),  xmax(image) - half[["width"]])  # stay inside
  y <- min(max(centre[[2]], ymin(image) + half[["height"]]), ymax(image) - half[["height"]])
  ext(x - half[["width"]], x + half[["width"]], y - half[["height"]], y + half[["height"]])
}

# -----------------------------------------------------------------------------
# scale_bar(): a scale bar on a white panel in the lower-left corner of a map,
# about a quarter of the map width, rounded to 1, 2 or 5 x 10^n metres;
# labelled in km when 1 km or longer.
# -----------------------------------------------------------------------------
scale_bar <- function(map_extent, cex) {
  width <- xmax(map_extent) - xmin(map_extent); height <- ymax(map_extent) - ymin(map_extent)
  target <- width / 4
  steps  <- c(1, 2, 5) * 10^floor(log10(target))
  length_m <- max(steps[steps <= target])
  in_km <- length_m >= 1000
  labels <- if (in_km) c("0", format(length_m / 2000), format(length_m / 1000)) else
    c("0", format(length_m / 2), format(length_m))
  x0 <- xmin(map_extent) + 0.03 * width; y0 <- ymin(map_extent) + 0.05 * height
  rect(xmin(map_extent), ymin(map_extent), x0 + length_m + 0.05 * width, y0 + 0.11 * height,
       col = "white", border = NA)
  sbar(length_m, xy = c(x0, y0), type = "bar", divs = 4, below = if (in_km) "km" else "m",
       labels = labels, cex = cex)
}

# -----------------------------------------------------------------------------
# draw_map(): draws one site's two-panel map on the open graphics device.
# caption: text placed under the map (PDF version), or NULL.
# Returns the counts of true positives, false positives and false negatives
# inside the zoomed area.
# -----------------------------------------------------------------------------
draw_map <- function(layers, settings, caption = NULL) {
  cex <- settings$text_size_pt / 12                  # base graphics: cex 1 = 12 pt
  heights <- if (is.null(caption)) c(0.95, 1.3, 0.2) else c(0.95, 1.3, 0.2, 0.30)
  layout(matrix(seq_along(heights), ncol = 1), heights = heights)
  par(family = settings$font_family, cex = 1, mar = c(1, 1, 2.2, 1), oma = c(0, 0, 0, 0))
  bands <- settings$display_bands
  
  # (a) whole landscape --------------------------------------------------------
  plotRGB(layers$image, r = bands[["red"]], g = bands[["green"]], b = bands[["blue"]],
          stretch = "lin", colNA = "white", axes = FALSE, mar = c(1, 1, 2.2, 1),
          maxcell = layers$cells_overview)
  if (length(layers$landscape) > 0) {
    points(crds(centroids(layers$landscape, inside = TRUE)), pch = 16, cex = 0.25,
           col = settings$colours[["dots"]])
  }
  z <- layers$zoom
  rect(xmin(z), ymin(z), xmax(z), ymax(z), border = settings$colours[["box"]], lwd = 1.8)
  title(main = sprintf("(a) %s: predicted baobabs, July true colour, %.1f m", layers$site_name,
                       settings$resolution), adj = 0, cex.main = cex * 1.1, font.main = 2)
  scale_bar(ext(layers$image), cex)
  north(xy = "topleft", type = 2, cex = cex)
  box_corners <- c(grconvertX(c(xmin(z), xmax(z)), "user", "ndc"), grconvertY(ymin(z), "user", "ndc"))
  
  # (b) zoomed area ---------------------------------------------------------------
  plotRGB(layers$zoom_image, r = bands[["red"]], g = bands[["green"]], b = bands[["blue"]],
          stretch = "lin", colNA = "white", axes = FALSE, mar = c(1, 1, 2.2, 1),
          maxcell = ncell(layers$zoom_image))
  lines(layers$false_neg, col = settings$colours[["false_neg"]], lwd = 1.6)
  lines(layers$true_pos,  col = settings$colours[["true_pos"]],  lwd = 1.6)
  lines(layers$false_pos, col = settings$colours[["false_pos"]], lwd = 1.6)
  title(main = "(b) Zoomed area (red box in a)", adj = 0, cex.main = cex * 1.1, font.main = 2)
  scale_bar(z, cex)
  north(xy = "topleft", type = 2, cex = cex)
  zoom_corners <- c(grconvertX(c(xmin(z), xmax(z)), "user", "ndc"), grconvertY(ymax(z), "user", "ndc"))
  
  # legend --------------------------------------------------------------------------
  par(mar = c(0, 1, 0, 1), xpd = NA); plot.new()      # xpd: symbols may sit in the margin
  legend("center", ncol = 2, bty = "n", cex = cex * 1.05,
         lty = c(0, 1, 1, 1), lwd = c(1, 2.5, 2.5, 2.5), pch = c(16, NA, NA, NA), pt.cex = 1.2,
         seg.len = 2,
         col = c("#C9C900", "#C9C900", settings$colours[["false_pos"]], settings$colours[["false_neg"]]),
         legend = c("(a) Predicted baobab (ensemble)",
                    "(b) Predicted, matches a reference baobab (true positive)",
                    "(b) Predicted, no reference baobab (false positive)",
                    "(b) Reference baobab not detected (false negative)"))
  
  # caption (PDF version) ------------------------------------------------------------
  if (!is.null(caption)) {
    par(mar = c(0, 1, 0, 1)); plot.new()
    words <- strsplit(caption, " ")[[1]]; lines_out <- character(0); line <- ""
    for (w in words) {                               # wrap to the page width, measured in the font used
      candidate <- if (line == "") w else paste(line, w)
      if (strwidth(candidate, cex = cex) > 0.98) { lines_out <- c(lines_out, line); line <- w } else line <- candidate
    }
    text(0, 1, paste(c(lines_out, line), collapse = "\n"), adj = c(0, 1), cex = cex)
  }
  
  # dotted lines from the box in (a) to the corners of (b), drawn across the panels
  par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0)); plot.new()
  par(usr = c(0, 1, 0, 1))                           # user units = whole page (ndc)
  segments(box_corners[1:2], box_corners[3], zoom_corners[1:2], zoom_corners[3],
           lty = 3, lwd = 1.2, col = settings$colours[["box"]])
  layout(1)
}

# =============================================================================
# Main
# =============================================================================
terraOptions(progress = 0)
dir.create(settings$folder_figures, recursive = TRUE, showWarnings = FALSE)
catalogue <- read.csv(file.path("Data", "imagery", "imagery_catalogue.csv"))   # July (script 01)
crowns    <- vect(file.path("Data", "reference", "crowns.gpkg"))               # July (script 02)
areas     <- vect(file.path("Data", "reference", "visited_area.gpkg"))
label     <- sprintf("%.1fm", settings$resolution)
cells_overview <- round(settings$width_mm / 25.4 * settings$dpi)^2 / 2        # enough cells for the print width
counts <- list()

for (site in names(settings$sites)) {
  entry <- catalogue[catalogue$site == site & abs(catalogue$resolution - settings$resolution) < 1e-9, ]
  image <- rast(entry$path)
  NAflag(image) <- entry$nodata_value
  baobabs  <- crowns[crowns$site == site & crowns$class == 1]
  area     <- areas[areas$site == site]
  landscape_file <- file.path("outputs", "landscape", label, paste0(site, "_baobabs.gpkg"))     # script 07
  oof_file       <- file.path("outputs", "evaluation", sprintf("objects_%s_%s.gpkg", site, label)) # script 06
  for (f in c(landscape_file, oof_file)) if (!file.exists(f)) stop("missing ", f)
  landscape <- vect(landscape_file)
  oof       <- vect(oof_file)
  
  # Out-of-fold predictions against the reference crowns (rule of script 06)
  matches <- match_objects(oof, baobabs)
  zoom    <- choose_zoom(site, baobabs, area, image, settings)
  in_zoom <- function(v) if (length(v) == 0) v else crop(v, zoom)  # clip outlines to the zoomed area
  layers <- list(
    site_name  = settings$sites[[site]],
    image      = image,
    zoom_image = crop(image, zoom, snap = "out"),
    zoom       = zoom,
    landscape  = landscape,
    true_pos   = in_zoom(oof[matches$predicted]),
    false_pos  = in_zoom(oof[!matches$predicted]),
    false_neg  = in_zoom(baobabs[!matches$reference]),
    cells_overview = cells_overview)
  zoom_counts <- data.frame(site = settings$sites[[site]], resolution = settings$resolution,
                            zoom_xmin = xmin(zoom), zoom_xmax = xmax(zoom),
                            zoom_ymin = ymin(zoom), zoom_ymax = ymax(zoom),
                            landscape_predictions = length(landscape),
                            true_pos = length(layers$true_pos), false_pos = length(layers$false_pos),
                            false_neg = length(layers$false_neg))
  counts[[site]] <- zoom_counts
  
  number <- settings$figure_numbers[[site]]
  base   <- file.path(settings$folder_figures, sprintf("Figure_S%d_%s_prediction_map", number, site))
  caption <- sprintf(paste(
    "Figure S%d. Baobab crowns predicted by the U-Net at %s (%.1f m spatial resolution) on the July",
    "WorldView-3 true-colour image (bands 5, 3, 2). (a) Whole landscape: %d baobabs predicted by the",
    "ensemble of the five spatial cross-validation models (yellow dots); the red box marks panel (b).",
    "(b) Zoomed area (%.0f m x %.0f m): out-of-fold predictions, each made by the model whose training",
    "excluded that ground, compared with the reference crowns: true positives (yellow, n = %d), false",
    "positives (magenta, n = %d) and reference baobabs not detected (red, n = %d).",
    "Coordinates: WGS 84 / UTM zone 35S."),
    number, settings$sites[[site]], settings$resolution, length(landscape),
    settings$zoom_size_m[["width"]], settings$zoom_size_m[["height"]],
    zoom_counts$true_pos, zoom_counts$false_pos, zoom_counts$false_neg)
  
  # TIFF (LZW) and PNG: the figure only; the caption goes in the supplementary text
  grDevices::tiff(paste0(base, ".tif"), width = settings$width_mm, height = settings$height_mm,
                  units = "mm", res = settings$dpi, type = "cairo", compression = "lzw", bg = "white")
  draw_map(layers, settings)
  grDevices::dev.off()
  grDevices::png(paste0(base, ".png"), width = settings$width_mm, height = settings$height_mm,
                 units = "mm", res = settings$dpi, type = "cairo", bg = "white")
  draw_map(layers, settings)
  grDevices::dev.off()
  # PDF: self-contained supplementary page with the caption under the map
  grDevices::cairo_pdf(paste0(base, ".pdf"), width = settings$width_mm / 25.4,
                       height = (settings$height_mm + 45) / 25.4, bg = "white")
  draw_map(layers, settings, caption = caption)
  grDevices::dev.off()
  message("written ", base, ".tif / .png / .pdf")
}

write.csv(do.call(rbind, counts), file.path(settings$folder_figures, "map_zoom_counts.csv"), row.names = FALSE)