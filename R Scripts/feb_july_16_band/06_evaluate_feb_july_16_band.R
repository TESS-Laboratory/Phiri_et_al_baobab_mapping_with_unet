# =============================================================================
# 06_evaluate_feb_july_16_band
# -----------------------------------------------------------------------------
# Kremetart 16-band stack: July 8 bands + February 8 bands
# Every file this script reads or writes carries the prefix "feb_july_16_band_" so
# nothing from the July 8-band run is overwritten.
# -----------------------------------------------------------------------------
# Purpose : One evaluation per site and resolution, on the pooled
#           out-of-fold predictions (no tree is judged by a model that
#           trained on it). Metrics:
#             precision, recall, F1-score : object level (crowns)
#             IoU                         : pixel level (baobab class)
#           Recall is also given by source of the reference crowns:
#             before_validation : crowns recorded before the field validation
#             after_validation  : crowns added after visiting model predictions
#           The second group is detectable by construction and may inflate
#           recall, so recall_before is reported beside recall.
# =============================================================================

library(dplyr)   
library(terra)   
library(sf)      

# --- Settings for this step --------------------------------------------------

here::here() 
prefix <- "feb_july_16_band_"                              # added to every product name
settings <- list(
  probability_threshold = 0.5,                       # default; replaced per resolution by the tuned
  # value from script 04b when that file exists
  min_object_area_m2    = 3,                         # predicted objects smaller than this are dropped
  tile_pixels           = 2048L,                     # tile size for pixel counting (memory)
  folder_eval           = file.path("outputs", "evaluation"),
  crown_polygons        = c(                         # crown polygons with a 'source' field: the stack reuses the July Kremetart crowns
    kremetart  = file.path("Data", "tree_polygons", "Full_dry_Kremetart_tree_polygons_Updated_2026.gpkg"))
)

# =============================================================================
# Functions
# =============================================================================

resolution_label <- function(resolution) sprintf("%.1fm", resolution) # 0.3 -> "0.3m"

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

# -----------------------------------------------------------------------------
# match_objects(): pairs predicted objects with reference baobab crowns,
# one-to-one, highest overlap (IoU) first. Any overlap counts as a match;
# the overlap quality is kept in 'iou' for each matched crown.
# -----------------------------------------------------------------------------
match_objects <- function(predicted, reference) {
  reference$ref_area <- expanse(reference)
  ref_table  <- data.frame(crown_id = reference$crown_id, fold = reference$fold,
                           area_m2 = reference$ref_area, matched = FALSE, iou = 0)
  pred_table <- data.frame(object_id = seq_along(predicted), matched = FALSE, iou = 0)
  if (length(predicted) == 0) return(list(reference = ref_table, predicted = pred_table))
  
  predicted$object_id <- seq_along(predicted)
  predicted$pred_area <- expanse(predicted)
  pieces <- intersect(predicted[, c("object_id", "pred_area")],   # overlapping parts
                      reference[, c("crown_id", "ref_area")])
  if (length(pieces) > 0) {
    pairs <- as.data.frame(pieces)
    pairs$overlap <- expanse(pieces)
    pairs <- aggregate(overlap ~ object_id + crown_id + pred_area + ref_area, pairs, sum) # one row per pair
    pairs$iou <- pairs$overlap / (pairs$pred_area + pairs$ref_area - pairs$overlap)
    pairs <- pairs[pairs$overlap > 0, ]
    pairs <- pairs[order(-pairs$iou), ]              # best overlap first
    used_pred <- integer(0); used_ref <- integer(0)
    for (i in seq_len(nrow(pairs))) {                # greedy one-to-one assignment
      if (pairs$object_id[i] %in% used_pred || pairs$crown_id[i] %in% used_ref) next
      used_pred <- c(used_pred, pairs$object_id[i]); used_ref <- c(used_ref, pairs$crown_id[i])
      r <- match(pairs$crown_id[i], ref_table$crown_id)
      ref_table$matched[r] <- TRUE; ref_table$iou[r] <- pairs$iou[i]
      pred_table$matched[pairs$object_id[i]] <- TRUE; pred_table$iou[pairs$object_id[i]] <- pairs$iou[i]
    }
  }
  list(reference = ref_table, predicted = pred_table)
}

# -----------------------------------------------------------------------------
# object_scores(): object-level precision, recall and F1.
#   precision = matched predictions / all predicted objects
#               (how many mapped baobabs are real)
#   recall    = matched reference crowns / all reference crowns
#               (how many real baobabs were found)
#   F1        = harmonic mean of precision and recall
# -----------------------------------------------------------------------------
object_scores <- function(matches) {
  tp <- sum(matches$reference$matched)               # crowns found
  fp <- sum(!matches$predicted$matched)              # objects with no baobab
  fn <- sum(!matches$reference$matched)              # crowns missed
  precision <- tp / max(tp + fp, 1)
  recall    <- tp / max(tp + fn, 1)
  data.frame(reference_trees = nrow(matches$reference), predicted_objects = nrow(matches$predicted),
             true_pos = tp, false_pos = fp, false_neg = fn,
             precision = precision, recall = recall,
             f1 = 2 * precision * recall / max(precision + recall, 1e-9))
}

# -----------------------------------------------------------------------------
# pixel_counts(): baobab pixel agreement inside the visited area, by fold.
#   IoU = true positives / (true positives + false positives + false negatives)
#       = area predicted AND reference / area predicted OR reference.
# Reference pixels follow the training rule (label_matrix), so the score
# measures what the network was asked to learn at that resolution.
# The raster is read in tiles to keep memory use small.
# -----------------------------------------------------------------------------
pixel_counts <- function(probability, baobabs, area, site, origin, block_size_m, lookup,
                         crowns_site, n_folds, settings) {
  counts <- data.frame(fold = seq_len(n_folds), true_pos = 0, false_pos = 0, false_neg = 0)
  tile <- settings$tile_pixels
  readStart(probability); on.exit(readStop(probability))
  for (row_start in seq(1, nrow(probability), by = tile)) {
    for (col_start in seq(1, ncol(probability), by = tile)) {
      n_rows <- min(tile, nrow(probability) - row_start + 1)
      n_cols <- min(tile, ncol(probability) - col_start + 1)
      template <- window_template(probability, row_start, col_start, n_rows, n_cols)
      inside <- as.matrix(rasterize(area, template, background = 0), wide = TRUE) == 1 # visited area
      if (!any(inside)) next
      values <- readValues(probability, row = row_start, nrows = n_rows,
                           col = col_start, ncols = n_cols, mat = TRUE)[, 1]
      predicted <- matrix(values, nrow = n_rows, byrow = TRUE) >= settings$probability_threshold * 100
      reference <- label_matrix(template, baobabs) == 1
      fold <- fold_matrix(template, site, origin$origin_x, origin$origin_y, block_size_m, lookup, crowns_site)
      keep <- inside & !is.na(predicted) & !is.na(fold)
      for (k in counts$fold) {
        in_k <- keep & fold == k
        counts$true_pos[k]  <- counts$true_pos[k]  + sum(in_k & predicted & reference)
        counts$false_pos[k] <- counts$false_pos[k] + sum(in_k & predicted & !reference)
        counts$false_neg[k] <- counts$false_neg[k] + sum(in_k & !predicted & reference)
      }
    }
  }
  counts
}

# iou_from(): IoU from summed pixel counts
iou_from <- function(counts) {
  sum(counts$true_pos) / max(sum(counts$true_pos + counts$false_pos + counts$false_neg), 1)
}

# -----------------------------------------------------------------------------
# read_labelled_crowns(): the baobab (Class 1) crowns of every site in 'files'
# with their 'source' field, in the coordinate system 'crs_metres', as one
# layer. 'source' is "before_validation" or "after_validation".
# -----------------------------------------------------------------------------
read_labelled_crowns <- function(files, crs_metres) {
  layers <- lapply(names(files), function(site) {
    x <- st_read(files[[site]], quiet = TRUE)                   # one site's crown polygons
    x <- st_transform(x[x$Class %in% 1, "source"], crs_metres)  # baobabs only, source field only
    x$site <- site                                              # site name, for checking
    x
  })
  do.call(rbind, layers)                                        # all sites in one layer
}

# -----------------------------------------------------------------------------
# source_of_reference_crowns(): the source of each reference crown written by
# script 02, taken from the labelled crown that contains a point inside it.
# st_point_on_surface() is used rather than the centroid because the centroid
# of an irregular crown can fall outside the crown.
# -----------------------------------------------------------------------------
source_of_reference_crowns <- function(crowns_file, polygon_files) {
  crowns   <- st_read(crowns_file, quiet = TRUE)                # reference crowns (script 02)
  labelled <- read_labelled_crowns(polygon_files, st_crs(crowns))  # same coordinate system
  st_agr(crowns) <- "constant"                                  # crown_id holds for every point of a crown
  centres  <- st_point_on_surface(crowns["crown_id"])           # one point inside each crown
  hit <- st_join(centres, labelled["source"], join = st_within) # source of the labelled crown containing it
  hit <- hit[!duplicated(hit$crown_id), ]                       # one row per crown if labelled crowns overlap
  st_drop_geometry(hit)[, c("crown_id", "source")]              # table: crown_id, source
}

# detected_share(): share of crowns detected (recall); NA when there are no crowns
detected_share <- function(matched) if (length(matched) > 0) mean(matched) else NA_real_

# =============================================================================
# Main
# =============================================================================
terraOptions(progress = 0)
dir.create(settings$folder_eval, recursive = TRUE, showWarnings = FALSE)

oof       <- read.csv(file.path("outputs", "out_of_fold", paste0(prefix, "oof_catalogue.csv")))  # script 05
crowns_file <- file.path("Data", "reference", paste0(prefix, "crowns.gpkg"))  # reference crowns (script 02)
crowns    <- vect(crowns_file)
negatives <- vect(file.path("Data", "reference", paste0(prefix, "negatives.gpkg")))
areas     <- vect(file.path("Data", "reference", paste0(prefix, "visited_area.gpkg")))
blocks    <- read.csv(file.path("Data", "reference", paste0(prefix, "blocks.csv")))
design    <- read.csv(file.path("Data", "reference", paste0(prefix, "cv_design.csv")))
lookup    <- setNames(blocks$fold, paste(blocks$site, blocks$block_row, blocks$block_col, sep = "_"))
scores <- list(); by_fold <- list(); trees <- list(); negs <- list()
threshold_file <- file.path("models", paste0(prefix, "probability_thresholds.csv"))  # script 04b (optional)
tuned <- if (file.exists(threshold_file)) read.csv(threshold_file) else NULL
default_threshold <- settings$probability_threshold
used_thresholds <- list()

for (i in seq_len(nrow(oof))) {
  site <- oof$site[i]; resolution <- oof$resolution[i]
  row_t <- if (is.null(tuned)) NULL else tuned[abs(tuned$resolution - resolution) < 1e-9, ]
  settings$probability_threshold <- if (length(row_t) && nrow(row_t) == 1) row_t$probability_threshold else default_threshold
  used_thresholds[[as.character(resolution)]] <- settings$probability_threshold
  probability <- rast(oof$path[i])
  area        <- areas[areas$site == site]
  origin      <- blocks[blocks$site == site, c("origin_x", "origin_y")][1, ]
  crowns_site <- crowns[crowns$site == site]
  baobabs     <- crowns_site[crowns_site$class == design$target_class]
  
  # --- Objects: precision, recall, F1 ------------------------------------------
  objects <- probability_to_objects(probability, settings, area)
  writeVector(objects, file.path(settings$folder_eval,
                                 sprintf("%sobjects_%s_%s.gpkg", prefix, site, resolution_label(resolution))),
              overwrite = TRUE)
  matches <- match_objects(objects, baobabs)
  if (length(objects) > 0) {                         # fold of each predicted object = block of its centre
    xy <- crds(centroids(objects, inside = TRUE))
    b_row <- floor((origin$origin_y - xy[, 2]) / design$block_size_m)
    b_col <- floor((xy[, 1] - origin$origin_x) / design$block_size_m)
    matches$predicted$fold <- unname(lookup[paste(site, b_row, b_col, sep = "_")])
  } else {
    matches$predicted$fold <- integer(0)
  }
  
  # --- Pixels: IoU --------------------------------------------------------------
  pixels <- pixel_counts(probability, baobabs, area, site, origin, design$block_size_m,
                         lookup, crowns_site, design$folds, settings)
  
  scores[[i]] <- cbind(resolution = resolution, site = site, threshold = settings$probability_threshold,
                       object_scores(matches), iou = iou_from(pixels))
  for (k in seq_len(design$folds)) {
    part <- list(reference = matches$reference[matches$reference$fold == k, ],
                 predicted = matches$predicted[matches$predicted$fold %in% k, ])
    by_fold[[length(by_fold) + 1]] <- cbind(resolution = resolution, site = site, fold = k,
                                            object_scores(part), iou = iou_from(pixels[k, ]))
  }
  trees[[i]] <- cbind(resolution = resolution, site = site, matches$reference)
  
  # --- Negatives: share of look-alike points mapped as baobab ------------------
  negs_site <- negatives[negatives$site == site]
  hit <- if (length(objects) > 0) apply(relate(negs_site, objects, "intersects"), 1, any) else rep(FALSE, length(negs_site))
  negs[[i]] <- data.frame(resolution = resolution, site = site, negatives = length(negs_site),
                          predicted_as_baobab = sum(hit), share_wrong = mean(hit))
  message(resolution_label(resolution), " ", site, ": ", length(objects), " predicted objects")
}

scores <- do.call(rbind, scores); by_fold <- do.call(rbind, by_fold)
trees  <- do.call(rbind, trees);  negs    <- do.call(rbind, negs)

for (metric in c("precision", "recall", "f1", "iou")) {  # spread across folds
  spread <- aggregate(by_fold[[metric]], by_fold[c("resolution", "site")], sd)
  names(spread)[3] <- paste0(metric, "_fold_sd")
  scores <- merge(scores, spread, by = c("resolution", "site"))
}
# --- Recall by source of the reference crowns -------------------------------
trees <- left_join(trees, source_of_reference_crowns(crowns_file, settings$crown_polygons),
                   by = "crown_id")                             # adds 'source' to every crown row
message(sum(is.na(trees$source)), " crown rows without a source (check these)")
by_source <- trees |>
  group_by(resolution, site) |>                                 # one row per site and grain
  summarise(crowns_before = sum(source %in% "before_validation"),
            recall_before = detected_share(matched[source %in% "before_validation"]),
            crowns_after  = sum(source %in% "after_validation"),
            recall_after  = detected_share(matched[source %in% "after_validation"]),
            .groups = "drop")
scores <- scores |>
  left_join(by_source, by = c("resolution", "site")) |>         # source columns beside the scores
  mutate(recall_difference = recall_before - recall)            # negative = recall falls without the after-validation crowns

num <- sapply(scores, is.numeric)
scores[num] <- lapply(scores[num], round, 3)
print(scores[, c("resolution", "site", "precision", "recall", "recall_before", "f1", "iou")])
print(negs)

write.csv(scores,  file.path(settings$folder_eval, paste0(prefix, "scores.csv")), row.names = FALSE)
write.csv(by_fold, file.path(settings$folder_eval, paste0(prefix, "scores_by_fold.csv")), row.names = FALSE)
write.csv(trees,   file.path(settings$folder_eval, paste0(prefix, "tree_matches.csv")), row.names = FALSE)
write.csv(negs,    file.path(settings$folder_eval, paste0(prefix, "negatives_check.csv")), row.names = FALSE)
write.csv(data.frame(resolution = as.numeric(names(used_thresholds)),         # passed to script 07
                     probability_threshold = unlist(used_thresholds),
                     min_object_area_m2 = settings$min_object_area_m2),
          file.path(settings$folder_eval, paste0(prefix, "evaluation_design.csv")), row.names = FALSE)

# Four panels: each metric against pixel size, one line per site, +/- 1 SD across folds
png(file.path(settings$folder_eval, paste0(prefix, "scores_by_resolution.png")), width = 1800, height = 1400, res = 150)
par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
sites <- unique(scores$site); site_colours <- c("#1b9e77", "#d95f02", "#7570b3")
for (metric in c("precision", "recall", "f1", "iou")) {
  plot(NA, xlim = range(scores$resolution), ylim = c(0, 1), log = "x", xaxt = "n",
       xlab = "Pixel size (m, log scale)", ylab = metric,
       main = c(precision = "Precision (objects)", recall = "Recall (objects)",
                f1 = "F1-score (objects)", iou = "IoU (pixels)")[[metric]])
  axis(1, at = unique(scores$resolution), labels = unique(scores$resolution))
  for (s in seq_along(sites)) {
    d <- scores[scores$site == sites[s], ]
    d <- d[order(d$resolution), ]
    sd_col <- d[[paste0(metric, "_fold_sd")]]
    suppressWarnings(arrows(d$resolution, pmax(d[[metric]] - sd_col, 0), d$resolution, pmin(d[[metric]] + sd_col, 1),
                            angle = 90, code = 3, length = 0.03, col = site_colours[s])) # zero-length bars skipped quietly
    lines(d$resolution, d[[metric]], type = "b", pch = 19, lwd = 2, col = site_colours[s])
  }
  legend("topright", sites, col = site_colours[seq_along(sites)], lwd = 2, pch = 19, bty = "n")
}
invisible(dev.off())
