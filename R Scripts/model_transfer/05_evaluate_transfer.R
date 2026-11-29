# =============================================================================
# 05_evaluate_transfer
# Experiment: site transferability at 0.9 m (see T1_prepare_transfer.R).
# Purpose : Scores the four runs on the test site's visited area, with the
#           rules of script 06: object-level precision, recall and F1
#           (one-to-one matching, any overlap), pixel-level IoU, and the
#           same scores for each spatial fold of the test site (spread).
#           Each run uses the threshold chosen on its training site (T3).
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
  probability_threshold = 0.5,                       # replaced by the training site's tuned value (T3)
  min_object_area_m2    = 3,                         # as script 06
  tile_pixels           = 2048L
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
  # Groups too small to be kept are removed on the raster, before turning
  # groups into polygons (the slow step when a map holds many specks). The
  # 0.9 margin only removes groups that the exact area test below would drop.
  sizes  <- freq(groups)                             # pixels per group: value = group number
  large  <- sizes$value[sizes$count * prod(res(groups)) >= 0.9 * settings$min_object_area_m2]
  groups <- mask(groups, groups %in% large, maskvalues = FALSE) # small groups -> empty
  objects <- as.polygons(groups)                     # one polygon per group
  if (length(objects) == 0) return(objects)
  names(objects) <- "object_id"
  objects$area_m2 <- expanse(objects)
  objects <- objects[objects$area_m2 >= settings$min_object_area_m2]
  if (!is.null(area) && length(objects) > 0) {       # keep objects centred in the visited area
    inside <- relate(centroids(objects, inside = TRUE), area, "intersects")
    objects <- objects[apply(inside, 1, any)]
  }
  if (length(objects) > 0) {                         # mean probability of each group, in one pass
    means <- zonal(probability, groups, fun = "mean", na.rm = TRUE) # column 1 = group, 2 = mean
    objects$mean_probability <- means[match(objects$object_id, means[, 1]), 2] / 100
  }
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

# =============================================================================
# Main
# =============================================================================
terraOptions(progress = 0)
predictions <- read.csv(file.path(settings$folder_transfer_out, "prediction_catalogue_transfer.csv"))
thresholds  <- read.csv(file.path(settings$folder_transfer_models, "probability_thresholds_transfer.csv"))
training    <- read.csv(file.path(settings$folder_transfer_data, "transfer_design.csv"))
crowns      <- vect(file.path("Data", "reference", "crowns.gpkg"))
negatives   <- vect(file.path("Data", "reference", "negatives.gpkg"))
areas       <- vect(file.path("Data", "reference", "visited_area.gpkg"))
blocks      <- read.csv(file.path("Data", "reference", "blocks.csv"))
design      <- read.csv(file.path("Data", "reference", "cv_design.csv"))
lookup      <- setNames(blocks$fold, paste(blocks$site, blocks$block_row, blocks$block_col, sep = "_"))
scores <- list(); by_fold <- list()

for (i in seq_len(nrow(predictions))) {
  train_site <- predictions$train_site[i]; test_site <- predictions$test_site[i]
  settings$probability_threshold <- thresholds$probability_threshold[thresholds$train_site == train_site]
  probability <- rast(predictions$path[i])
  area        <- areas[areas$site == test_site]
  origin      <- blocks[blocks$site == test_site, c("origin_x", "origin_y")][1, ]
  crowns_site <- crowns[crowns$site == test_site]
  baobabs     <- crowns_site[crowns_site$class == design$target_class]
  
  objects <- probability_to_objects(probability, settings, area)
  writeVector(objects, file.path(settings$folder_transfer_out,
                                 sprintf("objects_%s_on_%s.gpkg", train_site, test_site)), overwrite = TRUE)
  matches <- match_objects(objects, baobabs)
  if (length(objects) > 0) {                        # fold of each object = block of its centre
    xy <- crds(centroids(objects, inside = TRUE))
    b_row <- floor((origin$origin_y - xy[, 2]) / design$block_size_m)
    b_col <- floor((xy[, 1] - origin$origin_x) / design$block_size_m)
    matches$predicted$fold <- unname(lookup[paste(test_site, b_row, b_col, sep = "_")])
  } else {
    matches$predicted$fold <- integer(0)
  }
  pixels <- pixel_counts(probability, baobabs, area, test_site, origin, design$block_size_m,
                         lookup, crowns_site, design$folds, settings)
  negs_site <- negatives[negatives$site == test_site]
  hit <- if (length(objects) > 0) apply(relate(negs_site, objects, "intersects"), 1, any) else rep(FALSE, length(negs_site))
  
  scores[[i]] <- cbind(train_site = train_site, test_site = test_site, run = predictions$run[i],
                       resolution = settings$resolution, threshold = settings$probability_threshold,
                       training_reference_baobabs = training$reference_baobabs[training$site == train_site],
                       object_scores(matches), iou = iou_from(pixels),
                       negatives_predicted_as_baobab = sum(hit), negatives = length(negs_site))
  for (k in seq_len(design$folds)) {
    part <- list(reference = matches$reference[matches$reference$fold == k, ],
                 predicted = matches$predicted[matches$predicted$fold %in% k, ])
    by_fold[[length(by_fold) + 1]] <- cbind(train_site = train_site, test_site = test_site, fold = k,
                                            object_scores(part), iou = iou_from(pixels[k, ]))
  }
  message(train_site, " -> ", test_site, ": ", length(objects), " predicted objects")
}

scores <- do.call(rbind, scores); by_fold <- do.call(rbind, by_fold)
for (metric in c("precision", "recall", "f1", "iou")) {   # spread across the test site's folds
  spread <- aggregate(by_fold[[metric]], by_fold[c("train_site", "test_site")], sd)
  names(spread)[3] <- paste0(metric, "_fold_sd")
  scores <- merge(scores, spread, by = c("train_site", "test_site"))
}
write.csv(scores, file.path(settings$folder_transfer_out, "transfer_scores.csv"), row.names = FALSE)
write.csv(by_fold, file.path(settings$folder_transfer_out, "transfer_scores_by_fold.csv"), row.names = FALSE)
print(scores[, c("train_site", "test_site", "run", "precision", "recall", "f1", "iou")])
