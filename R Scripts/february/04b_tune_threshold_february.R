# =============================================================================
# 04b_tune_threshold_february
# -----------------------------------------------------------------------------
# PRODUCT: Kremetart February 8-band WorldView-3 image
# Every file this script reads or writes carries the prefix "february_" so
# nothing from the July 8-band run is overwritten.
# -----------------------------------------------------------------------------
# Purpose : Chooses, for each resolution, the probability threshold that
#           gives the highest baobab IoU on the VALIDATION folds of the five
#           trained networks. Each network is scored only on its own
#           validation fold (the fold used for early stopping), never on its
#           held-out fold, so the out-of-fold evaluation in script 06 stays
#           unbiased. A network trained with a heavy baobab weight tends to
#           over-predict at 0.5; a higher threshold can restore precision.
# =============================================================================

library(torch)
library(coro)


# --- setup ---------------------------------------------------

setwd("~/Chafika/Phiri_et_al_baobab_mapping_with_unet/October_2026/") # project folder (same in every script)
prefix <- "february_"                              # added to every product name
settings <- list(
  thresholds    = seq(0.30, 0.90, by = 0.05),        # candidate probability thresholds (as in the July run)
  batch_size    = 8L,
  min_validation_share = 0.10,                       # same chip rule as in script 04
  folder_models = "models"
)

# =============================================================================
# Functions
# =============================================================================

resolution_label <- function(resolution) sprintf("%.1fm", resolution) # 0.3 -> "0.3m"

# -----------------------------------------------------------------------------
# baobab_patch_dataset: reads one patch and keeps, as "valid", only the
# pixels whose fold is in 'use_folds'. Pixels from the held-out and the
# validation folds therefore contribute nothing to the loss, even when they
# appear inside a training patch. Pixels of the folds in 'hidden_folds'
# (the held-out fold) are also blanked in the imagery, so the network never
# sees that ground, not even as unlabelled context.
# Every band is standardised, (value - band mean) / band sd, with the
# statistics of this resolution, so all eight bands share a similar scale.
# -----------------------------------------------------------------------------
baobab_patch_dataset <- dataset(
  name = "baobab_patch_dataset",
  initialize = function(files, use_folds, band_mean, band_sd, augment = FALSE,
                        hidden_folds = integer(0)) {
    self$files     <- files                          # patch .rds files
    self$use_folds <- use_folds                      # folds whose labels count
    self$hidden_folds <- hidden_folds                # folds blanked in the imagery
    self$band_mean <- band_mean                      # one value per band, this resolution
    self$band_sd   <- band_sd
    self$augment   <- augment                        # TRUE for training only
  },
  .getitem = function(index) {
    patch  <- readRDS(self$files[index])
    pixels <- patch$image * 1.0                      # bands x H x W, raw values as decimals
    n_bands <- dim(pixels)[1]
    
    if (self$augment) {                              # radiometric changes, as in Wagner et al. (2019):
      pixels <- pixels * runif(1, 0.90, 1.10)        # overall brightness +/- 10 % (sun angle, haze)
      for (b in seq_len(n_bands)) {                  # small per-band shifts (atmosphere, calibration)
        pixels[b, , ] <- pixels[b, , ] * runif(1, 0.95, 1.05)
      }
    }
    for (b in seq_len(n_bands)) {
      pixels[b, , ] <- (pixels[b, , ] - self$band_mean[b]) / self$band_sd[b] # standardise
      pixels[b, , ][!patch$has_data] <- 0            # empty or mirrored pixels -> band mean
    }
    if (length(self$hidden_folds) > 0) {             # blank held-out ground (band mean)
      hidden <- !is.na(patch$fold) & patch$fold %in% self$hidden_folds
      for (b in seq_len(n_bands)) pixels[b, , ][hidden] <- 0
    }
    
    valid <- patch$usable & (patch$fold %in% self$use_folds) # labels allowed in this fold set
    dim(valid) <- dim(patch$usable)                  # %in% drops the matrix shape; restore it
    
    image <- torch_tensor(pixels, dtype = torch_float())                    # bands x H x W
    label <- torch_tensor(patch$label, dtype = torch_float())$unsqueeze(1)  # 1 x H x W
    valid <- torch_tensor(valid * 1, dtype = torch_float())$unsqueeze(1)    # 1 x H x W
    
    if (self$augment) {                              # geometry: a crown seen from above has no "up"
      if (runif(1) < 0.5) {                          # left-right flip
        image <- torch_flip(image, dims = 3); label <- torch_flip(label, dims = 3); valid <- torch_flip(valid, dims = 3)
      }
      if (runif(1) < 0.5) {                          # up-down flip
        image <- torch_flip(image, dims = 2); label <- torch_flip(label, dims = 2); valid <- torch_flip(valid, dims = 2)
      }
      turns <- sample(0:3, 1)                        # 0, 90, 180, 270 degrees
      if (turns > 0) {
        image <- torch_rot90(image, k = turns, dims = c(2, 3))
        label <- torch_rot90(label, k = turns, dims = c(2, 3))
        valid <- torch_rot90(valid, k = turns, dims = c(2, 3))
      }
    }
    list(image = image, label = label, valid = valid)
  },
  .length = function() length(self$files)
)

# -----------------------------------------------------------------------------
# fold_roles(): for outer fold k, which fold validates and which folds train.
# -----------------------------------------------------------------------------
fold_roles <- function(k, n_folds) {
  validation <- k %% n_folds + 1                     # the next fold (5 -> 1)
  list(held_out = k, validation = validation,
       training = setdiff(seq_len(n_folds), c(k, validation)))
}

# -----------------------------------------------------------------------------
# patches_for(): patches with enough usable pixels in the given folds.
# -----------------------------------------------------------------------------
patches_for <- function(index, folds, min_share) {
  usable_cols <- grep("^usable_fold_", names(index), value = TRUE)
  in_folds    <- rowSums(index[, paste0("usable_fold_", folds), drop = FALSE])
  total       <- rowSums(index[, usable_cols, drop = FALSE])
  index[total > 0 & in_folds / pmax(total, 1) >= min_share, ]
}

# -----------------------------------------------------------------------------
# threshold_counts(): true/false positives and false negatives over the
# valid pixels of one loader, for every candidate threshold at once.
# -----------------------------------------------------------------------------
threshold_counts <- function(model, loader, thresholds, device) {
  counts <- matrix(0, length(thresholds), 3, dimnames = list(NULL, c("tp", "fp", "fn")))
  model$eval()
  coro::loop(for (batch in loader) {
    image <- batch$image$to(device = device)
    label <- batch$label$to(device = device)
    valid <- batch$valid$to(device = device)
    with_no_grad({
      probability <- torch_sigmoid(model(image))
      for (t in seq_along(thresholds)) {
        predicted <- (probability >= thresholds[t])$to(dtype = torch_float())
        counts[t, "tp"] <- counts[t, "tp"] + (predicted * label * valid)$sum()$item()
        counts[t, "fp"] <- counts[t, "fp"] + (predicted * (1 - label) * valid)$sum()$item()
        counts[t, "fn"] <- counts[t, "fn"] + ((1 - predicted) * label * valid)$sum()$item()
      }
    })
  })
  counts
}

# =============================================================================
# Main
# =============================================================================
device <- if (cuda_is_available()) torch_device("cuda") else torch_device("cpu")
patch_index     <- read.csv(file.path("Data", "patches", paste0(prefix, "patch_index.csv")))        # script 03
patch_design    <- read.csv(file.path("Data", "patches", paste0(prefix, "patch_design.csv")))
band_statistics <- read.csv(file.path("Data", "patches", paste0(prefix, "band_statistics.csv")))
model_catalogue <- read.csv(file.path(settings$folder_models, paste0(prefix, "model_catalogue.csv"))) # script 04
scores <- list()

for (resolution in sort(unique(model_catalogue$resolution))) {
  index_r <- patch_index[abs(patch_index$resolution - resolution) < 1e-9, ]
  stats_r <- band_statistics[abs(band_statistics$resolution - resolution) < 1e-9, ]
  stats_r <- stats_r[order(stats_r$band_index), ]
  models_r <- model_catalogue[abs(model_catalogue$resolution - resolution) < 1e-9, ]
  pooled <- 0                                        # counts summed over the five validation folds
  
  for (k in models_r$fold) {
    roles <- fold_roles(k, patch_design$folds)
    model <- torch_load(models_r$path[models_r$fold == k])
    model$to(device = device)
    valid_index <- patches_for(index_r, roles$validation, settings$min_validation_share)
    hidden <- if (isTRUE(models_r$held_out_imagery_hidden[models_r$fold == k])) roles$held_out else integer(0)
    loader <- dataloader(baobab_patch_dataset(valid_index$file, roles$validation,
                                              stats_r$mean, stats_r$sd,     # no augmentation;
                                              hidden_folds = hidden),       # same view as in training
                         batch_size = settings$batch_size, shuffle = FALSE)
    counts <- threshold_counts(model, loader, settings$thresholds, device)
    pooled <- pooled + counts
    message(resolution_label(resolution), " fold ", k, ": scored on validation fold ", roles$validation)
  }
  
  tp <- pooled[, "tp"]; fp <- pooled[, "fp"]; fn <- pooled[, "fn"]
  precision <- tp / pmax(tp + fp, 1); recall <- tp / pmax(tp + fn, 1)
  scores[[length(scores) + 1]] <- data.frame(
    resolution = resolution, threshold = settings$thresholds,
    precision = precision, recall = recall,
    f1 = 2 * precision * recall / pmax(precision + recall, 1e-9),
    iou = tp / pmax(tp + fp + fn, 1))
}

scores <- do.call(rbind, scores)
write.csv(scores, file.path(settings$folder_models, paste0(prefix, "threshold_scores.csv")), row.names = FALSE)

chosen <- do.call(rbind, lapply(split(scores, scores$resolution), function(d) {
  best <- d[which.max(d$iou), ]                      # highest pooled validation IoU
  at_half <- d[which.min(abs(d$threshold - 0.5)), ]
  data.frame(resolution = best$resolution, probability_threshold = best$threshold,
             validation_iou = best$iou, validation_precision = best$precision,
             validation_recall = best$recall, validation_iou_at_0.5 = at_half$iou)
}))
write.csv(chosen, file.path(settings$folder_models, paste0(prefix, "probability_thresholds.csv")), row.names = FALSE)
print(round(chosen, 3))
