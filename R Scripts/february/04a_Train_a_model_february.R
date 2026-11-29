# =============================================================================
# 04a_Train_a_model_february
# -----------------------------------------------------------------------------
# PRODUCT: Kremetart February 8-band WorldView-3 image
# Every file this script reads or writes carries the prefix "february_" so
# nothing from the July 8-band run is overwritten.
# -----------------------------------------------------------------------------
# Purpose : Trains one U-Net per resolution and per outer fold, from random
#           weights, on chips from both sites (spatial k-fold cross-validation).
#             outer fold k  -> held out entirely (out-of-fold predictions, script 05)
#             fold k + 1    -> validation (early stopping, choice of epoch)
#             other folds   -> training
# =============================================================================

library(torch)                                       # tensors, layers, optimisers
library(coro)                                        # loop() over data loaders

# --- setup ---------------------------------------------------

setwd("~/Chafika/Phiri_et_al_baobab_mapping_with_unet/October_2026/") # project folder (same in every script)
prefix <- "february_"                              # added to every product name
settings <- list(
  base_filters   = 32L,                              # half of the original U-Net, as in Wagner et al. (2019)
  dropout        = 0.1,                              # spatial dropout in the bottleneck
  batch_size     = 8L,                               # chips per gradient step
  epochs_max     = 100L,                             # upper limit on passes through the training chips
  learning_rate  = 3e-4,                             # AdamW starting step size
  weight_decay   = 1e-4,                             # mild penalty on large weights
  dice_share     = 0.5,                              # loss = 50 % cross-entropy + 50 % Dice
  patience_stop  = 25L,                              # stop after 25 epochs without validation IoU gain
  upsampling     = "nearest",                        # decoder up-sampling: "nearest" (nearest-neighbour,
  # then a 3 x 3 convolution; no checkerboard
  # artefacts), "bilinear" or "transposed"
  decoder_convolutions = 2L,                         # 3 x 3 convolutions per decoder level: 2 (original
  
  hide_held_out_imagery = TRUE,                      # blank the held-out fold's pixels in every
  # training and validation chip, so the network
  # never sees that ground before it is predicted
  max_positive_weight = 20,                          # cap on the extra weight given to baobab pixels
  min_training_share  = 0.10,                        # a chip is used only if >= 10 % of its usable pixels are in the right folds
  folder_models  = "models"
)

# =============================================================================
# Functions: the U-Net (Ronneberger et al., 2015)
#   Encoder: convolutions learn local patterns; pooling halves the image so
#   deeper layers see wider context (crown shape, shadow, open ground).
#   Decoder: up-sampling restores full resolution. Skip connections return
#   fine detail lost in pooling, giving sharp crown outlines. The head gives
#   one score (logit) per pixel. Tensor dimensions in R torch count from 1:
#   batch = 1, channels = 2, height = 3, width = 4.
# =============================================================================

# -----------------------------------------------------------------------------
# double_convolution: n_convs 3 x 3 convolutions (two by default, three for a
# "triple block"), each followed by batch normalisation and ReLU. The basic
# building unit of every U-Net level.
# -----------------------------------------------------------------------------
double_convolution <- nn_module(
  "double_convolution",                              # class name shown when printing
  initialize = function(channels_in, channels_out, dropout = 0, n_convs = 2L) {
    layers <- list()
    for (i in seq_len(n_convs)) {                    # conv -> batch norm -> ReLU, n_convs times
      layers <- c(layers, list(
        nn_conv2d(if (i == 1) channels_in else channels_out, channels_out,
                  kernel_size = 3, padding = 1,      # padding 1 keeps height and width
                  bias = FALSE),                     # no bias: batch norm supplies the shift
        nn_batch_norm2d(channels_out),               # rescales activations; steadies training
        nn_relu()))                                  # keeps positives, zeroes negatives
    }
    layers <- c(layers, list(nn_dropout2d(p = dropout))) # drops whole feature maps (0 = off)
    self$layers <- do.call(nn_sequential, layers)    # layers applied one after another
  },
  forward = function(x) {
    self$layers(x)                                   # pass the input through the sequence
  }
)

# -----------------------------------------------------------------------------
# down_step: halves height and width (max pooling), then a double convolution.
# -----------------------------------------------------------------------------
down_step <- nn_module(
  "down_step",
  initialize = function(channels_in, channels_out, dropout = 0) {
    self$pool <- nn_max_pool2d(kernel_size = 2)      # keep the strongest value in each 2 x 2 window
    self$convolve <- double_convolution(channels_in, channels_out, dropout)
  },
  forward = function(x) {
    self$convolve(self$pool(x))                      # pool first, then convolve
  }
)

# -----------------------------------------------------------------------------
# up_step: doubles height and width, joins the matching encoder output
# (skip connection), then a double convolution. Ways to up-sample:
#   "nearest"    : nearest-neighbour up-sampling (each value copied into a
#                  2 x 2 block), then a 3 x 3 convolution that halves the
#                  channels. This "resize-convolution" avoids the
#                  checkerboard artefacts of transposed convolutions
#                  (Odena et al. 2016); Keras' layer_upsampling_2d, used in
#                  many R U-Nets, works the same way
#   "bilinear"   : as above, with bilinear interpolation
#   "transposed" : a learned 2 x 2 transposed convolution with stride 2
# -----------------------------------------------------------------------------
up_step <- nn_module(
  "up_step",
  initialize = function(channels_in, channels_out, upsampling = "nearest", n_convs = 2L) {
    if (upsampling %in% c("nearest", "bilinear")) {
      self$upsample <- nn_sequential(
        if (upsampling == "nearest") {
          nn_upsample(scale_factor = 2, mode = "nearest")              # copy each value 2 x 2
        } else {
          nn_upsample(scale_factor = 2, mode = "bilinear", align_corners = FALSE)
        },
        nn_conv2d(channels_in, channels_out, kernel_size = 3, padding = 1)) # halve the channels
    } else if (upsampling == "transposed") {
      self$upsample <- nn_conv_transpose2d(          # learnable up-sampling
        channels_in, channels_out,                   # also halves the channel count
        kernel_size = 2, stride = 2)                 # stride 2 doubles height and width
    } else {
      stop("upsampling must be 'nearest', 'bilinear' or 'transposed'")
    }
    self$convolve <- double_convolution(channels_out * 2, channels_out, # input = up-sampled + skip
                                        n_convs = n_convs)
  },
  forward = function(x, skip) {
    x <- self$upsample(x)                            # restore spatial size
    x <- torch_cat(list(x, skip), dim = 2)           # join along the channel dimension
    self$convolve(x)                                 # merge coarse context and fine detail
  }
)

# -----------------------------------------------------------------------------
# unet: the complete network with four down steps and four up steps.
# Input height/width must be divisible by 16 (2^4) so the sizes match on the
# way back up.
# -----------------------------------------------------------------------------
unet <- nn_module(
  "unet",
  initialize = function(channels_in, classes_out = 1, base_filters = 32, dropout = 0.1,
                        upsampling = "nearest", decoder_convs = 2L) {
    f <- base_filters                                # short name for readability
    self$encoder_1  <- double_convolution(channels_in, f)    # full resolution,   f channels
    self$encoder_2  <- down_step(f,     f * 2)               # 1/2 resolution,   2f channels
    self$encoder_3  <- down_step(f * 2, f * 4)               # 1/4 resolution,   4f channels
    self$encoder_4  <- down_step(f * 4, f * 8)               # 1/8 resolution,   8f channels
    self$bottleneck <- down_step(f * 8, f * 16, dropout)     # 1/16 resolution, 16f channels
    self$decoder_4  <- up_step(f * 16, f * 8, upsampling, decoder_convs) # back to 1/8
    self$decoder_3  <- up_step(f * 8,  f * 4, upsampling, decoder_convs) # back to 1/4
    self$decoder_2  <- up_step(f * 4,  f * 2, upsampling, decoder_convs) # back to 1/2
    self$decoder_1  <- up_step(f * 2,  f,     upsampling, decoder_convs) # back to full resolution
    self$head <- nn_conv2d(f, classes_out, kernel_size = 1)  # one logit per pixel
  },
  forward = function(x) {
    e1 <- self$encoder_1(x)                          # keep each encoder output ...
    e2 <- self$encoder_2(e1)                         # ... for the skip connections
    e3 <- self$encoder_3(e2)
    e4 <- self$encoder_4(e3)
    b  <- self$bottleneck(e4)
    d4 <- self$decoder_4(b,  e4)                     # each decoder step receives its matching encoder map
    d3 <- self$decoder_3(d4, e3)
    d2 <- self$decoder_2(d3, e2)
    d1 <- self$decoder_1(d2, e1)
    self$head(d1)                                    # raw scores; sigmoid turns them into probabilities
  }
)

# -----------------------------------------------------------------------------
# count_parameters(): number of trainable weights; a quick sanity check.
# -----------------------------------------------------------------------------
count_parameters <- function(model) {
  sum(vapply(model$parameters,                       # every weight tensor ...
             function(p) p$numel(), numeric(1)))     # ... contributes its element count
}

# =============================================================================
# Functions: data, loss, accuracy and training loop
# =============================================================================

# set_all_seeds(): fixes the R and torch random generators
set_all_seeds <- function(seed) {
  set.seed(seed)                                     # R: augmentation draws
  torch_manual_seed(seed)                            # torch: start weights, shuffling, dropout
  invisible(seed)
}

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
# masked_loss(): weighted cross-entropy + Dice over valid pixels only.
# Cross-entropy judges each pixel; Dice judges the overlap of whole crowns
# and is robust when baobab pixels are rare (Wagner et al. used the same pair).
# -----------------------------------------------------------------------------
masked_loss <- function(logits, label, valid, positive_weight = 1, dice_share = 0.5) {
  weight   <- torch_tensor(positive_weight, device = logits$device)
  pixel_ce <- nnf_binary_cross_entropy_with_logits(logits, label, pos_weight = weight,
                                                   reduction = "none")
  cross_entropy <- (pixel_ce * valid)$sum() / valid$sum()$clamp(min = 1)
  probability <- torch_sigmoid(logits) * valid
  target      <- label * valid
  dice <- 1 - (2 * (probability * target)$sum() + 1) / (probability$sum() + target$sum() + 1)
  (1 - dice_share) * cross_entropy + dice_share * dice
}

# -----------------------------------------------------------------------------
# count_outcomes() / accuracy_scores(): pixel counts and scores used for
# early stopping and the training log. The final, object-level evaluation
# is in script 06.
# -----------------------------------------------------------------------------
count_outcomes <- function(logits, label, valid, threshold = 0.5) {
  predicted <- (torch_sigmoid(logits) >= threshold)$to(dtype = torch_float())
  c(true_pos  = (predicted * label * valid)$sum()$item(),
    false_pos = (predicted * (1 - label) * valid)$sum()$item(),
    false_neg = ((1 - predicted) * label * valid)$sum()$item(),
    true_neg  = ((1 - predicted) * (1 - label) * valid)$sum()$item())
}

accuracy_scores <- function(counts) {
  tp <- counts[["true_pos"]]; fp <- counts[["false_pos"]]; fn <- counts[["false_neg"]]
  precision <- tp / max(tp + fp, 1)
  recall    <- tp / max(tp + fn, 1)
  c(precision = precision, recall = recall,
    f1  = 2 * precision * recall / max(precision + recall, 1e-9),
    iou = tp / max(tp + fp + fn, 1))
}

# -----------------------------------------------------------------------------
# run_epoch(): one pass over a loader; trains if an optimiser is given.
# -----------------------------------------------------------------------------
run_epoch <- function(model, loader, device, positive_weight, dice_share, optimiser = NULL) {
  training <- !is.null(optimiser)
  if (training) model$train() else model$eval()
  loss_total <- 0; batches <- 0
  counts <- c(true_pos = 0, false_pos = 0, false_neg = 0, true_neg = 0)
  coro::loop(for (batch in loader) {
    image <- batch$image$to(device = device)
    label <- batch$label$to(device = device)
    valid <- batch$valid$to(device = device)
    if (training) {
      optimiser$zero_grad()                          # clear old gradients
      logits <- model(image)                         # forward pass
      loss <- masked_loss(logits, label, valid, positive_weight, dice_share)
      loss$backward()                                # gradients
      optimiser$step()                               # update weights
    } else {
      with_no_grad({
        logits <- model(image)
        loss <- masked_loss(logits, label, valid, positive_weight, dice_share)
      })
    }
    loss_total <- loss_total + loss$item(); batches <- batches + 1
    counts <- counts + count_outcomes(logits$detach(), label, valid)
  })
  c(loss = loss_total / max(batches, 1), accuracy_scores(counts))
}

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

# =============================================================================
# Main
# =============================================================================
torch_set_num_threads(max(1L, parallel::detectCores() - 1L)) # CPU threads, if no GPU
device <- if (cuda_is_available()) torch_device("cuda") else torch_device("cpu")
message("Training on: ", device$type)

patch_index  <- read.csv(file.path("Data", "patches", paste0(prefix, "patch_index.csv")))   # script 03
patch_design <- read.csv(file.path("Data", "patches", paste0(prefix, "patch_design.csv")))
band_statistics <- read.csv(file.path("Data", "patches", paste0(prefix, "band_statistics.csv")))
dir.create(settings$folder_models, recursive = TRUE, showWarnings = FALSE)
write.csv(band_statistics, file.path(settings$folder_models, paste0(prefix, "band_statistics.csv")), # to 05 and 07,
          row.names = FALSE)                                                       # so prediction scales alike
n_folds <- patch_design$folds
resolutions <- sort(unique(patch_index$resolution))
catalogue_file <- file.path(settings$folder_models, paste0(prefix, "model_catalogue.csv"))
catalogue <- if (file.exists(catalogue_file)) read.csv(catalogue_file) else NULL # earlier runs

for (r in seq_along(resolutions)) {
  resolution <- resolutions[r]
  model_folder <- file.path(settings$folder_models, paste0(prefix, resolution_label(resolution)))
  dir.create(model_folder, recursive = TRUE, showWarnings = FALSE)
  index_r <- patch_index[patch_index$resolution == resolution, ]
  stats_r <- band_statistics[abs(band_statistics$resolution - resolution) < 1e-9, ]
  stats_r <- stats_r[order(stats_r$band_index), ]   # band order as in the image
  
  for (k in seq_len(n_folds)) {
    model_path <- file.path(model_folder, sprintf("unet_fold_%d.pt", k))
    if (file.exists(model_path)) {                   # resume: skip finished folds
      message(resolution_label(resolution), " fold ", k, ": model exists, skipped"); next
    }
    roles <- fold_roles(k, n_folds)
    seed  <- patch_design$seed + 1000L * r + k       # unique, recorded seed per model
    set_all_seeds(seed)
    
    train_index <- patches_for(index_r, roles$training,   settings$min_training_share)
    valid_index <- patches_for(index_r, roles$validation, settings$min_training_share)
    hidden <- if (settings$hide_held_out_imagery) roles$held_out else integer(0)
    train_loader <- dataloader(baobab_patch_dataset(train_index$file, roles$training,
                                                    stats_r$mean, stats_r$sd, augment = TRUE,
                                                    hidden_folds = hidden),
                               batch_size = settings$batch_size, shuffle = TRUE, drop_last = TRUE)
    valid_loader <- dataloader(baobab_patch_dataset(valid_index$file, roles$validation,
                                                    stats_r$mean, stats_r$sd, hidden_folds = hidden),
                               batch_size = settings$batch_size, shuffle = FALSE)
    
    # Class weight: non-baobab : baobab pixels of the TRAINING folds only, capped
    usable_train <- sum(train_index[, paste0("usable_fold_", roles$training)])
    baobab_train <- sum(train_index[, paste0("baobab_fold_", roles$training)])
    share_baobab <- max(baobab_train / max(usable_train, 1), 1e-4)
    positive_weight <- min((1 - share_baobab) / share_baobab, settings$max_positive_weight)
    
    model <- unet(channels_in = nrow(stats_r), base_filters = settings$base_filters,
                  dropout = settings$dropout, upsampling = settings$upsampling,
                  decoder_convs = settings$decoder_convolutions)
    model$to(device = device)
    optimiser <- optim_adamw(model$parameters, lr = settings$learning_rate,
                             weight_decay = settings$weight_decay)
    scheduler <- lr_reduce_on_plateau(optimiser, mode = "max", factor = 0.5, patience = 5)
    message(sprintf("%s fold %d: training folds %s, validation fold %d | %d training / %d validation chips | weight %.1f",
                    resolution_label(resolution), k, paste(roles$training, collapse = ","),
                    roles$validation, nrow(train_index), nrow(valid_index), positive_weight))
    
    best_iou <- -Inf; best_epoch <- 0; stale <- 0L; history <- list()
    for (epoch in seq_len(settings$epochs_max)) {
      train_scores <- run_epoch(model, train_loader, device, positive_weight, settings$dice_share, optimiser)
      valid_scores <- run_epoch(model, valid_loader, device, positive_weight, settings$dice_share)
      scheduler$step(valid_scores[["iou"]])
      history[[epoch]] <- data.frame(                # pixel-level scores, threshold 0.5
        epoch = epoch, learning_rate = optimiser$param_groups[[1]]$lr,
        train_loss = train_scores[["loss"]], train_precision = train_scores[["precision"]],
        train_recall = train_scores[["recall"]], train_f1 = train_scores[["f1"]],
        train_iou = train_scores[["iou"]],
        valid_loss = valid_scores[["loss"]], valid_precision = valid_scores[["precision"]],
        valid_recall = valid_scores[["recall"]], valid_f1 = valid_scores[["f1"]],
        valid_iou = valid_scores[["iou"]])
      message(sprintf("  epoch %03d | train loss %.3f P %.3f R %.3f IoU %.3f | validation loss %.3f P %.3f R %.3f F1 %.3f IoU %.3f",
                      epoch, train_scores[["loss"]], train_scores[["precision"]], train_scores[["recall"]],
                      train_scores[["iou"]], valid_scores[["loss"]], valid_scores[["precision"]],
                      valid_scores[["recall"]], valid_scores[["f1"]], valid_scores[["iou"]]))
      if (valid_scores[["iou"]] > best_iou) {
        best_iou <- valid_scores[["iou"]]; best_epoch <- epoch; stale <- 0L
        torch_save(model, model_path)                # whole model (structure + weights), best so far
      } else if ((stale <- stale + 1L) >= settings$patience_stop) {
        break                                        # no progress: stop early
      }
    }
    history <- do.call(rbind, history)
    write.csv(history, file.path(model_folder, sprintf("history_fold_%d.csv", k)), row.names = FALSE)
    best <- history[history$epoch == best_epoch, ]   # scores of the epoch that was kept
    
    catalogue <- rbind(catalogue, data.frame(        # record for scripts 05 and 07
      resolution = resolution, fold = k, path = model_path, validation_fold = roles$validation,
      training_folds = paste(roles$training, collapse = " "),
      training_chips = nrow(train_index), validation_chips = nrow(valid_index),
      positive_weight = positive_weight, best_epoch = best_epoch, best_validation_iou = best_iou,
      best_validation_precision = best$valid_precision, best_validation_recall = best$valid_recall,
      best_validation_f1 = best$valid_f1,
      seed = seed, base_filters = settings$base_filters, upsampling = settings$upsampling,
      decoder_convolutions = settings$decoder_convolutions,
      held_out_imagery_hidden = settings$hide_held_out_imagery,
      bands = nrow(stats_r),
      band_names = patch_design$band_names, input_scaling = patch_design$input_scaling))
    write.csv(catalogue, catalogue_file, row.names = FALSE) # saved after every model
  }
}
writeLines(capture.output(sessionInfo()), file.path(settings$folder_models, paste0(prefix, "session_info_training.txt")))
