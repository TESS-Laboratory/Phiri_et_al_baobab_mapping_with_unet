# =============================================================================
# 08_figure
#
# Manuscript figures (Figures 3 to 7 and Figure S5) and the detection table
# (Table S3), from the script 06 evaluations (leaf-off, leaf-on and stacked
# products) and the transfer run.
#
# Figure labels describe canopy condition rather than month, so that
# July (dry season baobabs no leaves) = "leaf-off";
# February (wet season, baobabs in leaf) = "leaf-on".
# =============================================================================

library(terra)
library(ggplot2)
library(patchwork)
invisible(Sys.setlocale("LC_CTYPE", if (.Platform$OS.type == "windows") "English_United Kingdom.utf8" else "C.UTF-8"))

# --- Setup -----------------------------------------------------------------

here::here()
settings <- list(
  score_files = c(
    july     = file.path("outputs", "evaluation", "scores.csv"),
    february = file.path("outputs", "evaluation", "february_scores.csv"),
    combined = file.path("outputs", "evaluation", "feb_july_16_band_scores.csv")),
  site_names = c(kremetart = "Kremetart", mapungubwe = "Mapungubwe"),
  land_use_files = c(
    "Agriculture Land" = file.path("Data", "land_use", "Irrigated_landscapes_evaluation.gpkg"),
    "Nature Reserve"   = file.path("Data", "land_use", "game_reserve_evaluation.gpkg"),
    "National Park"    = file.path("Data", "land_use", "Mapungubwe_Evaluation_Site.gpkg")),
  land_use_by_site = c(mapungubwe = "National Park"),   # fallback for crowns outside the polygons
  land_use_order   = c("Agriculture Land", "Nature Reserve", "National Park"),
  font_family    = "Arial",
  base_size      = 11,
  width_mm       = 190,
  dpi            = 1000,
  table_number   = "S3",
  # Figure 4 (moving-window F1)
  window_crowns     = 100,     # crowns in each F1 window
  min_window_crowns = 21,      # smallest window allowed at the ends of the size range
  bootstrap_runs    = 1000,    # resamples for the 95% band
  area_axis_min     = 3,       # m2; smallest object kept in script 06
  seed              = 2026,
  # Figure 7 (transfer)
  transfer_file       = file.path("outputs", "transfer", "transfer_scores.csv"),
  transfer_resolution = 0.9,
  folder_figures = file.path("outputs", "figures")
)

colours_site_season <- c("Kremetart – leaf-off + leaf-on" = "#F8766D", "Kremetart – leaf-on"   = "#7CAE00",
                         "Kremetart – leaf-off"            = "#00BFC4", "Mapungubwe – leaf-off" = "#C77CFF")
colours_resolution  <- c("0.3 m" = "#264653", "0.9 m" = "#2A9D8F", "2.7 m" = "#E9C46A", "8.1 m" = "#D62728")
colours_land_use    <- c("Agriculture Land" = "#000000", "Nature Reserve" = "#2A9D8F", "National Park" = "#D62728")
shapes_land_use     <- c("Agriculture Land" = 4, "Nature Reserve" = 17, "National Park" = 18)
colours_imagery     <- c("Leaf-on (single date)" = "#20B2AA", "Leaf-off (single date)" = "#000000",
                         "Leaf-off + leaf-on (two dates)" = "#B22222")
shapes_imagery      <- c("Leaf-on (single date)" = 17, "Leaf-off (single date)" = 4,
                         "Leaf-off + leaf-on (two dates)" = 18)
metric_labels       <- c(f1 = "F1-score", precision = "Precision", recall = "Recall")
colours_model       <- c("Within-site" = "#264653", "Cross-site" = "#2A9D8F", "Universal" = "grey75")

# --- Functions ----------------------------------------------------------------

theme_journal <- function(settings) {
  b <- settings$base_size
  theme_classic(base_size = b, base_family = settings$font_family) +
    theme(
      axis.title       = element_text(size = b + 1, face = "bold", colour = "black"),
      axis.text        = element_text(size = b, colour = "black"),
      axis.line        = element_line(colour = "black", linewidth = 0.5),
      axis.ticks       = element_line(colour = "black", linewidth = 0.5),
      strip.background = element_rect(fill = "#D9D9D9", colour = "grey30", linewidth = 0.5),
      strip.text       = element_text(size = b + 1, face = "bold", colour = "black",
                                      margin = margin(4, 4, 4, 4)),
      legend.position  = "bottom",
      legend.title     = element_text(size = b, colour = "black"),
      legend.text      = element_text(size = b, colour = "black"),
      legend.key.width = unit(0.9, "cm"),
      legend.margin    = margin(0, 0, 0, 0),
      panel.spacing    = unit(0.8, "cm"),
      plot.margin      = margin(6, 8, 6, 6))
}

# Saves a figure as PNG and LZW-compressed TIFF at settings$dpi, and as PDF.

save_figure <- function(plot, name, height_mm, settings) {
  base <- file.path(settings$folder_figures, name)
  grDevices::png(paste0(base, ".png"), width = settings$width_mm, height = height_mm, units = "mm",
                 res = settings$dpi, type = "cairo", bg = "white")
  print(plot)
  grDevices::dev.off()
  grDevices::tiff(paste0(base, ".tif"), width = settings$width_mm, height = height_mm, units = "mm",
                  res = settings$dpi, type = "cairo", compression = "lzw", bg = "white")
  print(plot)
  grDevices::dev.off()
  grDevices::cairo_pdf(paste0(base, ".pdf"), width = settings$width_mm / 25.4,
                       height = height_mm / 25.4, bg = "white")
  print(plot)
  grDevices::dev.off()
  message("Saved ", base)
}

grain_factor <- function(resolution) factor(sprintf("%.1f", resolution), levels = c("0.3", "0.9", "2.7", "8.1"))

# Reshapes precision, recall and F1 columns into one row per metric.

long_scores <- function(table, id_columns) {
  rows <- lapply(names(metric_labels), function(m) {
    out <- table[, id_columns, drop = FALSE]
    out$metric <- factor(metric_labels[[m]], levels = metric_labels)
    out$score  <- table[[m]]
    out
  })
  do.call(rbind, rows)
}

# One-to-one matching of predicted objects and reference crowns

match_objects <- function(predicted, reference) {
  reference$ref_area <- expanse(reference)
  ref_table  <- data.frame(crown_id = reference$crown_id, matched = FALSE, object_id = NA_integer_)
  pred_table <- data.frame(object_id = seq_along(predicted), matched = FALSE)
  if (length(predicted) == 0) return(list(reference = ref_table, predicted = pred_table))
  predicted$object_id <- seq_along(predicted)
  predicted$pred_area <- expanse(predicted)
  pieces <- intersect(predicted[, c("object_id", "pred_area")], reference[, c("crown_id", "ref_area")])
  if (length(pieces) > 0) {
    pairs <- as.data.frame(pieces)
    pairs$overlap <- expanse(pieces)
    pairs <- aggregate(overlap ~ object_id + crown_id + pred_area + ref_area, pairs, sum)
    pairs$iou <- pairs$overlap / (pairs$pred_area + pairs$ref_area - pairs$overlap)
    pairs <- pairs[pairs$overlap > 0, ]
    pairs <- pairs[order(-pairs$iou), ]
    used_pred <- integer(0); used_ref <- integer(0)
    for (i in seq_len(nrow(pairs))) {
      if (pairs$object_id[i] %in% used_pred || pairs$crown_id[i] %in% used_ref) next
      used_pred <- c(used_pred, pairs$object_id[i]); used_ref <- c(used_ref, pairs$crown_id[i])
      r <- match(pairs$crown_id[i], ref_table$crown_id)
      ref_table$matched[r] <- TRUE; ref_table$object_id[r] <- pairs$object_id[i]
      pred_table$matched[pairs$object_id[i]] <- TRUE
    }
  }
  list(reference = ref_table, predicted = pred_table)
}

# Precision, recall and F1 within groups (size class or land use). A matched
# object takes the group of its crown; a false positive keeps its own group.
group_scores <- function(matches, crown_group, object_group, groups) {
  object_group_final <- object_group
  hit <- !is.na(matches$reference$object_id)
  object_group_final[matches$reference$object_id[hit]] <- crown_group[hit]
  do.call(rbind, lapply(groups, function(g) {
    tp <- sum(matches$reference$matched & crown_group %in% g)
    fn <- sum(!matches$reference$matched & crown_group %in% g)
    fp <- sum(!matches$predicted$matched & object_group_final %in% g)
    precision <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
    recall    <- if (tp + fn > 0) tp / (tp + fn) else NA_real_
    data.frame(group = g, n = tp + fn, true_pos = tp, false_pos = fp, false_neg = fn,
               precision = precision, recall = recall,
               f1 = if (isTRUE(precision + recall > 0)) 2 * precision * recall / (precision + recall) else NA_real_)
  }))
}

read_objects <- function(site, resolution) {
  path <- file.path("outputs", "evaluation", sprintf("objects_%s_%.1fm.gpkg", site, resolution))
  if (!file.exists(path)) stop("Missing ", path, ". Run script 06 for the July product first.")
  objects <- vect(path)
  if (!"area_m2" %in% names(objects)) objects$area_m2 <- expanse(objects)
  objects
}

# Moving-window F1 along canopy area.

window_f1 <- function(area, detected, fp_area, window_crowns, min_window_crowns) {
  o <- order(area)
  a <- area[o]; d <- detected[o]; m <- length(a)
  i <- seq_len(m)
  half <- pmax(pmin(floor(window_crowns / 2), i - 1, m - i), floor(min_window_crowns / 2))
  lo_i <- pmax(1, i - half)
  hi_i <- pmin(m, i + half)
  tp <- cumsum(c(0, d))[hi_i + 1] - cumsum(c(0, d))[lo_i]
  crowns <- hi_i - lo_i + 1
  lo <- ifelse(lo_i == 1, -Inf, a[lo_i])
  hi <- ifelse(hi_i == m, Inf, a[hi_i])
  fp_sorted <- sort(fp_area)
  fp <- findInterval(hi, fp_sorted) - findInterval(lo, fp_sorted, left.open = TRUE)
  precision <- tp / pmax(tp + fp, 1)
  recall    <- tp / crowns
  f1 <- ifelse(precision + recall > 0, 2 * precision * recall / (precision + recall), 0)
  data.frame(area_m2 = a, f1 = f1, crowns = crowns)
}

# Same line with a 95% bootstrap band. Crowns and false positives are
# resampled with replacement, the line is recomputed for each resample,
# and the band is the 2.5th to 97.5th percentile of the resampled lines.

window_f1_band <- function(area, detected, fp_area, settings) {
  line <- window_f1(area, detected, fp_area, settings$window_crowns, settings$min_window_crowns)
  runs <- replicate(settings$bootstrap_runs, {
    pick    <- sample.int(length(area), replace = TRUE)
    fp_pick <- if (length(fp_area) > 0) fp_area[sample.int(length(fp_area), replace = TRUE)] else fp_area
    b <- window_f1(area[pick], detected[pick], fp_pick, settings$window_crowns, settings$min_window_crowns)
    approx(log(b$area_m2), b$f1, xout = log(line$area_m2), rule = 2, ties = mean)$y
  })
  line$lower <- apply(runs, 1, quantile, 0.025, names = FALSE)
  line$upper <- apply(runs, 1, quantile, 0.975, names = FALSE)
  line
}


# --- Scores -------------------------------------------------------------------

dir.create(settings$folder_figures, recursive = TRUE, showWarnings = FALSE)
resolutions <- c(0.3, 0.9, 2.7, 8.1)

scores <- do.call(rbind, lapply(names(settings$score_files), function(product) {
  table <- read.csv(settings$score_files[[product]])
  table$product <- product
  table[, c("product", "site", "resolution", "reference_trees", "predicted_objects",
            "true_pos", "false_pos", "false_neg", "precision", "recall", "f1")]
}))
scores$site_name <- unname(settings$site_names[scores$site])

# --- Figure 3: detection by spatial grain, site and image product -------------

season <- c(july = "leaf-off", february = "leaf-on", combined = "leaf-off + leaf-on")  # product -> canopy condition
figure_1 <- scores
figure_1$site_season <- factor(paste(figure_1$site_name, "–", season[figure_1$product]),
                               levels = names(colours_site_season))
figure_1 <- figure_1[!is.na(figure_1$site_season), ]
data_1 <- long_scores(figure_1, c("site_season", "resolution"))
data_1$grain <- grain_factor(data_1$resolution)
write.csv(data_1, file.path(settings$folder_figures, "figure_data_3.csv"), row.names = FALSE)

plot_1 <- ggplot(data_1, aes(grain, score, colour = site_season, group = site_season)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3.2) +
  facet_wrap(~ metric, nrow = 1) +
  coord_cartesian(clip = "off") +
  scale_colour_manual(values = colours_site_season, name = "Site – canopy condition") +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0.02, 0))) +
  labs(x = "Spatial grain (m)", y = "Detection score") +
  theme_journal(settings) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE, title.position = "top"))
save_figure(plot_1, "Figure_3_grain_site_product", 122, settings)

# --- Crown-level results (July, both sites) -----------------------------------

crowns  <- vect(file.path("Data", "reference", "crowns.gpkg"))
baobabs <- crowns[crowns$class == 1]

breaks <- quantile(baobabs$area_m2, c(1 / 3, 2 / 3), names = FALSE)
size_labels <- c(sprintf("Small\n(0–%.1f m²)", breaks[1]),
                 sprintf("Medium\n(%.1f–%.1f m²)", breaks[1], breaks[2]),
                 sprintf("Large\n(%.1f–%.0f m²)", breaks[2], max(baobabs$area_m2)))
size_class <- function(area) size_labels[findInterval(area, breaks, rightmost.closed = FALSE) + 1]

missing_files <- settings$land_use_files[!file.exists(settings$land_use_files)]
if (length(missing_files) > 0) stop("Land-use file(s) not found: ", paste(missing_files, collapse = ", "))
land_use_polygons <- do.call(rbind, lapply(names(settings$land_use_files), function(name) {
  outline <- aggregate(makeValid(project(vect(settings$land_use_files[[name]]), crs(crowns))))
  outline <- outline[, 0]
  outline$land_use <- name
  outline
}))
land_use_of <- function(points, site) {
  out <- rep(NA_character_, length(points))
  if (!is.null(land_use_polygons) && length(points) > 0) {
    inside <- relate(points, land_use_polygons, "intersects")
    first  <- apply(inside, 1, function(r) if (any(r)) which(r)[1] else NA_integer_)
    out <- land_use_polygons$land_use[first]
  }
  if (site %in% names(settings$land_use_by_site)) out[is.na(out)] <- settings$land_use_by_site[[site]]
  out
}

size_rows <- list(); land_rows <- list(); crown_rows <- list(); fp_rows <- list()
for (site in names(settings$site_names)) {
  reference <- baobabs[baobabs$site == site]
  crown_points <- vect(cbind(reference$centre_x, reference$centre_y), crs = crs(reference))
  crown_size <- size_class(reference$area_m2)
  crown_land <- land_use_of(crown_points, site)
  if (any(is.na(crown_land))) {
    message(settings$site_names[[site]], ": ", sum(is.na(crown_land)), " of ", length(crown_land),
            " crowns fall outside the land-use polygons and are left out of Figure 6")
  }
  for (resolution in resolutions) {
    objects <- read_objects(site, resolution)
    matches <- match_objects(objects, reference)
    object_points <- if (length(objects) > 0) centroids(objects, inside = TRUE) else vect()
    crown_rows[[length(crown_rows) + 1]] <- data.frame(
      site = site, resolution = resolution, area_m2 = reference$area_m2, detected = matches$reference$matched)
    fp_area <- if (length(objects) > 0) objects$area_m2[!matches$predicted$matched] else numeric(0)
    if (length(fp_area) > 0) {
      fp_rows[[length(fp_rows) + 1]] <- data.frame(site = site, resolution = resolution, area_m2 = fp_area)
    }
    s <- group_scores(matches, crown_size, size_class(objects$area_m2), size_labels)
    size_rows[[length(size_rows) + 1]] <- cbind(site = settings$site_names[[site]], resolution = resolution, s)
    l <- group_scores(matches, crown_land, land_use_of(object_points, site), settings$land_use_order)
    land_rows[[length(land_rows) + 1]] <- cbind(site = settings$site_names[[site]], resolution = resolution, l)
  }
}

# --- Figure S5: detection by crown size class ---------------------------------

sizes <- do.call(rbind, size_rows)
write.csv(sizes, file.path(settings$folder_figures, "figure_data_S5.csv"), row.names = FALSE)
data_2 <- long_scores(sizes, c("site", "resolution", "group", "n"))
data_2$group <- factor(data_2$group, levels = size_labels)
data_2$resolution_label <- factor(sprintf("%.1f m", data_2$resolution), levels = names(colours_resolution))
data_2$site <- factor(data_2$site, levels = settings$site_names)
n_labels <- unique(data_2[, c("site", "metric", "group", "n")])

plot_2 <- ggplot(data_2, aes(group, score, fill = resolution_label)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  geom_text(data = n_labels, aes(group, 1.1, label = paste("n =", n)), inherit.aes = FALSE,
            size = (settings$base_size - 1) / .pt, family = settings$font_family, colour = "grey25") +
  facet_grid(site ~ metric) +
  scale_fill_manual(values = colours_resolution, name = "Resolution") +
  scale_y_continuous(limits = c(0, 1.17), breaks = seq(0, 1, 0.2), expand = expansion(mult = c(0, 0))) +
  labs(x = "Crown size class", y = "Detection score") +
  theme_journal(settings) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, lineheight = 0.9),
        axis.title  = element_text(face = "plain"),
        legend.key.width = unit(0.6, "cm"),
        panel.border = element_rect(fill = NA, colour = NA)) +
  guides(fill = guide_legend(nrow = 1))
save_figure(plot_2, "Figure_S5_crown_size", 150, settings)

# --- Figure 6: land-use settings (sites pooled) -------------------------------
land <- do.call(rbind, land_rows)
land <- land[land$n > 0, ]
land <- do.call(rbind, lapply(split(land, list(land$group, land$resolution), drop = TRUE), function(d) {
  tp <- sum(d$true_pos); fp <- sum(d$false_pos); fn <- sum(d$false_neg)
  p <- tp / max(tp + fp, 1); r <- tp / max(tp + fn, 1)
  data.frame(group = d$group[1], resolution = d$resolution[1], n = tp + fn,
             true_pos = tp, false_pos = fp, false_neg = fn,
             precision = p, recall = r, f1 = if (p + r > 0) 2 * p * r / (p + r) else 0)
}))
write.csv(land, file.path(settings$folder_figures, "figure_data_6.csv"), row.names = FALSE)
land_n <- tapply(land$n, land$group, max)
land_levels <- settings$land_use_order[settings$land_use_order %in% land$group]
land_names  <- setNames(sprintf("%s (n = %d)", land_levels, land_n[land_levels]), land_levels)
data_3 <- long_scores(land, c("group", "resolution"))
data_3$group <- factor(data_3$group, levels = land_levels)
data_3$grain <- grain_factor(data_3$resolution)

plot_3 <- ggplot(data_3, aes(grain, score, colour = group, shape = group, group = group)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3.4, stroke = 1.3) +
  facet_wrap(~ metric, nrow = 1) +
  coord_cartesian(clip = "off") +
  scale_colour_manual(values = colours_land_use, labels = land_names, name = "Land-use type") +
  scale_shape_manual(values = shapes_land_use, labels = land_names, name = "Land-use type") +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2), expand = expansion(mult = c(0.02, 0))) +
  labs(x = "Spatial grain (m)", y = "Detection score") +
  theme_journal(settings) +
  guides(colour = guide_legend(nrow = 1, title.position = "top"),
         shape  = guide_legend(nrow = 1, title.position = "top"))
save_figure(plot_3, "Figure_6_land_use", 115, settings)

# --- Figure 4: detection against crown area -----------------------------------
# Columns: Kremetart, Mapungubwe and both sites together. Rows, sharing a
# log-scaled area axis:
#   top     number of reference crowns by canopy area
#   middle  logistic fit of detected (1/0) on log(area), one curve per grain,
#           with A50 (the area detected half of the time) marked
#   bottom  moving-window F1-score with its 95% bootstrap band

set.seed(settings$seed)
crown_table <- do.call(rbind, crown_rows)
fp_table    <- if (length(fp_rows) > 0) do.call(rbind, fp_rows) else
  data.frame(site = character(0), resolution = numeric(0), area_m2 = numeric(0))
crown_table$resolution_label <- factor(sprintf("%.1f m", crown_table$resolution), levels = names(colours_resolution))
write.csv(crown_table, file.path(settings$folder_figures, "figure_data_4_crowns.csv"), row.names = FALSE)

columns_5 <- list("Kremetart" = "kremetart", "Mapungubwe" = "mapungubwe",
                  "Kremetart + Mapungubwe" = c("kremetart", "mapungubwe"))
area_max   <- max(baobabs$area_m2)
area_range <- c(settings$area_axis_min, area_max * 1.05)
area_grid  <- exp(seq(log(settings$area_axis_min), log(area_max), length.out = 400))
area_axis  <- scale_x_log10(limits = area_range, breaks = c(3, 10, 30, 100, 300, 1000),
                            labels = c("3", "10", "30", "100", "300", "1000"), expand = c(0, 0))
no_y_axis  <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                    axis.line.y = element_blank(), axis.title.y = element_blank())
panels_5 <- list(); curve_rows <- list(); f1_rows <- list()

for (column in names(columns_5)) {
  first_column <- column == names(columns_5)[1]
  sites_c  <- columns_5[[column]]
  crowns_c <- crown_table[crown_table$site %in% sites_c, ]
  crowns_once <- crowns_c[crowns_c$resolution == resolutions[1], ]
  
  curves <- do.call(rbind, lapply(split(crowns_c, crowns_c$resolution_label, drop = TRUE), function(d) {
    fit <- suppressWarnings(glm(detected ~ log(area_m2), family = binomial, data = d))
    b <- coef(fit)
    data.frame(resolution_label = d$resolution_label[1], area_m2 = area_grid,
               probability = predict(fit, data.frame(area_m2 = area_grid), type = "response"),
               a50_m2 = unname(exp(-b[1] / b[2])))
  }))
  curve_rows[[column]] <- cbind(column = column, curves)
  
  # A50 labels stacked under the 0.5 line, just right of the largest A50
  half_marks <- unique(curves[, c("resolution_label", "a50_m2")])
  half_marks <- half_marks[order(half_marks$resolution_label), ]
  half_marks$label   <- sprintf("%.0f m²", half_marks$a50_m2)
  half_marks$label_x <- max(half_marks$a50_m2) * 1.25
  half_marks$label_y <- 0.44 - 0.08 * (seq_len(nrow(half_marks)) - 1)
  
  f1 <- do.call(rbind, lapply(resolutions, function(r) {
    d  <- crowns_c[crowns_c$resolution == r, ]
    fp <- fp_table$area_m2[fp_table$site %in% sites_c & fp_table$resolution == r]
    out <- window_f1_band(d$area_m2, d$detected, fp, settings)
    out$resolution_label <- factor(sprintf("%.1f m", r), levels = names(colours_resolution))
    out
  }))
  f1_rows[[column]] <- cbind(column = column, f1)
  
  histogram_panel <- ggplot(crowns_once, aes(area_m2)) +
    geom_histogram(bins = 30, fill = "grey65", colour = "white", linewidth = 0.2) +
    area_axis +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(title = column, x = NULL, y = if (first_column) "Crowns" else NULL) +
    theme_journal(settings) +
    theme(axis.text.x = element_blank(),
          plot.title = element_text(size = settings$base_size + 1, face = "bold", hjust = 0.5))
  
  curve_panel <- ggplot(curves, aes(area_m2, probability, colour = resolution_label)) +
    geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey40") +
    geom_segment(data = half_marks, aes(x = a50_m2, xend = a50_m2, y = 0, yend = 0.5),
                 linetype = "dotted", linewidth = 0.6) +
    geom_line(linewidth = 1.1) +
    geom_point(data = half_marks, aes(a50_m2, 0.5), size = 2.6) +
    geom_text(data = half_marks, aes(label_x, label_y, label = label), hjust = 0,
              size = (settings$base_size - 2) / .pt, family = settings$font_family, show.legend = FALSE) +
    scale_colour_manual(values = colours_resolution, guide = "none") +
    area_axis +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    labs(x = NULL, y = if (first_column) "Probability of detection" else NULL) +
    theme_journal(settings) +
    theme(axis.text.x = element_blank())
  
  f1_panel <- ggplot(f1, aes(area_m2, f1, colour = resolution_label, fill = resolution_label)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.9) +
    scale_colour_manual(values = colours_resolution, name = "Resolution", drop = FALSE) +
    scale_fill_manual(values = colours_resolution, guide = "none") +
    area_axis +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    labs(x = "Canopy area (m²)", y = if (first_column) "F1-score" else NULL) +
    theme_journal(settings)
  
  if (!first_column) {
    histogram_panel <- histogram_panel + no_y_axis
    curve_panel     <- curve_panel + no_y_axis
    f1_panel        <- f1_panel + no_y_axis
  }
  panels_5[[column]] <- histogram_panel / curve_panel / f1_panel + plot_layout(heights = c(0.35, 1, 1))
}
write.csv(do.call(rbind, curve_rows), file.path(settings$folder_figures, "figure_data_4_curves.csv"), row.names = FALSE)
write.csv(do.call(rbind, f1_rows), file.path(settings$folder_figures, "figure_data_4_f1.csv"), row.names = FALSE)

plot_5 <- wrap_plots(panels_5, nrow = 1) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_figure(plot_5, "Figure_4_detection_by_crown_area", 215, settings)

# --- Figure 5: leaf-off, leaf-on and stacked imagery at Kremetart -------------

composition <- c(february = "Leaf-on (single date)", july = "Leaf-off (single date)",
                 combined = "Leaf-off + leaf-on (two dates)")                   # product -> canopy condition
figure_4 <- scores[scores$site == "kremetart", ]
figure_4$composition <- factor(composition[figure_4$product], levels = names(colours_imagery))
data_4 <- long_scores(figure_4, c("composition", "resolution"))
data_4$grain <- grain_factor(data_4$resolution)
write.csv(data_4, file.path(settings$folder_figures, "figure_data_5.csv"), row.names = FALSE)

plot_4 <- ggplot(data_4, aes(grain, score, colour = composition, shape = composition, group = composition)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3.4, stroke = 1.3) +
  facet_wrap(~ metric, nrow = 1) +
  coord_cartesian(clip = "off") +
  scale_colour_manual(values = colours_imagery, name = "Canopy condition of imagery") +
  scale_shape_manual(values = shapes_imagery, name = "Canopy condition of imagery") +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2), expand = expansion(mult = c(0.02, 0))) +
  labs(x = "Spatial grain (m)", y = "Detection score") +
  theme_journal(settings) +
  guides(colour = guide_legend(nrow = 1, title.position = "top"),
         shape  = guide_legend(nrow = 1, title.position = "top"))
save_figure(plot_4, "Figure_5_imagery_composition", 115, settings)

# --- Figure 7: transfer between sites at 0.9 m --------------------------------

transfer <- read.csv(settings$transfer_file)
both     <- read.csv(settings$score_files[["july"]])
both     <- both[abs(both$resolution - settings$transfer_resolution) < 1e-9, ]

levels_training <- names(colours_model)
rows <- rbind(
  data.frame(test_site = transfer$test_site,
             training  = ifelse(transfer$run == "within_site", levels_training[1], levels_training[2]),
             train_site = transfer$train_site,
             precision = transfer$precision, recall = transfer$recall, f1 = transfer$f1),
  data.frame(test_site = both$site, training = levels_training[3], train_site = "both",
             precision = both$precision, recall = both$recall, f1 = both$f1))
plot_data <- do.call(rbind, lapply(names(metric_labels), function(m)
  data.frame(rows[, c("test_site", "training", "train_site")],
             metric = factor(metric_labels[[m]], levels = metric_labels), score = rows[[m]])))
plot_data$training <- factor(plot_data$training, levels = levels_training)
plot_data$panel <- factor(unname(settings$site_names[plot_data$test_site]), levels = unname(settings$site_names))
write.csv(plot_data, file.path(settings$folder_figures, "figure_data_7.csv"), row.names = FALSE)

plot_6 <- ggplot(plot_data, aes(metric, score, fill = training)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  geom_text(aes(label = sprintf("%.2f", score)), position = position_dodge(width = 0.85), vjust = -0.4,
            size = (settings$base_size - 2) / .pt, family = settings$font_family) +
  facet_wrap(~ panel) +
  scale_fill_manual(values = colours_model, name = "Model", drop = FALSE) +
  scale_y_continuous(limits = c(0, 1.07), breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
  labs(x = NULL, y = sprintf("Detection score (%.1f m)", settings$transfer_resolution)) +
  theme_journal(settings) +
  theme(legend.key.width = unit(1.2, "lines")) +
  guides(fill = guide_legend(nrow = 1, title.position = "top"))
save_figure(plot_6, "Figure_7_transfer_0.9m", 110, settings)

# --- Table S3: detection table -------------------------------------------------

season_order <- c(combined = "Stacked (leaf-off + leaf-on)", february = "Leaf-on (February)", july = "Leaf-off (July)")
detection_table <- data.frame(
  Site                 = scores$site_name,
  `Image product`      = unname(season_order[scores$product]),
  `Grain (m)`          = scores$resolution,
  `Reference crowns`   = scores$reference_trees,
  `Predicted polygons` = scores$predicted_objects,
  TP = scores$true_pos, FP = scores$false_pos, FN = scores$false_neg,
  Precision = round(scores$precision, 3), Recall = round(scores$recall, 3), F1 = round(scores$f1, 3),
  check.names = FALSE)
detection_table <- detection_table[order(match(detection_table$Site, settings$site_names),
                                         match(detection_table$`Image product`, season_order),
                                         detection_table$`Grain (m)`), ]
write.csv(detection_table, file.path(settings$folder_figures, "Table_detection_scores.csv"), row.names = FALSE)

# Word version in journal style (needs flextable and officer)
if (requireNamespace("flextable", quietly = TRUE) && requireNamespace("officer", quietly = TRUE)) {
  word_table <- detection_table
  word_table$`Grain (m)` <- sprintf("%.1f", word_table$`Grain (m)`)
  for (column in c("Precision", "Recall", "F1")) word_table[[column]] <- sprintf("%.3f", word_table[[column]])
  repeated <- c(FALSE, head(paste(word_table$Site, word_table$`Image product`), -1) ==
                  tail(paste(word_table$Site, word_table$`Image product`), -1))
  word_table$Site[repeated]   <- ""
  word_table$`Image product`[repeated] <- ""
  ft <- flextable::flextable(word_table)
  ft <- flextable::font(ft, fontname = settings$font_family, part = "all")
  ft <- flextable::fontsize(ft, size = 10, part = "all")
  ft <- flextable::bold(ft, part = "header")
  ft <- flextable::align(ft, j = 3:ncol(word_table), align = "right", part = "all")
  ft <- flextable::border_remove(ft)
  rule <- officer::fp_border(color = "black", width = 1)
  thin <- officer::fp_border(color = "grey60", width = 0.5)
  ft <- flextable::hline_top(ft, border = rule, part = "header")
  ft <- flextable::hline_bottom(ft, border = rule, part = "header")
  ft <- flextable::hline_bottom(ft, border = rule, part = "body")
  block_ends <- which(c(!repeated[-1], FALSE))[-sum(!repeated)]
  ft <- flextable::hline(ft, i = block_ends, border = thin, part = "body")
  ft <- flextable::padding(ft, padding.top = 2, padding.bottom = 2, part = "all")
  ft <- flextable::autofit(ft)
  caption_text <- sprintf("Table %s. Object-level detection of baobab crowns by site, image product and spatial grain.",
                          settings$table_number)
  ft <- flextable::set_caption(ft, align_with_table = FALSE,
                               caption = flextable::as_paragraph(flextable::as_chunk(caption_text,
                                                                                     props = officer::fp_text(font.family = settings$font_family, font.size = 10))),
                               fp_p = officer::fp_par(text.align = "left", padding.bottom = 4))
  ft <- flextable::add_footer_lines(ft, values = paste(
    "TP, true positives (reference crowns matched by a predicted polygon); FP, false positives",
    "(predicted polygons matching no reference crown); FN, false negatives (reference crowns not detected).",
    "Precision = TP/(TP + FP); Recall = TP/(TP + FN); F1 = 2 × Precision × Recall/(Precision + Recall).",
    "Stacked: leaf-off (July) and leaf-on (February) images stacked (16 bands). Grain in metres."))
  ft <- flextable::font(ft, fontname = settings$font_family, part = "footer")
  ft <- flextable::fontsize(ft, size = 9, part = "footer")
  flextable::save_as_docx(ft, path = file.path(settings$folder_figures, "Table_detection_scores.docx"),
                          pr_section = officer::prop_section(page_size = officer::page_size(orient = "landscape")))
  message("Saved Table_detection_scores.csv and .docx")
} else {
  message("Saved Table_detection_scores.csv (install flextable and officer for the Word version)")
}
