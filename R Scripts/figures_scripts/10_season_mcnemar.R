# =============================================================================
# 10_season_mcnemar
# Tests whether adding leaf-on (February) bands to leaf-off (July) bands
# changes which baobabs are found at Kremetart, with McNemar's exact test,
# and draws Figure S6. Both products are compared on the same reference
# crowns: those that lie on valid pixels of the stacked image
# =============================================================================

library(ggplot2)
invisible(Sys.setlocale("LC_CTYPE", if (.Platform$OS.type == "windows") "English_United Kingdom.utf8" else "C.UTF-8"))

# --- Setup -----------------------------------------------------------------

here::here()
settings <- list(
  font_family    = "Arial",
  base_size      = 11,
  width_mm       = 190,
  dpi            = 1000,
  folder_evaluation  = file.path("outputs", "evaluation"),   # where season_mcnemar.csv is written
  season_site        = "kremetart",                          # the only site with both seasons
  season_match_files = c(                                    # one row per crown and grain, from script 06
    july     = file.path("outputs", "evaluation", "tree_matches.csv"),
    combined = file.path("outputs", "evaluation", "feb_july_16_band_tree_matches.csv")),
  season_groups = c("Found by both"                    = "grey75",    # agree: found
                    "Found only by leaf-off"           = "#264653",   # disagree (counted by the test)
                    "Found only by leaf-off + leaf-on" = "#E76F51",   # disagree (counted by the test)
                    "Missed by both"                   = "#BFDCEB"),  # agree: missed (light blue)
  season_height_mm   = 90,                                   # height of the season figure
  folder_figures = file.path("outputs", "figures")
)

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

# read_matches(): reads one row per reference crown and grain from script 06,
# with TRUE when the crown was matched (detected) and FALSE when it was missed.
read_matches <- function(path) {
  if (!file.exists(path)) stop("Missing ", path, ". Run script 06 first.")  # clear message if the file is absent
  d <- read.csv(path)                              # read the table of crowns
  d$matched <- as.logical(d$matched)               # "TRUE"/"FALSE" text becomes TRUE/FALSE
  stopifnot(!anyNA(d$matched))                     # stop if any crown has no detected/missed value
  d                                                # return the table
}

# mcnemar_exact(): McNemar's exact test from the two disagreement counts.
# Only crowns found by one product but not the other carry information. Under
# "no difference", each of them is equally likely to fall on either side, so
# the count found only by the first product follows a binomial distribution
# with probability 0.5.
mcnemar_exact <- function(only_first, only_second) {
  n <- only_first + only_second                    # all disagreements
  if (n == 0) return(1)                            # no disagreement: nothing to test
  binom.test(only_first, n, p = 0.5)$p.value       # two-sided exact p-value
}

# recall_difference(): difference in recall (second minus first) for paired
# crowns, with a 95% Wald confidence interval for paired proportions. Only
# disagreements change recall: each crown found only by the second product
# adds 1/n, each found only by the first subtracts 1/n.
#   difference = (only_second - only_first) / n
#   SE         = sqrt(only_first + only_second - (only_first - only_second)^2 / n) / n
recall_difference <- function(only_first, only_second, n) {
  difference <- (only_second - only_first) / n                                 # change in recall
  se <- sqrt(only_first + only_second - (only_first - only_second)^2 / n) / n  # its standard error
  c(difference = difference,                                                   # named vector of three values
    ci_low  = difference - 1.96 * se,                                          # lower 95% limit
    ci_high = difference + 1.96 * se)                                          # upper 95% limit
}

dir.create(settings$folder_figures, recursive = TRUE, showWarnings = FALSE)

# --- McNemar's exact test at Kremetart ----------------------------------------

matches_july     <- read_matches(settings$season_match_files[["july"]])       # July results, both sites
matches_combined <- read_matches(settings$season_match_files[["combined"]])   # July + February results
matches_july     <- matches_july[matches_july$site == settings$season_site, ] # keep Kremetart only

season_rows <- list()                                                         # one row per grain, filled below
for (resolution in sort(unique(matches_combined$resolution))) {               # 0.3, 0.9, 2.7 and 8.1 m in turn
  combined_g <- matches_combined[abs(matches_combined$resolution - resolution) < 1e-9, ] # crowns common to both images
  stopifnot(!anyDuplicated(combined_g$crown_id))                              # each crown must appear only once
  july_g <- matches_july[abs(matches_july$resolution - resolution) < 1e-9, ]  # July results at this grain
  july_g <- july_g[match(combined_g$crown_id, july_g$crown_id), ]             # same crowns, same order
  stopifnot(!anyNA(july_g$crown_id))                                          # every common crown must exist in July
  
  found_both    <- sum(july_g$matched & combined_g$matched)                   # found by both products
  only_july     <- sum(july_g$matched & !combined_g$matched)                  # found only by July
  only_combined <- sum(!july_g$matched & combined_g$matched)                  # found only by July + February
  missed_both   <- sum(!july_g$matched & !combined_g$matched)                 # missed by both products
  change <- recall_difference(only_july, only_combined, nrow(combined_g))     # July + February minus July
  
  season_rows[[length(season_rows) + 1]] <- data.frame(                       # store this grain's results
    resolution = resolution, crowns = nrow(combined_g),
    found_by_both = found_both, found_only_july = only_july,
    found_only_july_february = only_combined, missed_by_both = missed_both,
    recall_july = mean(july_g$matched), recall_july_february = mean(combined_g$matched),
    recall_difference = change[["difference"]],                              # positive = July + February found more
    recall_difference_ci_low = change[["ci_low"]], recall_difference_ci_high = change[["ci_high"]],
    mcnemar_exact_p = mcnemar_exact(only_july, only_combined))
}
season_results <- do.call(rbind, season_rows)                                 # join the rows into one table
stopifnot(length(unique(season_results$crowns)) == 1)                         # same number of crowns at every grain
write.csv(season_results, file.path(settings$folder_evaluation, "season_mcnemar.csv"), row.names = FALSE)
print(season_results)                                                         # show the table in the console

# --- Figure S6--------------

season_group_names <- names(settings$season_groups)                           # the four group labels
season_plot_data <- do.call(rbind, lapply(seq_len(nrow(season_results)), function(i) data.frame(
  grain  = sprintf("%.1f m", season_results$resolution[i]),                   # grain label, e.g. "0.9 m"
  group  = season_group_names,                                                # the four groups
  crowns = unlist(season_results[i, c("found_by_both", "found_only_july",     # their crown counts
                                      "found_only_july_february", "missed_by_both")]))))
season_plot_data$grain <- factor(season_plot_data$grain,
                                 levels = rev(sprintf("%.1f m", season_results$resolution)))  # 0.3 m on top
season_plot_data$group <- factor(season_plot_data$group, levels = season_group_names)        # legend order
season_results$grain   <- factor(sprintf("%.1f m", season_results$resolution),
                                 levels = levels(season_plot_data$grain))                     # match the bars
season_results$label   <- sprintf("%d vs %d, p = %.2f\nΔ recall %+.3f (%+.3f to %+.3f)",     # counts compared, p-value,
                                  season_results$found_only_july,                            # and the difference with
                                  season_results$found_only_july_february,                   # its 95% interval
                                  season_results$mcnemar_exact_p, season_results$recall_difference,
                                  season_results$recall_difference_ci_low,
                                  season_results$recall_difference_ci_high)

plot_season <- ggplot(season_plot_data, aes(crowns, grain, fill = group)) +
  geom_col(width = 0.7, position = position_stack(reverse = TRUE)) +         # groups left to right in legend order
  geom_text(data = season_results, aes(x = crowns + 8, y = grain, label = label), inherit.aes = FALSE,
            hjust = 0, size = (settings$base_size - 1) / .pt, family = settings$font_family) +  # just right of each bar
  scale_fill_manual(values = settings$season_groups) +
  scale_x_continuous(limits = c(0, 760), breaks = seq(0, 400, 100), expand = c(0, 0)) +      # room for the labels
  labs(x = sprintf("Reference crowns (n = %d)", season_results$crowns[1]), y = "Spatial grain") +  # n from the data
  theme_journal(settings) +
  theme(legend.title = element_blank()) +                                    # no legend title
  guides(fill = guide_legend(nrow = 2))
save_figure(plot_season, "Figure_S6_season_mcnemar", settings$season_height_mm, settings)


writeLines(capture.output(sessionInfo()), file.path(settings$folder_figures, "session_info_mcnemar.txt"))