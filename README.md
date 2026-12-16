# Towards scalable monitoring of African baobab populations using satellite imagery and a U-Net model.


This repository contains the data and code used to reproduce the analyses, figures and tables presented in:

> Chafika Phiri, Hugh A. Graham, Sarah Venter, Dawn Cory-Toussaint, Dave Hodgson, and Andrew M. Cunliffe. (Year). *Towards scalable monitoring of African baobab populations using satellite imagery and a U-Net model*. Journal. DOI: https://doi.org/...

A permanent version of this repository is archived at [![DOI](https://zenodo.org/badge/DOI/...svg)](...)

Use of this code is licensed under [![Licence: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](...)

Contact Chafika Phiri at EMAIL: cp844@exeter.ac.uk


---

## Project overview

This study tests how well a deep-learning model (U-Net) can map individual African baobab trees (*Adansonia digitata*) from very-high-resolution satellite imagery across contrasting savanna landscapes.

We trained and evaluated the U-Net at two sites in Limpopo, South Africa: Kremetart Game Farm in the Soutpansberg and Mapungubwe National Park. The imagery is pan-sharpened 8-band WorldView-3 at 0.3 m, aggregated to 0.9, 2.7 and 8.1 m by averaging 3 × 3 blocks of pixels three times in succession. Reference crowns were digitised manually using field-validated GPS locations of baobabs in QGIS.

The analysis answers five questions:

(i) Does baobab detection vary with spatial grain? 
(ii) Does adding leaf-on imagery to leaf-off imagery improve detection? 
(iii) Does crown size influence detection at different spatial grains?  
(iv) Does detection differ between environmental settings? 
(v) Does a model trained at one site perform equally well at another?  

All models use spatial block cross-validation. For each outer fold, one fold is held out for testing, with its imagery hidden. The next fold is used for validation, and the other three for training. Accuracy is assessed at object level (precision, recall and F1-score, one-to-one matching of predicted and reference crowns)

---

## Repository contents

### Scripts

#### Image pre-processing

| Script | Description |
|---------|-------------|
| *01a_gdal_mosaicking_pansharpening.ps1* | GDAL command lines used to mosaics the scenes and pan-sharpen the multispectral bands to 0.3 m. |
| *01b_cloud_masking_co-registration.qmd* | Co-registers the February scene to the July scene (RStoolbox) and masks clouds and cloud shadows (OmniCloudMask). |


#### Main analysis: leaf-off (July) imagery, both sites

| Script | Description |
|---------|-------------|
| *01_aggregate_images.R* | resamples 0.3 m to  0.9, 2.7 and 8.1 m versions. |
| *02_prepare_reference_trees.R* | Cleans the crown polygons and negative points, defines the visited area, builds spatial blocks and assigns them to five folds. |
| *03_creating_patches.R* | Cuts 256 × 256 pixel chips at every grain. |
| *04a_Train_a_model.R* | Trains one U-Net per grain. |
| *04b_tune_threshold.R* | Chooses, for each grain, the probability threshold (0.30–0.90). |
| *05_out_of_fold_prediction.R* | Predicts the visited area so that every pixel comes from the model whose training excluded it, giving one map of unseen predictions per grain. |
| *06_evaluate.R* | Extracts predicted crowns, matches them one-to-one with reference crowns and calculates precision, recall, F1-score, overall and by fold. |
| *07_landscape_prediction.R* | Maps baobabs over each full landscape using the mean probability of the five fold models. |

#### Seasonality: Kremetart leaf-on (February) and leaf-off + leaf-on (July + February imagery)

Each script follows the July script with the same number. Its outputs carry the prefix `february_` or `feb_july_16_band_`, so the July outputs are not overwritten.

| Script | Description |
|---------|-------------|
| *01_aggregate_images_february.R* to *07_landscape_prediction_february.R* | The same seven steps for the Kremetart February (wet-season) 8-band image, using crowns digitised on the February image. |
| *01_aggregate_images_feb_july_16_band.R* to *07_landscape_prediction_feb_july_16_band.R* | The same seven steps for a 16-band stack of the Kremetart July (bands 1–8) and February (bands 9–16) images. February is placed on the July pixel grid, and July crowns and folds are used. |

#### Transfer between sites (0.9 m, July)

| Script | Description |
|---------|-------------|
| *01_prepare_transfer.R* | Defines four runs: within-site at Kremetart and at Mapungubwe, and transfer from each site to the other. |
| *02_train_transfer.R* | Trains five U-Nets per training site, on that site's chips only (same network and settings as script 04a). |
| *03_tune_threshold_transfer.R* | Chooses each training site's probability threshold on its own validation folds. |
| *04_predict_transfer.R* | Predicts each test site: out-of-fold for within-site runs, and the mean of the five models of the other site for transfer runs. |
| *05_evaluate_transfer.R* | Scores the four runs. |


#### Figures and maps 

| Script | Description |
|---------|-------------|
| *08_figure.R* | Produces the manuscript figures. |
| *09_predicted_maps.R* | Produces supplementary maps of predicted baobabs at 0.9 m for each site. |
| *10_season_mcnemar.R* | Produces supplementary figure of the Mcnemar test. |


### Data

#### land_use

| File | Description |
|------|-------------|
| *game_reserve_evaluation.gpkg* | polygon outlining the nature reserve land-use type at Kremetart. |
| *Irrigated_landscapes_evaluation.gpkg* | polygon outlining the agricultural land-use type at Kremetart. |
| *Mapungubwe_Evaluation_Site.gpkg* | polygon outlining the national park land-use type at Mapungubwe. |


#### tree_polygons

| File | Description |
|------|-------------|
| *Full_dry_Kremetart_tree_polygons_Updated_2026.gpkg* | Crown polygons digitised on the July image at Kremetart. |
| *Full_dry_mapungubwe_tree_polygons_Updated_2026.gpkg* | Crown polygons digitised on the July image at Mapungubwe. |
| *february_kremetart_tree_polygons.gpkg* | Crown polygons digitised on the February image at Kremetart. |
| *Kremetart_Negatives_Updated_2026.csv* | Negative examples (non-baobab look-alikes) at Kremetart (latitude and longitude). |
| *Mapungubwe_Negatives_October_2026.xlsx* | Negative examples (non-baobab look-alikes) at Mapungubwe (latitude and longitude). |

The image patches and trained model weights are shared on **Zenodo** (https://doi.org/10.5281/zenodo.22165002). The original satellite imagery is subject to the terms of the licence from the European Space Agency (ESA) and is therefore not included.

### Outputs

Only small tables and vectors files are included in the repository. The full outputs are shared on **Zenodo** (https://doi.org/10.5281/zenodo.22165002). Unless otherwise stated, files come from the July (leaf-off) analysis, and the February (leaf-on) and July + February analyses write the same outputs with the prefix `february_` or `feb_july_16_band_`. In the file names, `<site>` is `kremetart` or `mapungubwe` and `<resolution>` refers to the grain (0.9, 2.7 or 8.1 m), and `fold` refers to the cross-validation fold (1–5).

#### Data/reference (script 02)

| File | Description |
|------|-------------|
| *crowns.gpkg* | Cleaned crown polygons for both sites, with class, area, centre coordinates, assigned fold and a permanent crown identifier. |
| *negatives.gpkg* | Field-checked non-baobab points for both sites, each assigned to the fold of the block it falls in. |
| *blocks.gpkg* | The 1 km spatial blocks used for cross-validation, with the fold assigned to each block. |
| *visited_area.gpkg* | The surveyed ground at each site; labels are trusted, chips are centred and evaluation is carried out only within it. |
| *blocks.csv* | One row per block, giving site, row, column, grid origin and assigned fold. |
| *cv_design.csv* | Number of folds, block size, random seed and target class, read by every later script. |

#### Data/patches (script 03)

| File | Description |
|------|-------------|
| *patch_index.csv* | One row per 256 x 256 pixel chip, giving grain, site, chip type, centre, fold, file name, baobab pixel count and usable pixels in each fold. |
| *patch_design.csv* | Chip size, number of folds, seed, band names and the rule used to standardise each band. |
| *nonbaobab_tree_selection.csv* | The non-baobab tree crowns sampled within each site and fold to provide non-baobab tree chips. |

#### Data/transfer (transfer script 01)

| File | Description |
|------|-------------|
| *chips_\<site\>.csv* | The 0.9 m chips of one site, used to train that site's transfer models. |
| *band_statistics_\<site\>.csv* | Band means and standard deviations from one site's 0.9 m image only, so that no test-site values enter training. |
| *transfer_design.csv* | Number of reference baobabs and of each chip type available for training at each site. |

#### models (scripts 04a and 04b)

| File | Description |
|------|-------------|
| *model_catalogue.csv* | One row per trained U-Net (four grains x five folds), giving training and validation folds, chip counts, class weight, best epoch, best validation IoU and seed. |
| *band_statistics.csv* | Mean and standard deviation of each band at each grain, applied in the same way in training and prediction. |
| *threshold_scores.csv* | Precision, recall, F1-score and IoU on the validation folds at each candidate probability threshold (0.30 – 0.90) for each grain. |
| *probability_thresholds.csv* | The threshold chosen for each grain (highest validation IoU), with its validation scores and the IoU at 0.5 for comparison. |

#### models/transfer (transfer scripts 02 and 03)

| File | Description |
|------|-------------|
| *model_catalogue_transfer.csv* | One row per single-site U-Net (two sites x five folds), giving folds, chip counts, best epoch, best validation IoU and seed. |
| *threshold_scores_transfer.csv* | Validation scores at each candidate threshold for the models of each training site. |
| *probability_thresholds_transfer.csv* | The threshold chosen for each training site on its own validation folds, fixed before the test site is used. |

#### outputs (scripts 02 and 03)

| File | Description |
|------|-------------|
| *fold_summary.csv* | Number of baobab crowns, other tree crowns and negative points in each fold at each site. |
| *non_baobab_chips.csv* | For each site and grain, the chip width on the ground and the number of negative and background chips requested, kept and discarded after the check for baobab pixels. |

#### outputs/evaluation (script 06; season_mcnemar.csv from script 10)

| File | Description |
|------|-------------|
| *scores.csv* | Object-level precision, recall and F1-score and pixel-level IoU for each site and grain, with the standard deviation across folds and recall for crowns recorded before and after field validation. |
| *scores_by_fold.csv* | The same scores for each spatial fold, from which the standard deviations in *scores.csv* are calculated. |
| *tree_matches.csv* | One row per reference baobab and grain, recording whether it was matched to a predicted crown and when the crown was recorded. |
| *negatives_check.csv* | Number and share of negative points that fall inside a predicted baobab crown, for each site and grain. |
| *evaluation_design.csv* | The probability threshold and minimum object area applied at each grain to convert probability maps into crowns. |
| *objects_\<site\>\_\<resolution\>.gpkg* | Predicted crown polygons from the out-of-fold probability map, with the fold of each polygon. |
| *season_mcnemar.csv* | McNemar's exact test at Kremetart for each grain, comparing the crowns found with leaf-off imagery and with leaf-off + leaf-on imagery, with the change in recall and its 95% confidence interval. |

#### outputs/transfer (transfer scripts 04 and 05)

| File | Description |
|------|-------------|
| *transfer_scores.csv* | Precision, recall, F1-score, IoU and negatives mapped as baobab for the four runs (two within-site, two transfer) at 0.9 m, with the standard deviation across the test site's folds. |
| *transfer_scores_by_fold.csv* | The same scores for each fold of the test site. |
| *objects_\<training site\>\_on\_\<test site\>.gpkg* | Predicted crown polygons at the test site from the models trained at the training site. |
| *prediction_catalogue_transfer.csv* | Index of the probability maps of the four runs, giving training site, test site, run type, grain and file path. |

#### outputs/figures (scripts 08 and 09)

| File | Description |
|------|-------------|
| *figure_data_3.csv* | Precision, recall and F1-score by grain, site and image product, plotted in Figure 3. |
| *figure_data_4_crowns.csv* | One row per reference crown and grain, with crown area and whether it was detected, used for Figure 4. |
| *figure_data_4_curves.csv* | Fitted logistic curves of detection against crown area for each grain, with the area detected half of the time (A50), plotted in Figure 4. |
| *figure_data_4_f1.csv* | Moving-window F1-score against crown area for each grain, with its 95% bootstrap interval, plotted in Figure 4. |
| *figure_data_5.csv* | Scores at Kremetart for leaf-on, leaf-off and leaf-off + leaf-on imagery, plotted in Figure 5. |
| *figure_data_6.csv* | Counts and scores for each land-use setting and grain, sites pooled, plotted in Figure 6. |
| *figure_data_7.csv* | Precision, recall and F1-score of within-site, cross-site and two-site models at 0.9 m, plotted in Figure 7. |
| *figure_data_S5.csv* | Counts and scores for small, medium and large crowns at each site and grain, plotted in Figure S5. |
| *Table_detection_scores.csv* | Reference crowns, predicted polygons, true and false positives, false negatives, precision, recall and F1-score by site, image product and grain (Table S3). |
| *map_zoom_counts.csv* | Extent of the zoomed area in each map, number of baobabs predicted over the whole landscape, and true positives, false positives and false negatives inside the zoomed area. |

---

## Getting started

Clone this repository and read the project overview and repository structure before running the analysis.

Each script sets the project folder at the top with `setwd()`. Change this path to your own project folder before running it. All other paths are relative to that folder (`Data/`, `models/`, `outputs/`).

TESS Lab projects typically use [renv](https://rstudio.github.io/renv/) to record package dependencies and software versions. Where an `renv.lock` file is included, restore the project environment before running any analyses:

```r
renv::restore()
```

Training uses the `torch` package `version 0.17.0` in R 4.6.0. A GPU is strongly recommended.

## Running the analysis

Run the scripts in this order. Each script lists, in its header, the files it reads and the scripts that produce them.

1. **Pre-processing**
   - *01a_gdal_mosaicking_pansharpening.ps1*
   - *01b_cloud_masking_co-registration.qmd*
2. **Main analysis (July, leaf-off)**
   - *01_aggregate_images.R*
   - *02_prepare_reference_trees.R*
   - *03_creating_patches.R*
   - *04a_Train_a_model.R*
   - *04b_tune_threshold.R*
   - *05_out_of_fold_prediction.R*
   - *06_evaluate.R*
   - *07_landscape_prediction.R*
3. **February (leaf-on):** as for the July scripts *01* to *07*, with the suffix *_february*.
4. **July + February (leaf-off + leaf-on, 16 bands):** as for the July scripts *01* to *07*, with the suffix *_feb_july_16_band*.
5. **Transfer between sites**
   - *01_prepare_transfer.R*
   - *02_train_transfer.R*
   - *03_tune_threshold_transfer.R*
   - *04_predict_transfer.R*
   - *05_evaluate_transfer.R*
6. **Figures**
   - *08_figure.R*
   - *09_predicted_maps.R*
   - *10_season_mcnemar.R*

---

## Acknowledgements

We gratefully acknowledge financial support from Few and Far Collection within the Oppenheimer Programme in African Landscape Systems (OPALS) (https://opals-exeter.org/), which enabled this research. We sincerely thank landowners at Kremetart, Bahiti Nature Reserve, ZZ2, Francois Pauer, and South African National Parks (SANParks) for granting access and permission to conduct fieldwork. We thank Alan Nare and Tapiwa Gumbo for their support during data collection. We also thank Oscar Hountondji, Remy Vandaele, and Scott Barningham for their valuable insights during the development and implementation of the of U-Net modelling workflow.

We would also like to thank the European Space Agency (ESA) for providing the WorldView-3 satellite imagery under the Third-Party Missions Licence, granted through project proposal PP0100566 (25EUSI-0921).

