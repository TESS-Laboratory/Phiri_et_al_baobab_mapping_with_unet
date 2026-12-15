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

The image patches are shared on **Zenodo**. The original satellite imagery is subject to the terms of the licence from the European Space Agency (ESA) and is therefore not included.

---

## Getting started

Clone this repository and read the project overview and repository structure before running the analysis.

Each script sets the project folder at the top with `setwd()`. Change this path to your own project folder before running it. All other paths are relative to that folder (`Data/`, `models/`, `outputs/`).

TESS Lab projects typically use [renv](https://rstudio.github.io/renv/) to record package dependencies and software versions. Where an `renv.lock` file is included, restore the project environment before running any analyses:

```r
renv::restore()
```

Training uses the `torch` package for R. A GPU is strongly recommended.

## Running the analysis

Run the scripts in this order. Each script lists, in its header, the files it reads and the scripts that produce them.

1. **Pre-processing**
   - *01a_gdal_mosaicking_pansharpening.txt*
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
   - *08_manuscript_figures.R*
   - *09_prediction_maps.R*

---


## Acknowledgements

We gratefully acknowledge financial support from Few and Far Collection within the Oppenheimer Programme in African Landscape Systems (OPALS) (https://opals-exeter.org/), which enabled this research. We sincerely thank landowners at Kremetart, Bahiti Nature Reserve, ZZ2, Francois Pauer, and South African National Parks (SANParks) for granting access and permission to conduct fieldwork. We thank Alan Nare and Tapiwa Gumbo for their support during data collection. We also thank Oscar Hountondji, Remy Vandaele, and Scott Barningham for their valuable insights during the development and implementation of the of U-Net modelling workflow.

We would also like to thank the European Space Agency (ESA) for providing the WorldView-3 satellite imagery under the Third-Party Missions Licence, granted through project proposal PP0100566 (25EUSI-0921).

