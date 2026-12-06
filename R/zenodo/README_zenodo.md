# Processed data: seagrass above-ground carbon from satellite embeddings, Indonesia

Processed data for the paper:

Hafizt, M., Salsabila, H.N., Lyons, M., Adi, N.S., Wicaksono, P., Hernawan, U.E.,
Phinn, S., McMahon, K., & Roelfsema, C. **A proxy-based workflow for seagrass
above-ground carbon from satellite embeddings: accuracy declines with distance
from field data.** (Citation details will be added after publication.)

Code: https://github.com/Emha89/seagrass-agc-proxy-indonesia

## Content

| File | Content |
|---|---|
| `agc_samples.csv` | One row per above-ground carbon (AGC) sample (3,676 samples, six regions, survey years 2018 to 2023): field AGC estimate with its 95% interval, water depth, distance to land, the 64 bands of the Google Satellite Embeddings (GSE) and the proxy values of the final model |
| `agc_test_sets.csv` | Test samples of every validation design, split and iteration, with the distance from each test sample to the nearest training sample |
| `data_dictionary.csv` | Description and unit of every column of the two files above |
| Validation results (see the next table) | Accuracy of every split and iteration, and the summary tables of the paper |
| `grid_rf_best_*.csv` | Random Forest settings of each model (Table S3 of the paper) |
| `AGC_<region>_2017_2024*.tif` | Annual AGC maps (2017 to 2024) and distance classes for the six regions. Google Earth Engine splits large regions into tiles (`AGC_<region>_2017_2024-<row>-<column>.tif`). The tiles of one region share one grid and can be merged |

The column names follow the code, so the files can be read by the scripts in
the code repository.

### Validation results and the paper

| File | Paper |
|---|---|
| `agc_nestedMC_iterations_pointTarget.csv`, `agc_nestedMC_summary_pointTarget.csv` | Table 3 (pixel hold-out), Table S6 |
| `agc_block_iterations_ext.csv`, `agc_block_summary_ext.csv` | Figure 4, Table S8 (spatial blocks, GSE-only) |
| `agc_block_proxy_iterations_ext.csv`, `agc_block_proxy_summary_ext.csv` | Table 3 (250 m blocks, proxy workflow) |
| `agc_survey_transfer_ext.csv` | Table 3 (new survey), Table S9 |
| `agc_lolocv_pointTarget.csv`, `agc_lolocv_table_pointTarget.csv` | Table 3 (unseen region), Table S9 |
| `agc_cross_site_pointTarget.csv`, `agc_cross_site_matrix_pointTarget.csv` | Table 3 (single-region transfer), Table S10 |
| `agc_design_distances_ext.csv` | Figure 4, Table S9 (distances of the survey, region and transfer designs) |
| `agc_crossfit_*_ext.csv` | Table 3, Table S7, Figure S3b (cross-fitted proxies) |
| `agc_proxy_sensitivity_*_ext.csv` | Table S4 (proxy models trained on all samples) |
| `agc_pixel_sharing_fullPipeline.csv` | Table S5 |
| `proxy_stage_MC_*.csv` | Table S1 (accuracy of the proxy models) |
| `agc_error_floor_ext.csv` | Table S12 |
| `var_importance_rf_AGC.csv` | Figure S3a |
| `seagrass_area_by_distance_class.csv`, `seagrass_distance_percentiles.csv` | Figure 5, Table S11 |

## Samples

Each sample is a 10 m pixel in one survey year. Samples with the same
`pixel_id` have the same GSE values, and they always stay on the same side of
a split. The response of all AGC models is `AGC_pred`, the field point
estimate (gC m-2). The proxy values (`PA_prob`, `P_*`, `tSPC_pred`,
`tAGB_pred` and `carbon_index`) are the in-sample predictions of the final
proxy models. They are the predictors of the final AGC model. In the leak-free
validation of the paper, these values were predicted again in every split by
proxy models refitted without the test samples.

## Validation designs

`agc_test_sets.csv` lists the test samples of each design. The splits were
made with the seeds of the validation code, so they are the splits of the
paper.

| `design` | Test set | Training set |
|---|---|---|
| Pixel hold-out | 30% of the pixels of each region, 10 iterations | All other samples |
| Spatial blocks 100, 250, 500 and 1000 m | 30% of the blocks of each region, 10 iterations per block size | All samples outside the test blocks |
| New survey | All samples of one region and survey year (regions with at least two surveys of 20 or more samples) | Other surveys of the same region |
| Unseen region (LOLO-CV) | All samples of one region | The other five regions |
| Single-region transfer | All samples of one region | One other region (30 pairs) |

`nn_dist_m` is the distance from a test sample to the nearest training sample.
In the pixel and block designs, it is measured within the same region.

## Maps

Each map file or tile has nine bands at 10 m (UTM zone of the region, no data
= -9999):

- `AGC_2017` to `AGC_2024`: AGC (gC m-2) predicted by the proxy workflow, refitted
  in Google Earth Engine with the settings of the paper
- `dist_class`: distance from the pixel to the nearest AGC sample of any survey
  year. 1 = up to 1 km, 2 = 1 to 2 km, 3 = 2 to 5 km, 4 = more than 5 km

The maps cover the seagrass extent of the paper (presence probability of at
least 0.8 in any year from 2017 to 2024). In the paper, the efficiency of the
GSE-only model (MEC) fell from 0.41 at a median distance of 6 m from the
training samples to 0.11 at 663 m. Accuracy beyond 1 km was not tested within
a survey, and it was below zero for new surveys and unseen regions. Use the
`dist_class` band to read the AGC values with this in mind.

## Example: refit the GSE-only model for one split

```r
library(readr); library(dplyr); library(randomForest)
s  <- read_csv("agc_samples.csv")
ts <- read_csv("agc_test_sets.csv")
test_ids <- ts %>% filter(design == "Pixel hold-out", iteration == 1) %>% pull(sample_id)
train <- filter(s, !(sample_id %in% test_ids))
test  <- filter(s,   sample_id %in% test_ids)
x <- c(paste0("GSE_A", sprintf("%02d", 0:63)), "depth", "distToLand")
set.seed(9162)
m <- randomForest(x = as.data.frame(train[, x]), y = train$AGC_pred,
                  ntree = 900, mtry = 5, nodesize = 9,
                  sampsize = floor(0.6 * nrow(train)), replace = FALSE)
pred <- predict(m, as.data.frame(test[, x]))
1 - sum((test$AGC_pred - pred)^2) / sum((test$AGC_pred - mean(test$AGC_pred))^2)  # MEC
```

The MEC should be close to the value of iteration 1 in
`agc_nestedMC_iterations_pointTarget.csv` (model "GSE bands
only", scope "All regions"). Small differences come from the row order.

## Not included

The raw field data, the sample coordinates and the training data of the proxy
models (presence, leaf morphology, percent cover, carbon index and
above-ground biomass) are not included. The field data are owned by several
Indonesian government institutions, and their data governance rules do not
allow public redistribution. They are available from the corresponding author
on reasonable request and with permission from the data custodians. Without
the proxy training data, the proxy models cannot be refitted from this
package. The GSE-only model and the mean-value baseline can be refitted in
every split.

The GSE are openly available in the Google Earth Engine Data Catalog
(`GOOGLE/SATELLITE_EMBEDDING/V1/ANNUAL`).

## License

Creative Commons Attribution 4.0 International (CC BY 4.0).

## Contact

Muhammad Hafizt, School of the Environment, The University of Queensland,
Brisbane, Australia, and National Research and Innovation Agency of Indonesia
(BRIN). m.hafizt@uq.edu.au
