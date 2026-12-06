# =============================================================================
# export_zenodo_data.R
# Builds the processed data package of the paper for Zenodo. The package holds
# no raw field data and no sample coordinates.
#
# Run it after the full runs of R/workflow (01-18), R/validation (01-03) and
# gee/11_distance_to_field_samples.js. Optional: put the map files of
# gee/13_zenodo_maps.js in result/zenodo_maps/ first, and they are added.
#
# Outputs
#   result/zenodo_package/            the files to upload to Zenodo, all in one
#                                     folder (Zenodo records have no subfolders)
#     README.md                       copied from R/zenodo/README_zenodo.md
#     data_dictionary.csv             description and unit of every column
#     agc_samples.csv                 one row per AGC sample (3,676 in the paper)
#     agc_test_sets.csv               test samples of every validation design,
#                                     split and iteration, with the distance to
#                                     the nearest training sample
#     agc_*.csv, proxy_stage_*.csv,   validation and distance tables of the paper
#     seagrass_*.csv, var_importance_rf_AGC.csv
#     grid_rf_best_*.csv              Random Forest settings (Table S3)
#     AGC_<region>_2017_2024*.tif     annual AGC maps (only if present)
#   result/zenodo_private_key.csv     sample_id -> gee_id and coordinates.
#                                     KEEP THIS FILE PRIVATE. Do not upload it.
#
# How the test sets are rebuilt
#   The splits use the same seeds and the same code as R/validation/02 and 03,
#   so they are the splits of the paper. The coordinates are used here only to
#   make the spatial blocks and to measure distances. At the end, the script
#   compares the distances with the result files of the validation scripts
#   (agc_block_iterations_ext.csv, agc_block_summary_ext.csv and
#   agc_design_distances_ext.csv) and prints the largest difference.
# =============================================================================

library(here)

# -----------------------------------------------------------------------------
# SETTINGS
# -----------------------------------------------------------------------------
# Units written to data_dictionary.csv. Check them before the upload.
unit_depth      <- "m (Allen Coral Atlas bathymetry)"
unit_dist_land  <- "m (Allen Coral Atlas distance to land)"

n_iter_split <- 10    # iterations of the pixel and block designs (10 in the paper)

# Columns that must never leave your computer (checked in every output file)
private_cols <- c("gee_id", "OBJECTID", "xcoord", "ycoord", "lon", "lat")
# Columns of older result files that are not part of this paper
drop_pattern <- "ch3"


# -----------------------------------------------------------------------------
# STEP 0: Data and helper functions of R/validation/02 (lines before PART A)
# -----------------------------------------------------------------------------
setup_file <- here("R", "validation", "02_agc_pixel_lolo_transfer.R")
if (!file.exists(setup_file)) stop("Setup script not found: ", setup_file)
setup_lines <- readLines(setup_file, warn = FALSE)
end_setup   <- grep("^# PART A: LOLO-CV", setup_lines)[1] - 2
if (is.na(end_setup)) stop("PART A not found in ", setup_file)
setup_lines <- setup_lines[seq_len(end_setup)]
setup_lines <- sub("^test_mode <- (TRUE|FALSE)", "test_mode <- FALSE", setup_lines)
eval(parse(text = setup_lines))

pkg_dir <- file.path(result_dir, "zenodo_package")
if (dir.exists(pkg_dir)) unlink(pkg_dir, recursive = TRUE)
dir.create(pkg_dir, recursive = TRUE)

lon_col    <- "xcoord"
lat_col    <- "ycoord"
min_survey <- 20      # as in PART F of R/validation/03
block_sizes <- c(100, 250, 500, 1000)
n_rows_setup <- nrow(agc_df)


# -----------------------------------------------------------------------------
# STEP 1: Survey year, 95% bounds and coordinates (as STEP 1 of R/validation/03)
# -----------------------------------------------------------------------------
agc_extra <- map_dfr(agc_years, function(y) {
  p <- file.path(result_dir, sprintf("dataAGC_%d.csv", y))
  if (!file.exists(p)) return(NULL)
  d <- read_csv(p, show_col_types = FALSE, guess_max = 100000) %>%
    select(any_of(c("gee_id", "AGC_low", "AGC_up", lon_col, lat_col, gse_vars))) %>%
    mutate(gee_id = as.character(gee_id),
           across(-gee_id, ~ suppressWarnings(as.numeric(.x))))
  if (!all(gse_vars %in% names(d))) return(NULL)
  for (cc in c(lon_col, lat_col)) if (!cc %in% names(d)) d[[cc]] <- NA_real_
  d$pix <- make_pix(d)
  transmute(d, gee_id, pix, year = y, AGC_low, AGC_up,
            lon = .data[[lon_col]], lat = .data[[lat_col]])
}) %>%
  distinct(gee_id, pix, .keep_all = TRUE)

agc_df <- agc_df %>% left_join(agc_extra, by = c("gee_id", "pix"))
if (any(is.na(agc_df$year))) {
  stop(sprintf("%d AGC rows without a survey year. Check gee_id and GSE columns.",
               sum(is.na(agc_df$year))))
}


# -----------------------------------------------------------------------------
# STEP 2: Proxy values of the final AGC model (in-sample, R/workflow 03-18)
# -----------------------------------------------------------------------------
proxy_cols <- c("PA_prob", morph_pred, "tSPC_pred", "tAGB_pred")

agc_proxy <- map_dfr(agc_years, function(y) {
  p  <- file.path(result_dir, sprintf("dataAGC_%d.csv", y))
  ci <- file.path(result_dir, sprintf("predicted_indexC_%d.csv", y))
  if (!file.exists(p) || !file.exists(ci)) return(NULL)
  d <- read_csv(p, show_col_types = FALSE, guess_max = 100000) %>%
    select(any_of(c("gee_id", gse_vars, proxy_cols))) %>%
    mutate(gee_id = as.character(gee_id),
           across(-gee_id, ~ suppressWarnings(as.numeric(.x))))
  if (!all(gse_vars %in% names(d))) return(NULL)
  # Some years lack proxy columns. As in the setup script, their rows are not
  # among the AGC samples, so the columns are filled with NA here.
  for (cc in proxy_cols) if (!cc %in% names(d)) d[[cc]] <- NA_real_
  d$pix <- make_pix(d)
  c_tab <- read_csv(ci, show_col_types = FALSE, guess_max = 100000) %>%
    transmute(gee_id = as.character(gee_id),
              carbon_index = suppressWarnings(as.numeric(carbon_index_pred))) %>%
    distinct(gee_id, .keep_all = TRUE)
  d %>%
    left_join(c_tab, by = "gee_id") %>%
    select(gee_id, pix, all_of(proxy_cols), carbon_index)
}) %>%
  distinct(gee_id, pix, .keep_all = TRUE)

agc_df <- agc_df %>% left_join(agc_proxy, by = c("gee_id", "pix"))
if (nrow(agc_df) != n_rows_setup) stop("Row count changed after the joins. Check duplicate gee_id.")
n_na_proxy <- sum(!complete.cases(agc_df[, c(proxy_cols, "carbon_index")]))
if (n_na_proxy > 0) stop(sprintf("%d AGC samples have a missing proxy value. Check the dataAGC and predicted_indexC files.", n_na_proxy))


# -----------------------------------------------------------------------------
# STEP 3: Anonymous sample and pixel IDs
#   sample_id: S0001 ... in the order region, year, pixel
#   pixel_id : one ID per 10 m pixel and year (samples with the same GSE values)
# -----------------------------------------------------------------------------
id_tab <- agc_df %>%
  distinct(gee_id, pix, loc, year) %>%
  arrange(loc, year, pix, gee_id) %>%
  mutate(sample_id = sprintf("S%04d", row_number()),
         pixel_id  = sprintf("P%04d", match(pix, unique(pix))))
if (nrow(id_tab) != nrow(agc_df)) stop("gee_id + pix is not unique in the AGC rows")

add_ids <- function(d) {
  d %>%
    left_join(select(id_tab, gee_id, pix, sample_id), by = c("gee_id", "pix")) %>%
    select(-gee_id, -pix)
}


# -----------------------------------------------------------------------------
# STEP 4: Helpers copied from R/validation/03 (PARTS I and J)
# -----------------------------------------------------------------------------
nn_dist <- function(test, train) {
  d <- rep(NA_real_, nrow(test))
  for (l in unique(test$loc)) {
    i_te <- which(test$loc == l)
    tr   <- train[train$loc == l, c("x_m", "y_m")]
    if (nrow(tr) == 0) next
    d[i_te] <- vapply(i_te, function(i)
      sqrt(min((tr$x_m - test$x_m[i])^2 + (tr$y_m - test$y_m[i])^2)), numeric(1))
  }
  d
}

nn_haversine <- function(lon1, lat1, lon2, lat2) {
  to_rad <- pi / 180
  la2 <- lat2 * to_rad; lo2 <- lon2 * to_rad; cl2 <- cos(la2)
  vapply(seq_along(lon1), function(i) {
    la1 <- lat1[i] * to_rad; lo1 <- lon1[i] * to_rad
    a <- sin((la2 - la1) / 2)^2 + cos(la1) * cl2 * sin((lo2 - lo1) / 2)^2
    2 * 6371000 * asin(sqrt(min(a)))
  }, numeric(1))
}

xy_df <- agc_df %>%
  filter(!is.na(lon), !is.na(lat)) %>%
  group_by(loc) %>%
  mutate(x_m = (lon - mean(lon)) * 111320 * cos(mean(lat) * pi / 180),
         y_m = (lat - mean(lat)) * 110540) %>%
  ungroup()
if (any(abs(xy_df$lon) > 180) || any(abs(xy_df$lat) > 90)) {
  stop("Coordinates are not in decimal degrees. Check lon_col and lat_col.")
}
cat(sprintf("\n%d of %d AGC samples have coordinates\n", nrow(xy_df), nrow(agc_df)))

# Distance (m) of test rows (from agc_df) to training rows; NA without coordinates
nn_planar <- function(te, tr) {
  te_xy <- select(te, gee_id, pix) %>%
    left_join(select(xy_df, gee_id, pix, loc, x_m, y_m), by = c("gee_id", "pix"))
  tr_xy <- semi_join(xy_df, select(tr, gee_id, pix), by = c("gee_id", "pix"))
  ok <- !is.na(te_xy$x_m)
  d  <- rep(NA_real_, nrow(te))
  if (any(ok)) d[ok] <- nn_dist(te_xy[ok, ], tr_xy)
  d
}
nn_great_circle <- function(te, tr) {
  tr <- filter(tr, !is.na(lon), !is.na(lat))
  ok <- !is.na(te$lon) & !is.na(te$lat)
  d  <- rep(NA_real_, nrow(te))
  if (any(ok) && nrow(tr) > 0) d[ok] <- nn_haversine(te$lon[ok], te$lat[ok], tr$lon, tr$lat)
  d
}

test_rows <- function(design, iteration, test_unit, training_set, te, dist) {
  tibble(design = design, iteration = iteration, test_unit = test_unit,
         training_set = training_set, gee_id = te$gee_id, pix = te$pix,
         nn_dist_m = round(dist, 1))
}


# -----------------------------------------------------------------------------
# STEP 5: Test sets of every design
# -----------------------------------------------------------------------------
ts <- list()

# 5a. Pixel hold-out (PART D of 02; seeds as in PART D)
for (it in seq_len(n_iter_split)) {
  it_seed  <- seed_base + 9000 + 100 * it
  test_pix <- draw_test_pix_sorted(agc_df, it_seed)
  te <- filter(agc_df,   pix %in% test_pix)
  tr <- filter(agc_df, !(pix %in% test_pix))
  ts[[length(ts) + 1]] <- test_rows("Pixel hold-out", it, NA_character_,
                                    "All other samples", te, nn_planar(te, tr))
}
cat("Pixel hold-out test sets ready\n")

# 5b. Spatial blocks (PART I of 03; seeds and block keys as in PART I)
for (b in block_sizes) {
  for (it in seq_len(n_iter_split)) {
    s <- seed_base + 50000 + b + it
    d <- xy_df %>% mutate(block = paste(loc, floor(x_m / b), floor(y_m / b), sep = "_"))
    set.seed(s)
    test_blocks <- d %>%
      distinct(loc, block) %>% arrange(loc, block) %>%
      group_by(loc) %>%
      filter(block %in% sample(block, max(1, round(test_frac * n())))) %>%
      pull(block)
    te <- filter(d,   block %in% test_blocks)
    tr <- filter(d, !(block %in% test_blocks))
    ts[[length(ts) + 1]] <- test_rows(sprintf("Spatial blocks %d m", b), it, NA_character_,
                                      "All samples outside the test blocks", te, nn_dist(te, tr))
  }
}
cat("Spatial block test sets ready\n")

# 5c. New survey of the same region (PART F of 03; distances as in PART J)
survey_tab <- agc_df %>% count(loc, year, name = "n")
multi_loc  <- survey_tab %>% filter(n >= min_survey) %>% count(loc) %>%
  filter(n >= 2) %>% pull(loc)
surveys <- survey_tab %>% filter(loc %in% multi_loc, n >= min_survey) %>% arrange(loc, year)
for (si in seq_len(nrow(surveys))) {
  r <- surveys$loc[si]; yb <- surveys$year[si]
  te <- filter(agc_df, loc == r, year == yb)
  tr <- filter(agc_df, loc == r, year != yb)
  ts[[length(ts) + 1]] <- test_rows("New survey", NA_integer_, sprintf("%s %d", r, yb),
                                    "Other surveys, same region", te, nn_great_circle(te, tr))
}

# 5d. Unseen region (LOLO-CV, PART A of 02)
for (l in valid_locs) {
  te <- filter(agc_df, loc == l)
  tr <- filter(agc_df, loc != l)
  ts[[length(ts) + 1]] <- test_rows("Unseen region (LOLO-CV)", NA_integer_, l,
                                    "Other regions", te, nn_great_circle(te, tr))
}

# 5e. Single-region transfer (PART B of 02): test region <- source region
for (src in valid_locs) {
  for (tst in setdiff(valid_locs, src)) {
    te <- filter(agc_df, loc == tst)
    tr <- filter(agc_df, loc == src)
    ts[[length(ts) + 1]] <- test_rows("Single-region transfer", NA_integer_, tst,
                                      paste("Source region:", src), te, nn_great_circle(te, tr))
  }
}
cat("Survey, LOLO-CV and transfer test sets ready\n")

test_sets <- bind_rows(ts)


# -----------------------------------------------------------------------------
# STEP 6: Check the distances against the result files of the paper
# -----------------------------------------------------------------------------
check_rows <- list()

blk_it_path <- file.path(result_dir, "agc_block_iterations_ext.csv")
if (file.exists(blk_it_path)) {
  ref <- read_csv(blk_it_path, show_col_types = FALSE) %>%
    filter(Scope == "All regions", Model == "GSE bands only") %>%
    transmute(design = sprintf("Spatial blocks %d m", Block_m), iteration = Iteration,
              ref_m = median_nn_m)
  new <- test_sets %>% filter(grepl("^Spatial blocks", design)) %>%
    group_by(design, iteration) %>% summarise(new_m = median(nn_dist_m, na.rm = TRUE), .groups = "drop")
  check_rows$blocks <- inner_join(ref, new, by = c("design", "iteration"))
}

blk_sum_path <- file.path(result_dir, "agc_block_summary_ext.csv")
if (file.exists(blk_sum_path)) {
  ref <- read_csv(blk_sum_path, show_col_types = FALSE) %>%
    filter(Block_m == 10, Scope == "All regions", Model == "GSE bands only") %>%
    transmute(design = "Pixel hold-out", ref_m = median_nn_m)
  new <- test_sets %>% filter(design == "Pixel hold-out") %>%
    group_by(iteration) %>% summarise(m = median(nn_dist_m, na.rm = TRUE), .groups = "drop") %>%
    summarise(new_m = mean(m)) %>% mutate(design = "Pixel hold-out")
  check_rows$pixel <- inner_join(ref, new, by = "design")
}

dist_path <- file.path(result_dir, "agc_design_distances_ext.csv")
if (file.exists(dist_path)) {
  ref <- read_csv(dist_path, show_col_types = FALSE) %>%
    mutate(design = recode(Design, "Survey transfer" = "New survey",
                           "Unseen regions (LOLO-CV)" = "Unseen region (LOLO-CV)"),
           training_set = case_when(design == "Single-region transfer" ~ paste("Source region:", Source),
                                    design == "New survey" ~ "Other surveys, same region",
                                    TRUE ~ "Other regions")) %>%
    transmute(design, test_unit = Test, training_set, ref_m = median_nn_m)
  new <- test_sets %>%
    filter(design %in% c("New survey", "Unseen region (LOLO-CV)", "Single-region transfer")) %>%
    group_by(design, test_unit, training_set) %>%
    summarise(new_m = median(nn_dist_m, na.rm = TRUE), .groups = "drop")
  check_rows$other <- inner_join(ref, new, by = c("design", "test_unit", "training_set"))
}

check_tab <- bind_rows(check_rows) %>% mutate(diff_m = abs(new_m - ref_m))
if (nrow(check_tab) == 0) {
  warning("No result files found to check the distances against")
} else {
  cat("\nCheck of test-to-training distances against the paper's result files\n")
  print(check_tab %>% group_by(design) %>%
          summarise(n_compared = n(), max_diff_m = max(diff_m), .groups = "drop"), n = Inf)
  if (max(check_tab$diff_m) > 1) {
    warning("Some distances differ by more than 1 m from the result files. ",
            "Check that the validation scripts were run with the same data.")
  } else {
    cat("All distances match the result files (within 1 m, as the export rounds to 0.1 m)\n")
  }
}


# -----------------------------------------------------------------------------
# STEP 7: Write the sample table and the test sets
# -----------------------------------------------------------------------------
samples_out <- agc_df %>%
  left_join(select(id_tab, gee_id, pix, sample_id, pixel_id), by = c("gee_id", "pix")) %>%
  arrange(sample_id) %>%
  select(sample_id, pixel_id, loc, year, AGC_pred, AGC_low, AGC_up,
         all_of(env_vars), all_of(gse_vars), all_of(proxy_cols), carbon_index)

write_csv(samples_out, file.path(pkg_dir, "agc_samples.csv"), na = "")

test_out <- test_sets %>%
  add_ids() %>%
  select(design, iteration, test_unit, training_set, sample_id, nn_dist_m)
write_csv(test_out, file.path(pkg_dir, "agc_test_sets.csv"), na = "")

cat(sprintf("\nagc_samples.csv: %d samples\n", nrow(samples_out)))
print(count(samples_out, loc, year), n = Inf)
cat(sprintf("agc_test_sets.csv: %d rows\n", nrow(test_out)))
print(count(test_out, design), n = Inf)


# -----------------------------------------------------------------------------
# STEP 8: Validation results, model settings and maps
# -----------------------------------------------------------------------------
copy_table <- function(file) {
  src <- file.path(result_dir, file)
  if (!file.exists(src)) {
    cat(sprintf("   not found, skipped: %s\n", file))
    return(invisible(FALSE))
  }
  d <- read_csv(src, show_col_types = FALSE, guess_max = 100000)
  drop <- names(d)[names(d) %in% private_cols | grepl(drop_pattern, names(d), ignore.case = TRUE)]
  if (length(drop) > 0) {
    cat(sprintf("   %s: columns removed: %s\n", file, paste(drop, collapse = ", ")))
    d <- select(d, -all_of(drop))
  }
  write_csv(d, file.path(pkg_dir, file), na = "")
  invisible(TRUE)
}

validation_files <- c(
  # R/validation/01
  "agc_pixel_sharing_fullPipeline.csv",
  "proxy_stage_MC_iterations_fullPipeline.csv", "proxy_stage_MC_summary_fullPipeline.csv",
  # R/validation/02
  "agc_nestedMC_iterations_pointTarget.csv", "agc_nestedMC_summary_pointTarget.csv",
  "agc_lolocv_pointTarget.csv", "agc_lolocv_table_pointTarget.csv",
  "agc_cross_site_pointTarget.csv", "agc_cross_site_matrix_pointTarget.csv",
  "proxy_stage_MC_iterations_pointTarget.csv", "proxy_stage_MC_summary_pointTarget.csv",
  # R/validation/03
  "agc_survey_transfer_ext.csv", "agc_error_floor_ext.csv",
  "agc_proxy_sensitivity_iterations_ext.csv", "agc_proxy_sensitivity_summary_ext.csv",
  "agc_block_iterations_ext.csv", "agc_block_summary_ext.csv",
  "agc_design_distances_ext.csv",
  "agc_block_proxy_iterations_ext.csv", "agc_block_proxy_summary_ext.csv",
  "agc_crossfit_iterations_ext.csv", "agc_crossfit_summary_ext.csv",
  "agc_crossfit_paired_ext.csv", "agc_crossfit_proxy_r2_ext.csv",
  # R/workflow/18 and gee/11
  "var_importance_rf_AGC.csv",
  "seagrass_area_by_distance_class.csv", "seagrass_distance_percentiles.csv"
)
cat("\nValidation results:\n")
invisible(lapply(validation_files, copy_table))

cat("Model settings:\n")
invisible(lapply(paste0("grid_rf_best_", c("PA", "MORPH3", "PCT", "CINDEX", "AGB", "AGC"), ".csv"),
                 copy_table))

map_src <- list.files(file.path(result_dir, "zenodo_maps"), pattern = "\\.tif$", full.names = TRUE)
if (length(map_src) > 0) {
  file.copy(map_src, pkg_dir, overwrite = TRUE)
  cat(sprintf("Maps: %d GeoTIFF files copied\n", length(map_src)))
} else {
  cat("Maps: none found in result/zenodo_maps/ (run gee/13_zenodo_maps.js first)\n")
}


# -----------------------------------------------------------------------------
# STEP 9: Data dictionary and README
# -----------------------------------------------------------------------------
dict <- bind_rows(
  tibble(file = "agc_samples.csv",
         column = c("sample_id", "pixel_id", "loc", "year",
                    "AGC_pred", "AGC_low", "AGC_up", "depth", "distToLand"),
         description = c(
           "Anonymous sample ID",
           "Anonymous ID of the 10 m pixel and year. Samples with the same pixel_id have the same GSE values and always stay on the same side of a split",
           "Study region",
           "Survey year; the GSE bands are from this year",
           "Field point estimate of above-ground carbon, the response of all AGC models",
           "Lower bound of the 95% interval of the field AGC estimate",
           "Upper bound of the 95% interval of the field AGC estimate",
           "Water depth at the sample",
           "Distance to land at the sample"),
         unit = c("", "", "", "", "gC m-2", "gC m-2", "gC m-2", unit_depth, unit_dist_land)),
  tibble(file = "agc_samples.csv", column = gse_vars,
         description = paste0("Google Satellite Embedding V1 (annual), band ", sub("GSE_", "", gse_vars),
                              ", at the sample pixel in the survey year"),
         unit = "unitless"),
  tibble(file = "agc_samples.csv",
         column = c("PA_prob", morph_pred, "tSPC_pred", "tAGB_pred", "carbon_index"),
         description = c(
           "Predicted probability of seagrass presence",
           paste0("Predicted probability of the leaf morphology class '", morph_classes, "'"),
           "Predicted percent cover",
           "Predicted above-ground biomass",
           "Predicted species-weighted carbon index")
           %>% paste("(proxy layer; in-sample value of the final model, used as a predictor of the final AGC model. In the leak-free validation, these values are predicted again in every split)"),
         unit = c("0-1", rep("0-1", length(morph_pred)), "%", "gDW m-2", "0-1")),
  tibble(file = "agc_test_sets.csv",
         column = c("design", "iteration", "test_unit", "training_set", "sample_id", "nn_dist_m"),
         description = c(
           "Validation design: Pixel hold-out, Spatial blocks (100, 250, 500 or 1000 m), New survey, Unseen region (LOLO-CV) or Single-region transfer",
           "Iteration of the pixel and block designs (1-10); empty for the other designs",
           "Held-out survey (region and year) or held-out region; empty for the pixel and block designs",
           "Samples used for training in this split. In the pixel and block designs, all samples that are not in the test set",
           "Anonymous sample ID of a test sample (see agc_samples.csv)",
           "Distance from the test sample to the nearest training sample, within the same region for the pixel and block designs"),
         unit = c("", "", "", "", "", "m"))
)
write_csv(dict, file.path(pkg_dir, "data_dictionary.csv"))

readme_src <- here("R", "zenodo", "README_zenodo.md")
if (file.exists(readme_src)) {
  file.copy(readme_src, file.path(pkg_dir, "README.md"), overwrite = TRUE)
} else {
  warning("README_zenodo.md not found; add a README by hand")
}


# -----------------------------------------------------------------------------
# STEP 10: Private key (stays on your computer) and final check
# -----------------------------------------------------------------------------
key_out <- id_tab %>%
  left_join(select(agc_df, gee_id, pix, lon, lat), by = c("gee_id", "pix")) %>%
  select(sample_id, pixel_id, gee_id, loc, year, lon, lat)
write_csv(key_out, file.path(result_dir, "zenodo_private_key.csv"))

pkg_csv <- list.files(pkg_dir, pattern = "\\.csv$", full.names = TRUE)
leaks <- unlist(lapply(pkg_csv, function(f) {
  h <- names(read_csv(f, n_max = 0, show_col_types = FALSE))
  bad <- h[h %in% private_cols | grepl(drop_pattern, h, ignore.case = TRUE)]
  if (length(bad) > 0) paste0(basename(f), ": ", paste(bad, collapse = ", "))
}))
if (length(leaks) > 0) stop("Private columns found in the package: ", paste(leaks, collapse = "; "))

cat("\n=====================================================\n")
cat(" Zenodo package ready: ", pkg_dir, "\n", sep = "")
cat(" No private columns found in the package files.\n")
cat(" Keep result/zenodo_private_key.csv on your computer. Do not upload it.\n")
cat("=====================================================\n")
pkg_files <- list.files(pkg_dir, full.names = TRUE)
print(tibble(file = basename(pkg_files), size_kb = round(file.size(pkg_files) / 1024)), n = Inf)
cat(sprintf("%d files (Zenodo allows up to 100 files per record)\n", length(pkg_files)))
