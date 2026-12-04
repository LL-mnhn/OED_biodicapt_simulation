# This script:
#   - Analyses the results of the different runs

##### Libraries ##### ---------------------------------------------------------
library(cli)
library(terra)
library(readr)
library(dplyr)
library(purrr)
library(tidyr)
library(ggh4x)
library(ggplot2)

suppressPackageStartupMessages(source(here::here(file.path("R", "utils_data.R"))))
suppressPackageStartupMessages(source(here::here(file.path("R", "utils_simul.R"))))
suppressPackageStartupMessages(source(here::here(file.path("R", "utils_model.R"))))
suppressPackageStartupMessages(source(here::here(file.path("R", "utils_figures.R"))))
suppressPackageStartupMessages(source(here::here(file.path("R", "utils_analysis.R"))))


##### Parameters ##### --------------------------------------------------------
source(here::here(file.path("data","config","config.R"))) # Global parameters
set.seed(42) # reproducibility 

if (authorise_overwrite(ANALYSES_PATH)) {
    unlink(ANALYSES_PATH, recursive = TRUE)
    dir.create(ANALYSES_PATH)
} else {
    if (file.exists(file.path(ANALYSES_PATH, "all_scores.csv"))) {
        cli_alert_warning("Auto-authorisation: re-using existing 'all_scores.csv'.")
    } else {
        stop("User refused to overwrite previous analyses of model's runs.")
    }
    
}

EFFECTS <- readRDS(file.path(RESULTS_PATH, "effects.rds"))
REFERENCE_EFFECTS <- EFFECTS[1][[1]]
ORDER_STRATS <- c(
    "none", "random-sampling", "by-region", "gap-filling", "max-uncertainty", 
    "ds-optimality", "i-optimality")

# FIX Random effect (we are not interested in its effect on predictions)
R_EFFECT_PLOT <- "site"
REFERENCE_EFFECTS$R_EFFECTS <-  R_EFFECT_PLOT

# Plot parameters
SUBSETS_PLOT <- c(
    "full_biodicapt", "selection_training", 
    "full_biodicapt_and_eni500", "full_stoc")

##### Local functions ##### ---------------------------------------------------
# Turns a list of named vectors (one value per species) into a long tibble
# and attaches the parameters of the current run and the subset name.
format_scores <- function(raw_scores, local_parameters, subset_name) {
    scores <- raw_scores |>
        lapply(function(x) tibble(sp = names(x), score = unname(x))) |>
        bind_rows(.id = "name")
    for (p in 1:length(local_parameters)) {
        scores[names(local_parameters)[p]] <- local_parameters[[names(local_parameters)[p]]]
    }
    scores["subset"] <- subset_name
    return(scores)
}

fetch_all_scores <- function() {
    cli_alert_info("Loading scores...")

    # load datasets
    datasets <- unwrap_simulations(readRDS(
        file.path(RESULTS_PATH, "datasets.rds")))
    all_scores <- tibble()
    run_paths <- list.dirs(RESULTS_PATH)[-1]

    # initialise reference model import
    ref_cache <- list(path = NULL, chains = NULL)

    for (i in 1:length(run_paths)) {
        cli_alert_info("[Treating run {i}/{length(run_paths)}]")
        # load parameters / re_trained model / new pool IDs
        local_parameters <- readRDS(
            file.path(run_paths[i], "local_parameters.rds"))
        chains <- readRDS(file.path(run_paths[i], "chains.rds"))
        id_new_samples <- readRDS(file.path(run_paths[i], "ID_new_samples.rds"))
        
        # 1-based modulo to find actual k parameter
        local_k <- ((local_parameters$k - 1) %% K_MULTIPLY) + 1

        # Make train + test_local + test_stoc datasets
        k_dataset <- datasets[[local_k]]

        # verify datasets before storing them
        if (!all(startsWith(k_dataset$train$row_id, "id_biodicapt_"))) {
            stop("Training dataset contains non-biodicapt IDs.")
        }
        if (!all(startsWith(id_new_samples, "id_eni500_"))) {
            stop("New samples IDs contains non-500ENI IDs.")
        }
        if (!all(startsWith(k_dataset$new_pool$row_id, "id_eni500_"))) {
            stop("New pool contains non-500ENI IDs.")
        }

        new_pool_set <- k_dataset$new_pool[
            k_dataset$new_pool$row_id %in% id_new_samples, ]

        local_datasets <- list(
            full_biodicapt = k_dataset$train,
            selection_training = vect(list(k_dataset$train, new_pool_set)),
            full_biodicapt_and_eni500 = vect(list(k_dataset$train, k_dataset$new_pool)),
            full_stoc = k_dataset$test
        )

        ref_chains <- NULL # reset reference model
        ref_info <- NULL # reset information of reference model
        # if needed (aka new samples added) load reference model
        if (local_parameters$NEW_SAMPLE_SIZES > 0) {
            # Update random effects in reference model
            ref_params <- modifyList(
                REFERENCE_EFFECTS,
                list(R_EFFECTS = local_parameters$R_EFFECTS))
            ref_path <- file.path(
                make_run_path(
                    folder = RESULTS_PATH, 
                    params = ref_params, 
                    k_fold = local_k),
                "chains.rds")
            if (!identical(ref_cache$path, ref_path)) {
                ref_cache$chains <- readRDS(ref_path)
                ref_cache$path <- ref_path
            }
            ref_chains <- ref_cache$chains

            # Get information of the reference model on the selected new sites
            # (same X scaling as the realised metrics, so they are comparable)
            selected_df <- drop_na(as.data.frame(new_pool_set)[c(X_VARIABLES)])
            ref_info <- get_hmsc_information(
                hM = ref_chains, 
                newdata = selected_df, 
                x_cols = X_VARIABLES,
                scaling_data = as.data.frame(k_dataset$train))
        }        

        # Ratio of posterior SDs (retrained / reference), same X scaling
        ratio_scores <- NULL
        if (!is.null(ref_chains)) {
            ratio_scores <- get_beta_sd_ratio(
                hM_new = chains,
                hM_ref = ref_chains,
                x_cols = X_VARIABLES,
                actionable = ACTIONABLE_VARIABLES,
                scaling_data = as.data.frame(k_dataset$train))
        }

        for (j in 1:length(local_datasets)) {
            cli_alert_info("    - computing scores on dataset {j}/{length(local_datasets)} ...")

            if (nrow(local_datasets[[j]]) == 0) {
                next
            }

            if (nrow(local_datasets[[j]]) > 500) {
                k_set <- local_datasets[[j]] |> slice_sample(n = 500)
            } else {
                k_set <- local_datasets[[j]]
            }

            # Base metrics (RMSE, AUC, Tjur2, SD) and parameter-based metrics
            # (BetaSD, BetaSD_actionable, Ds, I).
            scores <- evaluate_hmsc_performances(
                hM = chains, data_set = k_set, 
                x_cols = X_VARIABLES, sp_cols = NAME_SP_SIMUL,
                actionable = ACTIONABLE_VARIABLES,
                scaling_data = as.data.frame(k_dataset$train))  
            scores_formatted <- format_scores(
                scores, local_parameters, names(local_datasets)[j])
            all_scores <- rbind(all_scores, scores_formatted)
            
            if (length(unique(scores_formatted$sp)) != 40) {
                print(unique(scores_formatted$sp))
                stop(paste("stopped at", i, j))
            }

            if (!is.null(ratio_scores)) {
                all_scores <- rbind(
                    all_scores,
                    format_scores(
                        ratio_scores, local_parameters, names(local_datasets)[j]))
            }
            
            # Expected (approximated) Ds and I from the reference model
            if (!is.null(ref_info)) {
                expected_scores <- get_expected_design_metrics(
                    info = ref_info,
                    actionable = ACTIONABLE_VARIABLES,
                    target = as.data.frame(k_set) |> 
                                drop_na() |> 
                                select(all_of(X_VARIABLES))
                    )
                all_scores <- rbind(
                    all_scores,
                    format_scores(
                        expected_scores, 
                        local_parameters, 
                        names(local_datasets)[j]))
            }            
        } 
    }
    cli_alert_success("Scores loaded in data.frame!\n\n")
    return(all_scores)
}

fetch_all_new_samples_id <- function() {
    run_paths <- list.dirs(RESULTS_PATH)[-1]
    all_new_samples_df <- data.frame(
        sample_id = character(),
        r_effect = character(),
        new_samples_size = numeric(),
        strategies = character(),
        k_folds = integer()
    )

    for (i in 1:length(run_paths)) {
        # load parameters 
        local_parameters <- readRDS(
            file.path(run_paths[i], "local_parameters.rds"))
        
        if (local_parameters$NEW_SAMPLE_SIZES == 0) {
            next
        }
        
        # load model chains
        new_samples <- readRDS(file.path(run_paths[i], "ID_new_samples.rds"))
        new_samples_df <- data.frame(
            sample_id = new_samples,
            r_effect = local_parameters$R_EFFECTS,
            new_samples_size = local_parameters$NEW_SAMPLE_SIZES,
            strategies = local_parameters$STRATEGIES,
            k_folds = local_parameters$k
        )

        # add to dataframe
        all_new_samples_df <- rbind(all_new_samples_df, new_samples_df)
    }

    return(all_new_samples_df)
}

show_map_selected_new_pool <- function(
    complete_new_pool, keep_strats = NULL, keep_sizes = NULL, save_to = NULL) {
    # new pool of points
    available_points <- ggplot_categorical_df_on_background_map(
            background_map = ggplot_get_france_base_map(), 
            df = as.data.frame(complete_new_pool), 
            lon_c = "lon",
            lat_c = "lat",
            col = "black", shape = 20, size = 1)
    available_points <- available_points + 
        labs(caption = paste0(
                "Red squares: training points (biodicapt); ",
                "Black circles: new points available (500 ENI)."))
    
    # fetch points that were selected from new_pool during each run
    selected_new_df <- fetch_all_new_samples_id()

    # add lon and lat info
    selected_new_df <- selected_new_df |>
    inner_join(
        as.data.frame(complete_new_pool)[c("lon", "lat", "row_id")], 
        by = c("sample_id" = "row_id"))
    
    # Order each category
    selected_new_df <- selected_new_df |>
        mutate(strategies = factor(strategies, levels = ORDER_STRATS))

    # Frequency across k_folds
    new_samples_freq <- selected_new_df |>
        group_by(strategies, r_effect, new_samples_size, sample_id, lon, lat) |>
        summarise(n_folds = n_distinct(k_folds), .groups = "drop")

    if (!is.null(keep_strats)) {
        new_samples_freq <- new_samples_freq |> 
            filter(strategies %in% keep_strats)
    }

    if (!is.null(keep_sizes)) {
        new_samples_freq <- new_samples_freq |> 
            filter(new_samples_size %in% keep_sizes)
    }


    plot_grid <- ggplot_quantitative_df_on_background_map(
        background_map = available_points,
        df = new_samples_freq |> filter(
            r_effect == R_EFFECT_PLOT),
        lon_c = "lon", lat_c = "lat",
        column = "n_folds", unit = "# of selections",
        facet_formula = new_samples_size ~ strategies
    )
    print(plot_grid)
    if (!is.null(save_to)) {
        standardised_ggplot_save(plot_grid, save_to)
    }
}

get_original_datasets <- function() {
    # load observation locations
    all_datasets <- vector("list", K_FOLDS)
    for (k in 1:K_FOLDS) {
        # initialise locations (useless columns will be removed)
        biodicapt_vec <- fix_names(vect(BIODICAPT_OBS_FULL))
        eni500_vec <- fix_names(vect(ENI500_OBS_FULL))
        stoc_vec <- fix_names(vect(STOC_OBS_FULL))
        
        # clean columns
        all_datasets[[k]]$train <- biodicapt_vec |>
            select(all_of(c(X_VARIABLES, "lon", "lat"))) |>
            mutate(row_id = paste0("id_biodicapt_", 1:nrow(biodicapt_vec)))
        all_datasets[[k]]$new_pool <- eni500_vec |>
            select(all_of(c(X_VARIABLES, "region", "lon", "lat"))) |>
            mutate(row_id = paste0("id_eni500_", 1:nrow(eni500_vec)))
        all_datasets[[k]]$test <- stoc_vec |>
            select(all_of(c(X_VARIABLES, "lon", "lat"))) |>
            mutate(row_id = paste0("id_stoc_", 1:nrow(stoc_vec)))

        if( (sum(is.na(as.data.frame(all_datasets[[k]]$train))) + 
            sum(is.na(as.data.frame(all_datasets[[k]]$new_pool))) + 
            sum(is.na(as.data.frame(all_datasets[[k]]$test)))) > 0) {
            stop(paste0("[Stopping process]: NAs detected in observations."))
        }
    }

    return(all_datasets)
}

get_features_per_dataset <- function(transformed = TRUE) {
    if (transformed) {
        datasets <- unwrap_simulations(
            readRDS(file = file.path(RESULTS_PATH, "datasets.rds")))
    } else {
        datasets <- get_original_datasets()
    }

    # Get selected points for each strategy
    points_selected <- fetch_all_new_samples_id()
    points_new_pool <- datasets[[1]]$new_pool

    # Compute dataframe of features for reference points and added points
    points_reference <- datasets[[1]]$train # x_variables same for all k-folds
    ref_feats <- as.data.frame(points_reference)[c(X_VARIABLES, "row_id")]
    ref_feats$NEW_SAMPLE_SIZES <- 0

    compare_feats_list <- list()
    for (n_new_samples in unique(points_selected$new_samples_size)) {
        for (strat in unique(points_selected$strategies)) {
            for (k in seq(K_FOLDS)) {
                local_selection <- (points_selected |>
                    filter(
                        new_samples_size == n_new_samples,
                        strategies == strat,
                        k_folds == k
                    )
                )$sample_id

                local_feats <- as.data.frame(points_new_pool) |>
                    filter(row_id %in% unique(local_selection))
                local_feats <- local_feats[c(X_VARIABLES, "row_id")]
                local_feats$NEW_SAMPLE_SIZES <- n_new_samples
                local_feats$STRATEGIES <- strat
                local_feats$k <- k

                compare_feats_list[[length(compare_feats_list) + 1]] <- local_feats
            }
        }
    }
    compare_feats <- dplyr::bind_rows(compare_feats_list)

    return(list(
        ref_df = ref_feats,
        compare_df = compare_feats
    ))
}


##### Fetch scores ##### ------------------------------------------------------
# Compute models scores
if (file.exists(file.path(ANALYSES_PATH, "all_scores.csv"))) {
    scores_df <- read_csv(
        file.path(ANALYSES_PATH, "all_scores.csv"),
        show_col_types = FALSE)
} else {
    scores_df <- fetch_all_scores()
    write_csv(scores_df, file.path(ANALYSES_PATH, "all_scores.csv"))
}


##### Quick comparison of random effect influence ##### -----------------------
dummy_scores_df <- scores_df
dummy_scores_df <- dummy_scores_df |>
    bind_rows(
        dummy_scores_df |>
            filter(name == "RMSE") |>
            mutate(name = "MSE", score = score^2)
        ) |>
    filter(
        name == "MSE",
        NEW_SAMPLE_SIZES == 0,
        STRATEGIES == "none")

dummy_summary_df <- dummy_scores_df |>
    group_by(R_EFFECTS, subset) |>
    summarise(
        mean_mse = mean(score),
        sd_mse = sd(score),
        .groups = "drop_last")

effect_plot <- ggplot(
        dummy_summary_df,
        aes(x = subset, y = mean_mse, colour = R_EFFECTS)) +
    geom_pointrange(
        aes(ymin = mean_mse - sd_mse, ymax = mean_mse + sd_mse),
            position = position_dodge(width = 0.4)) +
    labs(
        x = NULL, y = "MSE (mean ± SD)", 
        colour = "Random effects",
        title = "Influence of random effects",
        caption = "Comparing base models (fitted on BIODICAPT sites only)") +
    theme_minimal()
effect_plot <- my_custom_ggplot_theme(effect_plot, light = TRUE)
standardised_ggplot_save(
    effect_plot, file.path(ANALYSES_PATH, "random_effects.pdf"))

# Conclusion : 
#   - shows small gains in MSE -> latent variables are doing their jobs
#   - keeping "site" random effect to improve prediction


##### Preprocessing scores ##### ----------------------------------------------
# Select fixed effects of interest
scores_df <- scores_df |> filter(R_EFFECTS == R_EFFECT_PLOT)
# Select strategies of interest
scores_df <- scores_df |> filter(STRATEGIES %in% ORDER_STRATS)

# Add MSE and rename metrics
scores_df <- scores_df |>
    bind_rows(
        scores_df |>
            filter(name == "RMSE") |>
            mutate(name = "MSE", score = score^2)
        ) |>
    mutate(name = recode(
        name,
        "SD" = "SD of predictions",
        "BetaSD" = "SD of parameters (all)",
        "BetaSD_actionable" = "SD of actionable parameters",
        "BetaSD_ratio" = "SD ratio of parameters (all)",
        "BetaSD_actionable_ratio" = "SD ratio of actionable parameters",
        "Ds" = "Ds criterion (realised)",
        "I" = "I criterion (realised)",
        "Ds_expected" = "Ds criterion (expected)",
        "I_expected" = "I criterion (expected)"))
# Add gain in MSE per number of added samples
scores_df <- scores_df |>
    bind_rows(
        scores_df |>
            filter(name == "MSE") |>
            mutate(
                name = "MSE per sample", 
                score = score/NEW_SAMPLE_SIZES,
                score = if_else(is.infinite(score), 0, score)
            )
        )

# Partition reference effects vs other effects
ref_df <- scores_df |>
    semi_join(as_tibble(REFERENCE_EFFECTS), by = names(REFERENCE_EFFECTS))
compare_df <- scores_df |>
    anti_join(
        as_tibble(REFERENCE_EFFECTS), 
        by = names(REFERENCE_EFFECTS)
)

# Add number of species improving by >1% in MSE 
# (to compare with doi.org/10.1111%2F2041-210X.14355)
improvement_df <- count_improving(
    ref_df, compare_df,
    metric = "RMSE",
    threshold = 0.01,
    group_vars = c("STRATEGIES", "NEW_SAMPLE_SIZES"),
    panel_var = "subset")
improvement_df["name"] <- "# of species with increase in ΔMSE >1%"
improvement_df <- improvement_df |> rename(diff_score = n_sp_above)


##### Check criteria approximations ##### -------------------------------------
# Rescaled because extremums in NEW_SAMPLE_SIZES 10 and 150 skew the plots
ds_corr_plot <- corr_metrics(
    scores = compare_df, 
    x_metric = "Ds criterion (expected)",
    y_metric = "Ds criterion (realised)",
    title = "Expected vs realised Ds criterion",
    strat_var = "STRATEGIES", 
    strat_order = ORDER_STRATS,
    size_var = "NEW_SAMPLE_SIZES", 
    size_order = NULL,
    panel_var = "subset", 
    panel_order = c("full_biodicapt"),
    lower_is_better = FALSE,
    save_to = file.path(ANALYSES_PATH, "ds-criterion_expected_vs_realised.pdf"))
ds_corr_plot$plot <- ds_corr_plot$plot + 
    coord_cartesian(xlim = c(5, 8), ylim = c(5, 9))
print(ds_corr_plot$plot)
standardised_ggplot_save(
    ds_corr_plot$plot, 
    file.path(ANALYSES_PATH, "ds-criterion_expected_vs_realised.pdf"))

dsparam_corr_plot <- corr_metrics(
    scores = compare_df,  
    x_metric = "Ds criterion (expected)",
    y_metric = "SD of actionable parameters",
    title = "Expected Ds criterion VS SD of actionable parameters",
    strat_var = "STRATEGIES", 
    strat_order = ORDER_STRATS,
    size_var = "NEW_SAMPLE_SIZES", 
    size_order = NULL,
    panel_var = "subset", 
    panel_order = c("full_biodicapt"),
    lower_is_better = FALSE,
    save_to = NULL)
dsparam_corr_plot$plot <- dsparam_corr_plot$plot +
    labs(subtitle = "(Ds: higher is better, SD: lower is better)") +
    coord_cartesian(xlim = c(5, 8), ylim = c(0.1, 0.35))
print(dsparam_corr_plot$plot)
standardised_ggplot_save(
    dsparam_corr_plot$plot, 
    file.path(ANALYSES_PATH, "ds-criterion_expected_vs_actionable_SD.pdf"))

# dsparam_ratio_corr_plot <- corr_metrics(
#     scores = compare_df, 
#     x_metric = "Ds criterion (expected)",
#     y_metric = "SD ratio of actionable parameters",
#     title = "Expected Ds criterion VS SD ratio of actionable parameters",
#     strat_var = "STRATEGIES", 
#     strat_order = ORDER_STRATS,
#     size_var = "NEW_SAMPLE_SIZES", 
#     size_order = NULL,
#     panel_var = "subset", 
#     panel_order = c("full_biodicapt"),
#     lower_is_better = FALSE,
#     save_to = NULL)
# dsparam_ratio_corr_plot$plot <- dsparam_ratio_corr_plot$plot + 
#     labs(subtitle = "(Ds: higher is better, SD ratio: lower is better)") +
#     coord_cartesian(xlim = c(5, 8), ylim = c(0.45, 1.33))
# print(dsparam_ratio_corr_plot$plot)
# standardised_ggplot_save(
#     dsparam_ratio_corr_plot$plot, 
#     file.path(ANALYSES_PATH, "ds-criterion_expected_vs_actionable_SD_ratio.pdf"))

dsallparam_corr_plot <- corr_metrics(
    scores = compare_df, 
    x_metric = "Ds criterion (expected)",
    y_metric = "SD of parameters (all)",
    title = "Expected Ds criterion VS SD of all parameters",
    strat_var = "STRATEGIES", 
    strat_order = ORDER_STRATS,
    size_var = "NEW_SAMPLE_SIZES", 
    size_order = NULL,
    panel_var = "subset", 
    panel_order = c("full_biodicapt"),
    lower_is_better = FALSE,
    save_to = NULL)
dsallparam_corr_plot$plot <- dsallparam_corr_plot$plot + 
    labs(subtitle = "(Ds: higher is better, SD: lower is better)") +
    coord_cartesian(xlim = c(5, 8), ylim = c(0, 0.5))
print(dsallparam_corr_plot$plot)
standardised_ggplot_save(
    dsallparam_corr_plot$plot, 
    file.path(ANALYSES_PATH, "ds-criterion_expected_vs_all_parameters_SD.pdf"))

# dsallparam_ratio_corr_plot <- corr_metrics(
#     scores = compare_df, 
#     x_metric = "Ds criterion (expected)",
#     y_metric = "SD ratio of parameters (all)",
#     title = "Expected Ds criterion VS SD ratio of all parameters",
#     strat_var = "STRATEGIES", 
#     strat_order = ORDER_STRATS,
#     size_var = "NEW_SAMPLE_SIZES", 
#     size_order = NULL,
#     panel_var = "subset", 
#     panel_order = c("full_biodicapt"),
#     lower_is_better = FALSE,
#     save_to = NULL)
# dsallparam_ratio_corr_plot$plot <- dsallparam_ratio_corr_plot$plot + 
#     labs(subtitle = "(Ds: higher is better, SD ratio: lower is better)") +
#     coord_cartesian(xlim = c(5, 8), ylim = c(0.45, 1.33))
# print(dsallparam_ratio_corr_plot$plot)
# standardised_ggplot_save(
#     dsallparam_ratio_corr_plot$plot, 
#     file.path(ANALYSES_PATH, "ds-criterion_expected_vs_all_parameters_SD_ratio.pdf"))

i_corr_plot <- corr_metrics(
    scores = compare_df, 
    x_metric = "I criterion (expected)",
    y_metric = "I criterion (realised)",
    title = "Expected vs realised I criterion",
    strat_var = "STRATEGIES", 
    strat_order = ORDER_STRATS,
    size_var = "NEW_SAMPLE_SIZES", 
    size_order = NULL,
    panel_var = "subset", 
    lower_is_better = FALSE,
    panel_order = c("full_biodicapt_and_eni500"),
    save_to = NULL)
i_corr_plot$plot <- i_corr_plot$plot +
    coord_cartesian(xlim = c(-0.033, 0), ylim = c(-0.033, 0))
print(i_corr_plot$plot)
standardised_ggplot_save(
    i_corr_plot$plot, 
    file.path(ANALYSES_PATH, "i-criterion_expected_vs_realised.pdf"))

ipred_corr_plot <- corr_metrics(
    scores = compare_df, 
    x_metric = "I criterion (expected)",
    y_metric = "SD of predictions",
    title = "Expected I criterion vs SD of predictions",
    strat_var = "STRATEGIES", 
    strat_order = ORDER_STRATS,
    size_var = "NEW_SAMPLE_SIZES", 
    size_order = NULL,
    panel_var = "subset", 
    lower_is_better = TRUE,
    panel_order = c("full_biodicapt_and_eni500"),
    save_to = NULL)
ipred_corr_plot$plot <- ipred_corr_plot$plot + 
    labs(subtitle = "(I: higher is better, SD: lower is better)") +
    coord_cartesian(xlim = c(-0.033, 0), ylim = c(0.08, 0.13))
print(ipred_corr_plot$plot)
standardised_ggplot_save(
    ipred_corr_plot$plot, 
    file.path(ANALYSES_PATH, "i-criterion_expected_vs_predictions.pdf"))


##### Check strategy effect on estimations/predictions ##### ------------------
# metric name = list(pdf name, lower_is_better boolean)
dist_metrics <- list(
    "SD of predictions" = c("Delta_SD_distrib.pdf", TRUE),
    "SD of parameters (all)" = c("Delta_SD_parameters_all.pdf", TRUE),
    "SD of actionable parameters" = c("Delta_SD_parameters_actionable_distrib.pdf", TRUE),
    "MSE" = c("Delta_MSE_distrib.pdf", TRUE),
    "MSE per sample" = c("Delta_MSE_per_sample_distrib.pdf", FALSE),
    "TjurR2" = c("Delta_TjurR2_distrib.pdf", FALSE)
)

for (m in names(dist_metrics)) {
    if (grepl("param", m)) {
        subsets_plot <- SUBSETS_PLOT[1]
    } else {
        subsets_plot <- SUBSETS_PLOT
    }
    metric_lineplot <- compare_lineplot(
        ref_scores = ref_df,
        compare_scores = compare_df,
        metric = m,
        title = NULL, 
        x_var = "NEW_SAMPLE_SIZES",
        x_order = NULL,
        strat_var = "STRATEGIES", 
        strat_order = ORDER_STRATS,
        panel_var = "subset", 
        panel_order = subsets_plot,
        lower_is_better = dist_metrics[[m]][2],
        save_to = file.path(ANALYSES_PATH, dist_metrics[[m]][1]))
    print(metric_lineplot$plot)
}


##### Compare with doi.org/10.1111%2F2041-210X.14355 ##### --------------------
lineplot_mse <- compare_lineplot(
    ref_scores = ref_df,
    diffs_scores = compare_df |> 
        rename(diff_score = score),
    metric = "MSE",
    x_var = "NEW_SAMPLE_SIZES", 
    x_order = NULL,
    strat_var = "STRATEGIES",
    strat_order = ORDER_STRATS,
    panel_var = "subset", 
    panel_order = SUBSETS_PLOT,
    random_strategy = "random-sampling",
    group_species = TRUE,
    summary_fun = mean,
    lower_is_better = TRUE,
    save_to = file.path(ANALYSES_PATH, "MSE.pdf"))
print(lineplot_mse$plot)
# remove error bars for readability
lineplot_mse$plot$layers <- Filter(
    function(l) !inherits(l$geom, "GeomErrorbar"), lineplot_mse$plot$layers)
print(lineplot_mse$plot)
standardised_ggplot_save(
    lineplot_mse$plot, 
    file.path(ANALYSES_PATH, "MSE_no_bars.pdf"))

lineplot_n_mse <- compare_lineplot(
    diffs_scores = improvement_df,
    metric = unique(improvement_df["name"])[[1]],
    x_var = "NEW_SAMPLE_SIZES", 
    x_order = NULL,
    strat_var = "STRATEGIES",
    strat_order = ORDER_STRATS,
    panel_var = "subset", 
    panel_order = SUBSETS_PLOT,
    random_strategy = "random-sampling",
    group_species = TRUE,
    summary_fun = mean,
    lower_is_better = FALSE,
    save_to = file.path(ANALYSES_PATH, "MSE_delta_n_sp.pdf"))
print(lineplot_n_mse$plot)


##### MAPS ###### -------------------------------------------------------------
### Map frequency of sampled locations in new_pool
all_datasets <- unwrap_simulations(
    readRDS(file = file.path(RESULTS_PATH, "datasets.rds")))
show_map_selected_new_pool(
    complete_new_pool = all_datasets[[1]]$new_pool,
    keep_strats = c(
        "by-region", "max-uncertainty", "ds-optimality", "i-optimality"),
    keep_sizes = c(10, 50, 150),
    save_to = file.path(ANALYSES_PATH, "freq-new-locations.pdf"))


##### Env variables ##### -----------------------------------------------------
### Distribution of parameters sampled in new_pool
# For each variable, show distribution values in new_pool vs initial pool
original_features <- get_features_per_dataset(FALSE)
for (variable in c("pesticides", "light.pollution", "prop.forest.and.semi.natural.areas.within.7071m")) {
    test_plot <- compare_densityplot(
        ref_scores = original_features$ref_df,
        compare_scores = original_features$compare_df,
        metric = variable,
        strat_var = "STRATEGIES", 
        strat_order = ORDER_STRATS,
        panel_var = "NEW_SAMPLE_SIZES", 
        geom = "density",
        save_to = file.path(ANALYSES_PATH, paste0("compare_densities_", variable, ".pdf")))
    print(test_plot$plot)
}

### Same on ACP
transformed_features <- get_features_per_dataset(TRUE)
env_pca <- readRDS(file.path(EXPLORE_PATH, "pca_data.rds"))
plot_obs_light <- thin_plot_obs(env_pca$plot_ind, n = 1000)

res <- compare_pcaplot(
    pca_object = env_pca$pca,
    plot_obs = plot_obs_light,     
    ref_data = transformed_features$ref_df,
    compare_data = transformed_features$compare_df,
    strat_var = "STRATEGIES", 
    strat_order = ORDER_STRATS,
    panel_var = "NEW_SAMPLE_SIZES", 
    collapse_strat_var = FALSE,
    show_points = TRUE,
    save_to = file.path(ANALYSES_PATH, "PCAs.pdf"))
print(res$plot)

plot_obs_light <- thin_plot_obs(env_pca$plot_ind, n = 0)
res_coll <- compare_pcaplot(
    pca_object = env_pca$pca,
    plot_obs = plot_obs_light,     
    ref_data = transformed_features$ref_df,
    compare_data = transformed_features$compare_df,
    strat_var = "STRATEGIES", 
    strat_order = ORDER_STRATS,
    panel_var = "NEW_SAMPLE_SIZES", 
    collapse_strat_var = TRUE,
    show_points = TRUE,
    save_to = file.path(ANALYSES_PATH, "PCAs_collapsed.pdf"))
print(res_coll$plot)

### Selected IDs showed on estimated variable density plots
selections_on_densities <- function(
        transformed_features = FALSE,
        strategies = "ds-optimality",
        new_samples = 10,
        vars = X_VARIABLES[8],
        var_units = X_UNITS[8],
        save_to = NULL
    ) {
    stopifnot(length(vars) == length(var_units))

    # Get features
    list_df <- get_features_per_dataset(transformed_features)

    # Make labels for the columns, e.g. "Length (mm)"
    var_labels <- setNames(paste0(vars, " (", var_units, ")"), vars)

    # Keep only the requested strategies / sample size
    selection <- list_df$compare_df |>
        filter(
            STRATEGIES %in% strategies,
            NEW_SAMPLE_SIZES == new_samples
        )

    # One density estimate per variable (same defaults as geom_density)
    dens_list <- map(vars, \(v) density(list_df$ref_df[[v]], na.rm = TRUE)) |>
        set_names(vars)

    # Long format: one row per strategy x variable x selected row_id
    sel_counts <- selection |>
        select(STRATEGIES, row_id, all_of(vars)) |>
        pivot_longer(all_of(vars), names_to = "var", values_to = "x") |>
        group_by(STRATEGIES, var, row_id) |>
        summarise(x = first(x), Selections = n(), .groups = "drop") |>
        group_by(var) |>
        mutate(
            # Evaluate the density curve at the selected values;
            # values outside the density's range get 0
            y = approx(
                dens_list[[first(var)]]$x,
                dens_list[[first(var)]]$y,
                xout = x
            )$y |> replace_na(0)
        ) |>
        ungroup() |>
        mutate(
            var = factor(var, levels = vars),
            STRATEGIES = factor(STRATEGIES, levels = strategies)
        )

    # Reference data in long format (no STRATEGIES column, so ggplot
    # repeats the density curve in every row of the grid)
    ref_long <- list_df$ref_df |>
        select(all_of(vars)) |>
        pivot_longer(everything(), names_to = "var", values_to = "x") |>
        mutate(var = factor(var, levels = vars))

    p <- ggplot(ref_long, aes(x = x)) +
        geom_density(colour = PALETTE[1]) +
        geom_point(
            data = sel_counts,
            aes(y = y, size = Selections)
        ) +
        scale_radius(range = c(1, 8), breaks = c(1, 5, 10), name = "Times selected") +
        facet_grid2(
            STRATEGIES ~ var,
            scales = "free",
            independent = "y",     
            axes = "all",          
            labeller = labeller(var = var_labels),
            switch = "x"
        ) +
        labs(x = NULL, y = "Density")
    p <- my_custom_ggplot_theme(p, with_palette = FALSE)

    if (!is.null(save_to)) standardised_ggplot_save(p, save_to)

    return(p)
}

plot_density_exploration <- selections_on_densities(
        strategies = c("ds-optimality", "i-optimality"),
        new_samples = 10,
        vars = X_VARIABLES[c(6,8,11)],
        var_units = X_UNITS[c(6,8,11)],
        save_to = file.path(ANALYSES_PATH, "density_selection_exploration.pdf")
    )
print(plot_density_exploration)