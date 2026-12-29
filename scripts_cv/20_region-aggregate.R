# CREATED: 2026-05-27
# REGION AGGREGATION AND ASSESSMENT
#
# Collect MWAS results from each CV fold
# Slice top 3000 CpGs
# Aggregate into regions for both training and test
# Combine with pheno data
# Predict with elastic net



# LIBRARIES AND WORKSPACE SET UP ----
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
library(dplyr)
library(tidyr)
library(minfi)
library(tidymodels)
tidymodels_prefer()
library(yardstick)

setwd("/lustre/home/tpyork/projects/preg-maternal")



# SET INITIAL PARAMETERS ----
# cv <- 1
# cpg_max <- 3000 # top_cpgs = vector of CpG IDs (selected within fold)

pred_assess_aggregate <- function(cv, cpg_max, tune_size, model_best = "rsq") {

  # 0.GATHER CPG CHANGE RESULTS ----
  gout <- readr::read_rds(paste0("data_objects_cv/mwas_cv_train_", cv, ".rds"))
  
  # Filter CpG results by pval
  cpg_keep <- gout %>% as.data.frame() %>%
    arrange(mix.pval) %>% slice(1:cpg_max) %>% rownames()
  cpg_keep %>% length()
  
  
  
  # 1. SUBSET ANNOTATIONS ----
  anno <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  anno_sub <- anno[match(cpg_keep, rownames(anno)), ]
  
  
  
  # 2. GATHER CPG TRAIN and TEST TIMEPOINT V1 DATA ----
  
  # Subset train mval
  gset.train <- readr::read_rds(paste0("data_objects_cv/cv_train_", cv, ".rds"))
  
  cpg_id <- granges(gset.train) %>% 
    names()
  
  mval.train <- getM(gset.train) %>% 
    as.data.frame() %>% 
    t()
  
  names(mval.train) <- cpg_id
  
  mval.train <- mval.train %>% 
    as_tibble()
  
  mval.train <- mval.train[, cpg_keep]
  
  # Subset test mval
  gset.test <- readr::read_rds(paste0("data_objects_cv/cv_test_", cv, ".rds"))
  
  cpg_id <- granges(gset.test) %>% 
    names()
  
  mval.test <- getM(gset.test) %>% 
    as.data.frame() %>% 
    t()
  
  names(mval.test) <- cpg_id
  
  mval.test <- mval.test %>% 
    as_tibble()
  
  mval.test <- mval.test[, cpg_keep]
  
  
  
  # 3. RESTRICT TO PROMOTOR REGIONS ----
  # promoter = TSS200 or TSS1500
  promoter_idx <- grepl("TSS200|TSS1500", anno_sub$UCSC_RefGene_Group)
  #table(promoter_idx)
  
  anno_prom <- anno_sub[promoter_idx, ]
  cpg_prom <- rownames(anno_prom)
  
  if (is.null(cpg_prom)) return(NULL)
  
  X_prom_train <- mval.train[, cpg_prom, drop = FALSE]
  X_prom_test <- mval.test[, cpg_prom, drop = FALSE]
  
  
  
  # 4. BUILD CPG TO GENE MAPPINGS ----
  mapping_df <- data.frame(
    CpG = cpg_prom,
    genes = anno_prom$UCSC_RefGene_Name
  )
  
  mapping_df <- mapping_df %>%
    separate_rows(genes, sep = ";") %>%
    filter(genes != "")
  
  
  # 5. AGGREGATE CPGS TO REGIONS ----
  aggregate_regions <- function(X, mapping_df, min_cpgs = 2) {
    
    region_list <- split(mapping_df$CpG, mapping_df$genes)
    
    region_mat <- lapply(region_list, function(cpgs) {
      
      #cpgs <- intersect(cpgs, colnames(X))
      cpgs <- unique(dplyr::intersect(cpgs, colnames(X)))  #removes redundant columns due to annotation file structure
      
      # enforce minimum CpGs per region
      if (length(cpgs) < min_cpgs) return(NULL)
      
      rowMeans(X[, cpgs, drop = FALSE], na.rm = TRUE) 
    })
    
    region_mat <- do.call(cbind, region_mat)
    
    # remove NULL regions
    region_mat <- region_mat[, !sapply(region_mat[1, ], is.null), drop = FALSE]
    
    return(region_mat)
  }
  
  #training:  cpgs <- c("cg22475353", "cg22475353", "cg20071427", "cg20071427", "cg20071427")
  training_region <- aggregate_regions(X = X_prom_train, mapping_df = mapping_df, min_cpgs = 2)
  # dim(training_region)
  
  if (is.null(training_region)) return(NULL)
  if (ncol(training_region) < 2) return(NULL)
  
  
  
  # remove columns with NA
  training_region <- training_region[, colSums(is.na(training_region)) == 0, drop = FALSE]
  # dim(training_region)
      
  
  #testing
  testing_region <- aggregate_regions(X = X_prom_test, mapping_df = mapping_df, min_cpgs = 2)
  # dim(testing_region)
  
  # remove columns with NA
  testing_region <- testing_region[, colSums(is.na(testing_region)) == 0, drop = FALSE]
  # dim(testing_region)
  
  
  
  # 6. GATHER PHENOTYPIC DATA ----
  # train
  pdata.train <- as_tibble(pData(gset.train)) %>%
    select(study_id, ga_ad, timepoint_day, visit,
           preg_smoke, mat_age_years, dm_16,
           CD8T, NK, Bcell, Mono, Gran) %>% 
    mutate(study_id   = as.factor(study_id),
           preg_smoke = as.factor(preg_smoke),
           dm_16      = as.factor(dm_16))
  
  # test
  pdata.test <- as_tibble(pData(gset.test)) %>%
    select(study_id, ga_ad, timepoint_day, visit,
           preg_smoke, mat_age_years, dm_16,
           CD8T, NK, Bcell, Mono, Gran) %>% 
    mutate(study_id   = as.factor(study_id),
           preg_smoke = as.factor(preg_smoke),
           dm_16      = as.factor(dm_16))
  
  
  # 7. CREATE DATA FOR MODEL ----
  preg_train <- bind_cols(pdata.train, training_region) %>% 
    filter(visit == 1)
  
  preg_test <- bind_cols(pdata.test, testing_region) %>% 
    filter(visit == 1)
  
  
  
  
  # 8. MODEL SETUP ----
  # Data splitting and resampling
  set.seed(123)
  preg_rs <- vfold_cv(preg_train, v = 10)  #preg_tr
  
  
  # Model specification
  # Elastic Net
  elastic_mod <- linear_reg(
    penalty = tune(),
    mixture = tune()) %>% 
    set_engine("glmnet") %>% 
    set_mode("regression")
  
  param_set <- extract_parameter_set_dials(elastic_mod)
  # dials::penalty()
  # dials::mixture()
  
  # Recipe
  lr_rec <-
    recipe(ga_ad ~ ., data = preg_train) %>% 
    # step_rm(study_id, timepoint_day, visit) %>%
    step_rm(study_id, timepoint_day, visit, preg_smoke, mat_age_years, dm_16,
            CD8T, NK, Bcell, Mono, Gran) %>%
    step_dummy(all_nominal_predictors(), -all_outcomes()) %>%
    step_zv(all_predictors()) %>% 
    step_normalize(all_predictors())
  
  # Workflow
  elastic_wrk <-
    workflow() %>% 
    add_model(elastic_mod) %>% 
    add_recipe(lr_rec)
  
  
  # 9. TUNE ----
  elastic_grid_random <- grid_random(
    penalty(),
    mixture(),
    size = tune_size)
  
  set.seed(234)
  elastic_res <- tune_grid(
    elastic_wrk,
    resamples = preg_rs,
    grid      = elastic_grid_random
  )
  
  #Choose model parameter set
  
  if (model_best == "rsq") {
    elastic_best <- elastic_res %>% 
      select_best(metric = "rsq")
  }
  
  if (model_best == "rmse") {
    elastic_best <- elastic_res %>% 
      select_best(metric = "rmse")
  }
  
  
  # 10. FINAL MODEL ----
  # Fit best model on training
  elastic_workflow_final <- finalize_workflow(
    elastic_wrk,
    elastic_best
  )

  #Fit on training with selected parameters on training
  fit_train <- 
    elastic_workflow_final %>% 
    fit(data = preg_train)
  
  
  # 11. ASSESS ON TEST ----
  test_pred <- predict(fit_train, new_data = preg_test) %>% 
    bind_cols(preg_test)
  
  metrics_out <- metrics(test_pred, truth = ga_ad, estimate = .pred)

  return(metrics_out)
}


#* RUN FUNCTION AND SAVE RESULTS ----

ts <- 500   #tune size

# # CPG_MAX = 5
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i,
    cpg_max    = 5,
    tune_size  = ts,       #500
    model_best = "rsq")
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max5-tune_size500-model_bestRSQ.rds")


# # CPG_MAX = 10
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i,
    cpg_max    = 10,
    tune_size  = ts,
    model_best = "rsq")
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max10-tune_size500-model_bestRSQ.rds")



# # CPG_MAX = 20
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i,
    cpg_max    = 20,
    tune_size  = ts,
    model_best = "rsq")
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max20-tune_size500-model_bestRSQ.rds")


# # CPG_MAX = 50
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i,
    cpg_max    = 50,
    tune_size  = ts,
    model_best = "rsq")
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max50-tune_size500-model_bestRSQ.rds")


# # CPG_MAX = 100
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i,
    cpg_max    = 100,
    tune_size  = ts,
    model_best = "rsq")
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max100-tune_size500-model_bestRSQ.rds")


# # CPG_MAX = 200
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i,
    cpg_max    = 200,
    tune_size  = ts,
    model_best = "rsq")
  print(i)
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max200-tune_size500-model_bestRSQ.rds")



# # CPG_MAX = 500
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i,
    cpg_max    = 500,
    tune_size  = ts,
    model_best = "rsq")
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max500-tune_size500-model_bestRSQ.rds")


# # CPG_MAX = 1000
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i,
    cpg_max    = 1000,
    tune_size  = ts,
    model_best = "rsq")
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max1000-tune_size500-model_bestRSQ.rds")


# # CPG_MAX = 1500
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i,
    cpg_max    = 1500,
    tune_size  = ts,
    model_best = "rsq")
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max1500-tune_size500-model_bestRSQ.rds")


# # CPG_MAX = 2000
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i,
    cpg_max    = 2000,
    tune_size  = ts,
    model_best = "rsq")
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max2000-tune_size500-model_bestRSQ.rds")


# CPG_MAX = 3000
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i, 
    cpg_max    = 3000, 
    tune_size  = ts,
    model_best = "rsq")
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max3000-tune_size500-model_bestRSQ.rds")



# CPG_MAX = 4000
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i, 
    cpg_max    = 4000, 
    tune_size  = ts,
    model_best = "rsq")
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max4000-tune_size500-model_bestRSQ.rds")



# CPG_MAX = 5000
out <- list()

for (i in 1:10) {
  out[[i]] <- pred_assess_aggregate(
    cv         = i, 
    cpg_max    = 5000, 
    tune_size  = ts,
    model_best = "rsq")
}

# Output
readr::write_rds(out, file = "/lustre/home/tpyork/projects/preg-maternal/data_objects_cv/aggregate-cpg_max5000-tune_size500-model_bestRSQ.rds")



