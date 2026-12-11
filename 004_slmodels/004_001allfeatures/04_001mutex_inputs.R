## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_001allfeatures")

### ... Functions
source(file.path(path_scripts, "04_000functions_01allfeatures.R"))

### ... Input arguments
cancer_type <- params$cancer

### ... Libraries
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(arrow))
suppressPackageStartupMessages(library(stringr))

### ... Input directories
mutexpath <- sprintf("%s/003_mutex_data/%s/",path,cancer_type)

### ... Output directories
fullpath <- file.path(path, "004_slmodels", cancer_type, "01_features_results", "MUTEX")
dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)

### ... Setup summary message
message("Run info:")
message("Cancer: ", cancer_type)
message("Feature: MUTEX")






## 1. Loading data ----
### ... Combinations
mutexcombinations <- readRDS(sprintf("%s/004_slmodels/datafiles/mutex_combinations.rds",path)) %>% setDT()



## 2. Preparing data ----
### ... Combinations of interest
mutexcombinations[, ("Var1_omics") := (str_count(Var1_m, "_")+1)]
mutexcombinations[, ("Var2_omics") := (str_count(Var2_m, "_")+1)]
mutexcombinations[, ("Number_omics") := (sprintf("%s-%s",Var1_omics,Var2_omics))]

mutexcombinations[, ("Select_input_features") := (
  ifelse(Comparison %in% c("met_snv_loss_VS_met_snv_loss", "met_snv_loss_under_VS_met_snv_loss_under"), "yes",
         ifelse(Number_omics %in% c("1-1", "4-1", "4-4", "1-4"), "yes",
                ifelse(Number_omics %in% c("3-1", "1-3") & !str_detect(Comparison, "over") & !str_detect(Comparison, "under"),
                       "yes", "no"))))]

input_combinations <- mutexcombinations[Select_input_features == "yes"]
input_combinations[, Single := !str_detect(Var1_m, "_") & !str_detect(Var2_m, "_")]

single_combinations <- input_combinations[input_combinations$Single ==T,]
multi_combinations <- input_combinations[input_combinations$Single == F,]

single_combinations_paths <- single_combinations$path %>% unique()
multi_combinations_paths <- multi_combinations$path %>% unique()



## 3. Running: read specific files that contain each comparison ----
message("Reading MUTEX features...")
single_mutex <- read_mutex_group(single_combinations)
multi_mutex  <- read_mutex_group(multi_combinations)





## 4. Saving data ----
saveRDS(single_mutex, sprintf("%s/mutex_single_%s.rds",fullpath,cancer_type))
saveRDS(multi_mutex, sprintf("%s/mutex_multi_%s.rds",fullpath,cancer_type))

