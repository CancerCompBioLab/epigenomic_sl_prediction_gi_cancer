## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_002dsmallfeats")

### ... Functions
source(file.path(path_scripts, "04_000functions_02dsmallfeats.R"))

### ... Input arguments
args <- commandArgs(trailingOnly = TRUE)
params <- parse_args(args, required = c("cancer"))

cancer_type <- params$cancer
useSR <- isTRUE(params$sr)
includeSR <- if (useSR) "SR_" else ""

### ... Libraries
suppressPackageStartupMessages(library(data.table))

### ... Input/Output directories
mutexpath <- file.path(path, "tmp_mutex_paths")
fullpath <- file.path(path, "004_slmodels", cancer_type, "02_dsmfeatures")

### ... Check
stopifnot(dir.exists(fullpath))
stopifnot(dir.exists(mutexpath))

final_file <- file.path(fullpath, paste0("DSMallfeats_", includeSR, cancer_type, ".rds"))

if (!file.exists(final_file)) {
  message("Final file not found. Skipping cleanup for ", cancer_type)
  quit(status = 0)
  }





## 1. Finding intermediate MUTEX files ----
##    Only delete MUTEX intermediates for this cancer
pattern <- paste0("^mutex_path_.*_", cancer_type, "\\.rds$")
mutex_files <- list.files(mutexpath, pattern = pattern, full.names = TRUE)
  
if (length(mutex_files) == 0) {
  message("No intermediate files to delete for ", cancer_type)
  quit(status = 0)
  }

## 2. Removing intermediate MUTEX files ----
message("Final table exists: ", final_file)
message("Removing ", length(mutex_files), " MUTEX intermediates")
  
ok <- file.remove(mutex_files)
  
if (!all(ok)) {
  warning(" Some files could not be removed for ", cancer_type)
  } else {
    message("Cleanup complete for ", cancer_type)
    }
message("\n Cleanup job finished successfully.")

