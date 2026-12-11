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
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(arrow))

### ... Input/Output directories
atacpath <- file.path(path, "ATACdata")
inputpath <- file.path(path, "004_slmodels", cancer_type)
mutexpath <- file.path(path, "003_mutex_data", cancer_type)
fullpath <- file.path(inputpath, "02_dsmfeatures")
dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)

### ... Set values
task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
if (is.na(task_id)) stop("SLURM_ARRAY_TASK_ID not set")





## 1. Loading data ----
### ... MUTEX combinations and labelled pairs
mutexcombinations <- readRDS(file.path(path, "004_slmodels", "datafiles", "mutex_combinations.rds")) %>% setDT()
dsmsplits <- readRDS(file.path(fullpath, paste0("DSMsplits_", includeSR, cancer_type, ".rds")))

## 2. Preparing data ----
### ... All MUTEX paths: 729 features, 150 paths. Parallelization by path
### ... 2.1. Select MUTEX path ----
mutex_paths <- unique(mutexcombinations$path)
path_name <- mutex_paths[task_id]
if (task_id > length(mutex_paths)) stop("Invalid SLURM index")

message("Processing MUTEX path: ", path_name)

### ... 2.2. Extract feature combinations ----
combs <- mutexcombinations[path == path_name, Comparison]

### ... 2.3. Retrieve chunk files ----
# files <- list.files(file.path(mutexpath, paste0("mutex_chunks/mutex_pvals_", path_name, "_", cancer_type)),
#                     full.names = TRUE)
files <- list.files(file.path(mutexpath, paste0("mutex_chunks/mutex_pvals_", path_name, "_", cancer_type)),
                    pattern = "\\.parquet$", full.names = TRUE, recursive = TRUE)
chunks <- vector("list", length(files))



## 3. Running ----
for (i in seq_along(files)) {
  # dt <- as.data.table(read_parquet(file.path(files[i], "part-0.parquet")))
  dt <- as.data.table(read_parquet(files[i]))
  
  dt <- dt[, c("CRG", "Gene", combs), with = FALSE]
  setnames(dt, "Gene", "Gene2")
  
  # dt[, ENSEMBLpair := paste(CRG, Gene2, sep = "_")]
  # dt[, ENSEMBLpair := paste(pmin(CRG, Gene2), pmax(CRG, Gene2), sep = "_")]
  
  dt[, `:=`(CRG = as.character(CRG), Gene2 = as.character(Gene2))]
  dt[, ENSEMBLpair := paste(pmin(CRG, Gene2), pmax(CRG, Gene2), sep = "_")]
  
  # dt[, (combs) := lapply(.SD, function(x) {
  #   x <- as.numeric(as.character(x))
  #   -log10(x)
  # }), .SDcols = combs]
  
  dt[, (combs) := -log10(.SD), .SDcols = combs]
  
  chunks[[i]] <- dt
  }

### ... 3.1. Combine and attach DSM splits ----
path_dt <- rbindlist(chunks, fill = TRUE)
rm(chunks)
gc()

stopifnot(!any(duplicated(path_dt[, .(CRG, Gene2, ENSEMBLpair)])))
dup_pairs <- path_dt[, .N, by = ENSEMBLpair][N > 2]
stopifnot(nrow(dup_pairs) == 0)

path_dt <- merge(dsmsplits, path_dt, by = c("CRG", "Gene2","ENSEMBLpair"), all.x = TRUE, allow.cartesian = TRUE)
setkey(path_dt, CRG, Gene2, ENSEMBLpair)
stopifnot(nrow(path_dt) >= nrow(dsmsplits))




## 4. Saving data ----
outdir <- file.path(path, "tmp_mutex_paths")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outfile <- file.path(outdir, paste0("mutex_path_", path_name, "_", cancer_type, ".rds"))

message("Final file path: ", outfile)
message("Writable? ", file.access(dirname(outfile), 2) == 0)
saveRDS(path_dt, outfile, compress = "xz")

message("Saved DSM‑aware MUTEX path: ", outfile)
