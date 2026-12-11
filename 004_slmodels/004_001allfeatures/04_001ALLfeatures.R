## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_001allfeatures")

### ... Functions
source(file.path(path_scripts, "04_000functions_01allfeatures.R"))

### ... Input arguments
args <- commandArgs(trailingOnly = TRUE)
params <- parse_args(args,
                     defaults = list(mode = NA, event = NA),
                     required = c("feature", "cancer"))

# assign("params", params, envir = .GlobalEnv)
feat <- params$feature

### ... Script map
script_map <- list(dslDEA = "04_001dea.R", DEA = "04_001dea.R",
                   dslMUTEX = "04_001mutex_dsl.R", MUTEX_inputs = "04_001mutex_inputs.R",
                   dslCOEXPR = "04_001coexpr_dsl.R", COEXPR = "04_001coexpr_01inputs.R",
                   PATHS = "04_001paths.R", PATHS_interp = "04_001paths_02bycrg.R", ENRICH = "04_001enrichpaths.R",
                   ATACseq = "04_001atacseq_01inputs.R")

### ... Messages
if (!(feat %in% names(script_map))) {
  stop(sprintf("Invalid feature: '%s'. Available options: %s",
               feat, paste(names(script_map), collapse = ", ")), call. = FALSE)
  }

if (feat == "DEA" && is.na(params$event)) {
  stop("DEA requires --event (e.g. muts, loss, met)", call. = FALSE)
  }

message(sprintf("Running feature %s", feat))

if (feat == "COEXPR") {
  message("Step 1/3: it only generates the ARACNE input files")
  message("Run 04_001coexpr_02bootstrap.sh next")
  }

if (feat == "ENRICH") {
  message("Running pathway-specific pair enrichment features")
  }

if (feat == "ATACseq") {
  message("Step 1/2: it only generates the ARACNE input files")
  message("Run 04_001atacseq_02aracne.sh next")
  }

## 1. Running the script ----
source(file.path(path_scripts, script_map[[feat]]))




