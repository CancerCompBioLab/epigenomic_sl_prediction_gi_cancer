

sample_cols <- c(normal = "#A8A8A8", tumor  = "#C94C6D")
header_color  <- "#357E5F"
firstcol_color <- "#EDF7F2"

## 1. OMICS -------
# RNA  <- "#2FB47C"
RNA  <- "#2CA25F"
SNV  <- "#3B4CC0"
MET  <- "#7E57C2"
ATAC <- "#C65D3B"
PATH <- "#C9A227"
CNV <- "#8B5E3C"

omics_cols <- c(Expression = RNA, Mutations = SNV, CNV = CNV, Methylation = MET, ATAC = ATAC, paths = PATH)
expr_cols <- c(under = "#4F6BED", baseline = "#9CCC9C", over = "#E76F51")   # orange-red
cnv_cols <- c(loss = "#4F6BED", diploid = "#8B5E3C", gain = "#F28E2B")

## 2. Features ----
CORR      <- "#1D7A4E"
ATACfeat  <- "#9E4120"
PATHS     <- "#8F7300"
DEA       <- "#B34773"
MUTEX     <- "#7B2CBF"

feat_main_cols <- c(COEXPR = CORR, ATAC = ATACfeat, DEA = DEA, PATH = PATHS, MUTEX = MUTEX)


DEA_fill   <- "#E2BCCD"
CORR_fill  <- "#C5E0D0"
ATAC_fill  <- "#E7BFAE"
PATHS_fill <- "#E0D3A7"
MUTEX_fill <- "#DCCAF0"

feat_fill_cols <- c(COEXPR = CORR_fill, ATAC = ATAC_fill, DEA = DEA_fill, PATH = PATHS_fill, MUTEX = MUTEX_fill)

## 3. SL class and source ----
SL     <- "#A63D57"
NON_SL <- "#4E79A7"
SDL    <-  "#C46C87"
SR     <- "#6A51A3"
SDR    <- "#957CC7"

class_cols <- c(SL = SL, NON_SL = NON_SL)
sldb_class_cols <- c(SL = SL, SDL = SDL, NONSL = NON_SL, SR = SR, SDR = SDR)


source_cols <- c("CRISPR" = "#7A2048",
                 "CRISPR/CRISPRi" = "#7A2048",
                 "Low Throughput" = "#A63D57",
                 "High Throughput|Low Throughput" = "#A63D57",
                 "Decipher" = "#A63D57",
                 "RNAi Screen" = "#C06C84",
                 "GenomeRNAi" = "#C06C84",
                 "Drug Screen" = "#C06C84",
                 "High Throughput" = "#D98BA0",
                 "Synlethality" = "#7B88A8",
                 "Computational Prediction" = "#C7CDD8",
                 "Daisy" = "#C7CDD8",
                 "Text Mining" = "#9E9E9E")


## 4. Train/test split ----
train   <- "#EED39A"
DSM1    <- "#3F51B5"
DSM2    <- "#6F86C9"
DSM3    <- "#232C6B"

dsm_cols <- c(train = train, DSM1 = DSM1, DSM2 = DSM2, DSM3 = DSM3)

## 5. CRG MAIN COMPLEXES -----
# HDAC       <- "#63B95D"
# MLL        <- "#3FA5C4"
# SWISNF     <- "#8B6CF0"
# CLASSHDACI <- "#E19B68"
# 
# crg_complex_cols <- c(HDAC = HDAC, MLL = MLL, "Class I HDAC complexes" = CLASSHDACI, "SWI/SNF" = SWISNF)
# 
# swisnf_cols <- c("SWI/SNF" = "#E8DFFF", "SWI/SNF ARID1A/B" = "#C9A3FF",
#                  "SWI/SNF Actin/Actin-like"= "#8B6CF0", "SWI/SNF core" = "#5B2CBF")
# 
# hdac_cols <- c("HDAC" = "#A8D8A8", "HDAC core" = "#2E8B57")
# mll_cols <- c("MLL" = "#A7D8E8", "MLL core" = "#2D93B8")


HDAC       <- "#63B95D"
MLL        <- "#3FA5C4"
SWISNF     <- "#8B6CF0"
CLASSHDACI <- "#9FD39B"  # was orange, now HDAC-related green

crg_complex_cols <- c(HDAC = HDAC, MLL = MLL, "Class I HDAC complexes" = CLASSHDACI, "SWI/SNF" = SWISNF)

swisnf_cols <- c("SWI/SNF" = "#E8DFFF", "SWI/SNF ARID1A/B" = "#C9A3FF", "SWI/SNF Actin/Actin-like" = "#8B6CF0",
                 "SWI/SNF core" = "#5B2CBF")

hdac_cols <- c("HDAC" = "#A8D8A8", "HDAC core" = "#2E8B57")
mll_cols <- c("MLL" = "#A7D8E8", "MLL core" = "#2D93B8")

## 6. CRG ORGANIZATIONAL LEVELS -----
# crgfunction_col <- "#B8E3EA" # "#148FAF"
crgfunction_col <- "#9FD6E0" # "#148FAF"
crgcomplex_col  <- "#3CA6B8" # "#0E6B84"
crgfamily_col   <- "#006D77" # "#083D4D"

crg_level_cols <- c(Family = crgfamily_col, Complex = crgcomplex_col, Function = crgfunction_col)

RawSize       <- "#9E9E9E"
MaxSize       <- "#4FA3B5"
MandatorySize <- "#004C54"

size_cols <- c(RawSize = RawSize, MandatorySize = MandatorySize, MaxSize = MaxSize)


## 7. CRG OTHERS -----
network_col <- "#30123B"
network_alt <- "#8C7AA8"
hyper_col <- "#DB884C"
hyper_alt <- "#E9B68A"
hub_col <- "#5064C2"
hub_alt <- "#A7B2E5"
pair_col <- "#8F2D75"
pair_alt <- "#D3A4C5"
search_col <- "#C20055"
# complex_col <- "#32B67A"


## 8. MODELS APPROACHES -----
approach_colors <- c(CORR     = "#D55E00",
                     FULL     = "#009E73",
                     FEATEX   = "#2C7FB8",
                     EPIGEN   = "#5E60CE",
                     EPIVALUE = "#CC79A7",
                     FSEL     = "#E69F00")

palette_models <- c(full_EN  = "#00684E",
                    full_RF  = "#009E73",
                    full_XGB = "#5CC1A7",
                    
                    corr_EN  = "#8C3B14",
                    corr_RF  = "#D55E00",
                    corr_XGB = "#F29E59",
                    
                    fsel_EN  = "#A56F00",
                    fsel_RF  = "#E69F00",
                    fsel_XGB = "#F3C766",
                    
                    featex_EN  = "#1E5A85",
                    featex_RF  = "#2C7FB8",
                    featex_XGB = "#7FB6DE",
                    
                    epivalue_EN  = "#8E4F73",
                    epivalue_RF  = "#CC79A7",
                    epivalue_XGB = "#E7B3CF",
                    
                    epigen_EN  = "#393D8C",
                    epigen_RF  = "#5E60CE",
                    epigen_XGB = "#9EA0E8")

featex_RF_weights <- c(notW = "#B0B0B0", W2 = "#CFE4F2", W5 = "#6FA9D2", W10 = "#2C7FB8")











# complex_col     <- "#32B67A"  # green
# function_col    <- "#DB884C"  # orange
# hub_col         <- "#5064C2"  # blue

# CNV      <- "#546E7A"  # blue-grey
# CNV_GAIN <- "#78909C"  # lighter
# CNV_LOSS <- "#37474F"  # darker

# CNV_GAIN <- "#90A4AE"
# CNV_LOSS <- "#455A64"

# cnv_cols <- c(CNV = CNV, loss = CNV_LOSS, gain = CNV_GAIN)

# expr_cols <- c(
#   under    = "#3B82F6",  # blue
#   baseline = "#9CA3AF",  # grey
#   over     = "#E64B35"   # red-orange
# )


# cnv_cols <- c(
#   loss     = "#4F6BED",
#   diploid  = "#7D705C",
#   gain     = "#F28E2B"
# )



# CORR_fill  <- "#CFE8DA"
# ATAC_fill  <- "#F0D3BD"
# PATHS_fill <- "#EADDB5"
# DEA_fill   <- "#E9C4D2"
# MUTEX_fill <- "#E3D0F8"

# family_col   <- "#148FAF"
# complex_col  <- "#5BB4CC"
# function_col <- "#A6DDEA"
# crgfunction_col <- "#8CC7DD" # "#148FAF"
# crgcomplex_col  <- "#3E88A8" # "#0E6B84"
# crgfamily_col   <- "#0B4F6C" # "#083D4D"
# CRG_FAMILY   <- "#0A5568"
# CRG_COMPLEX  <- "#2E839D"
# CRG_FUNCTION <- "#9FD7E5"


# RawSize       <- "#9E9E9E"  # all annotated members
# MandatorySize <- "#D81B60"  # required core
# MaxSize       <- "#FFC107"   # maximal assembly

# source_cols <- c(
#   "CRISPR"            = "#7A2048",
#   "RNAi Screen"       = "#6C5B7B",
#   "Drug Screen"       = "#C06C84",
#   "Low Throughput"    = "#F67280",
#   "High Throughput"   = "#F8B195",
#   "Text Mining"       = "#8D99AE",
#   "Comp Prediction"   = "#ADB5BD"
# )

# source_cols <- c(
#   "CRISPR"          = "#7A2048",
#   "RNAi Screen"     = "#A63D57",
#   "Drug Screen"     = "#C06C84",
#   "Low Throughput"  = "#D98BA0",
#   "High Throughput" = "#EDB6C5",
#   "Text Mining"     = "#7B88A8",
#   "Comp Prediction" = "#C7CDD8")

# source_cols <- c(
#   "CRISPR"          = "#7A2048",
#   "RNAi Screen"     = "#A63D57",
#   "Drug Screen"     = "#C06C84",
#   "Low Throughput"  = "#D98BA0",
#   "High Throughput" = "#EDB6C5",
#   "Text Mining"     = "#7B88A8",
#   "Comp Prediction" = "#C7CDD8",
#   "Existing DB"     = "#9E9E9E"
# )
# 
# RawSize       <- "#9E9E9E"
# MandatorySize <- "#E67E22"
# MaxSize       <- "#FFC107"


# header_color  <- "#3A8F6A"
# firstcol_fill <- "#E5F2EC"

# firstcol_fill <- "#F1F8F4"

# SL     <- "#A63D57"
# SDL    <- "#D98AA0"
# SR     <- "#6C5B9A"
# SDR    <- "#B6A7D8"
# NONSL  <- "#4E79A7"


# ATAC <- "#E67E22"
# CNV  <- "#607D8B"
# CNV  <- "#AA6F39"

# ATAC_fill  <- "#EACBB1"
# ATAC <- "#C7511F"
# ATACfeat <- "#9E3D16"
# ATACfeat  <- "#A65612"
