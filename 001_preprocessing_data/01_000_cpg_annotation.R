## 0. Setup, libraries, functions ----
### ... Variables
path <- here::here()

### ... Libraries
library(data.table)
library(tidyr)

### ... Creating specific directory
if (!file.exists(sprintf("%s/001_preprocessed_data/Probes",path))){
  dir.create(sprintf("%s/001_preprocessed_data/%s/Probes",path))}

### ... Functions
### ... Negate in function
"%!in%" <- Negate("%in%")





## 1. Loading data ----
### ... Retrieved in June 2024
# dt450 = fread("https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno/HM450/HM450.hg38.manifest.gencode.v36.tsv.gz")
# write.table(dt450,
#             sprintf("%s/001_preprocessed_data/Probes/HM450.hg38.manifest.gencode.v36.tsv",path),
#             sep="\t",
#             quote=F,
#             row.names=F)
dt450 <- as.data.table(read.delim(sprintf("%s/001_preprocessed_data/Probes/HM450.hg38.manifest.gencode.v36.tsv",path)))

### ... Retrieved in June 2024
# dt27 = fread("https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno/HM27/HM27.hg38.manifest.gencode.v36.tsv.gz")
# write.table(dt27,
#             sprintf("%s/001_preprocessed_data/Probes/HM27.hg38.manifest.gencode.v36.tsv",path),
#             sep="\t",
#             quote=F,
#             row.names=F)
dt27 <- as.data.table(read.delim(sprintf("%s/001_preprocessed_data/Probes/HM27.hg38.manifest.gencode.v36.tsv",path)))

### ... Retrieved in June 2024
### ... Canonical transcripts information
# mart <- biomaRt::useMart("ENSEMBL_MART_ENSEMBL")
# mart <- biomaRt::useDataset("hsapiens_gene_ensembl", mart)
# mart_reg <- biomaRt::useEnsembl(biomart="regulation",dataset="hsapiens_regulatory_feature")
# transcripts_info <- biomaRt::getBM(
#   attributes=c("ensembl_gene_id","ensembl_transcript_id","hgnc_symbol","transcript_is_canonical"),
#   mart=mart)
# transcripts_info <- as.data.table(transcripts_info)
# write.table(transcripts_info,
#             sprintf("%s/001_preprocessed_data/Probes/transcript_info_biomart_june24.tsv",path),
#             sep="\t",
#             quote=F,
#             row.names=F)

transcripts_info <- as.data.table(read.delim(sprintf("%s/001_preprocessed_data/Probes/transcript_info_biomart_june24.tsv",
                                                     path)))
cross_react <- read.csv(sprintf("%s/001_preprocessed_data/Probes/48639-non-specific-probes-Illumina450k.csv",path),
                        header=T, strings=F)
cpg_snps <- read.table(sprintf("%s/001_preprocessed_data/Probes/cpgSNPs.txt",path), header=F, strings=F)



## 2. Preparing data ----

### ... Add origin columns
dt450$Origin <- "450k"
dt27$Origin <- "27k"

### ... Combine the data frames
combined_df <- rbind(dt450, dt27)

### ... Identify duplicated (450k + 27k) CpGs
combined_df$Origin <- ifelse(duplicated(combined_df[,1:12]) | duplicated(combined_df[,1:12],fromLast = T),
                             "Both",combined_df$Origin)

sum(duplicated(combined_df[,1:12])) + nrow(combined_df[Origin == "27k"]) == nrow(dt27)

### ... Removing duplicated CpGs
combined_df <- unique(combined_df)
table(combined_df$Origin,useNA = "ifany")

### ... Check which 27k probes are left
left_27_probes <- combined_df[probeID %in% combined_df[Origin == "27k"]$probeID]

### ... Retrieve CpGs in both arrays with different details
repeated_cpgs <- left_27_probes[probeID %in% left_27_probes$probeID[duplicated(left_27_probes$probeID)]]

write.table(repeated_cpgs,
            sprintf("%s/001_preprocessed_data/Probes/non_matching_cpgs.tsv",path),
            sep="\t",
            quote=F,
            row.names=F)

### ... Of these, remove the less updated ones (27k) of the main table,
### ... to keep the most updated ones (450k)
combined_df <- combined_df[! (probeID %in% repeated_cpgs[Origin == "27k"]$probeID & Origin == "27k")]

### ... Checking distribution across probes
table(combined_df$Origin, useNA = "ifany")

if(any(duplicated(combined_df$probeID))) stop("\nDuplicated probes.")



## 3. Modifying data ----
### ... Removing CpGs without associated gene
combined_df <- combined_df[!is.na(genesUniq)]

### ... Elongating table (cpg-gene pair structure)
combined_df <- combined_df %>%
  separate_longer_delim(cols=c(geneNames,transcriptTypes,transcriptIDs,distToTSS),
                        delim=";")

### ... Replacing NA to sea shore in CGI position 
combined_df$CGIposition[is.na(combined_df$CGIposition)] <- "Sea_Shore (NA)"
combined_df$CGIposition <- factor(combined_df$CGIposition,
                                  levels=c("Island","Sea_Shore (NA)","N_Shelf","S_Shelf","N_Shore","S_Shore"),ordered=T)

### ... Transforming distance to TSS into numeric
combined_df$distToTSS <- as.numeric(combined_df$distToTSS)

### ... Retrieving canonical transcript information 
combined_df$transcript_is_in_biomart_ensembl <- gsub("\\.\\d+$","",combined_df$transcriptIDs) %in% 
  transcripts_info$ensembl_transcript_id
combined_df$Transcript_is_canonical <- transcripts_info$transcript_is_canonical[match(gsub("\\.\\d+$","",combined_df$transcriptIDs),
                                                                                      transcripts_info$ensembl_transcript_id)]

### ... Adding cross-reactive info
combined_df$cross_reactive_cpg <- combined_df$probeID %in% cross_react$TargetID

### ... Adding SNV info 
combined_df$cpg_snv <- combined_df$probeID %in% cpg_snps$V1



## 4. Saving data ----
fwrite(combined_df,
       sprintf("%s/001_preprocessed_data/Probes/annotated_CpGs.tsv",path),
       sep="\t",
       quote=F,
       row.names=F)