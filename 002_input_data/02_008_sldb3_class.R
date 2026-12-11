#!/usr/bin/env Rscript
## 0. Setup, libraries, functions ----
### ... Variables
path <- here::here()

### ... Libraries
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))

### ... Functions
readSLDB <- function(file1 = "gene_sl_gene.tsv", class = 1){
  
  file1 <- read.table(sprintf("%s/002_input_data/datafiles/sldb3/%s",path,file1), sep = "\t", header = TRUE) %>%
    dplyr::select(-c(x_source, y_source, x_type, y_type, cell_line, pubmed_id, edge_index, cancer)) %>%
    mutate(myclass = class)
  
  return(file1) }





## 1. Loading data ----
### ... 1.1A. GENCODE 36: for duplicated symbols retain the lowest (highest-confidence) GENCODE level ----
gencode36 <-
  read_csv("gencode.v36.csv") %>%
  filter(gene_type == "protein_coding") %>% select(gene_id, gene_name, seqnames, level) %>%
  setNames(c("Gene", "Symbol", "chr", "level")) %>% unique.data.frame() %>%
  add_count(Symbol) %>% arrange(level) %>% group_by(Symbol) %>% dplyr::slice(1) %>% select(-c(n, level, chr))

### ... 1.1B. GENCODE 47: higher level value for repeated genes ----
gencode47 <- rtracklayer::import("gencode.v47.basic.annotation.gtf")

gencode47 <- as.data.frame(gencode47) %>% filter(gene_type == "protein_coding") %>%
  select(gene_id, gene_name, seqnames, level) %>% setNames(c("Gene", "Symbol", "chr", "level")) %>% 
  unique.data.frame() %>%
  add_count(Symbol) %>% arrange(level) %>% group_by(Symbol) %>% dplyr::slice(1) %>% select(-c(n, level, chr)) %>%
  mutate(Gene = str_replace(Gene, "\\..*", ""))

### ... 1.2. ENSEMBL ----
hENSEMBL <- read_delim(sprintf("%s/002_input_data/datafiles/ensembl38.p13/humanENSEMBL_protcoding.txt",path)) %>%
  setNames(c("Gene", "Symbol", "Synonym")) %>% filter(Symbol != "" | Synonym != "") %>% unique.data.frame() 

### ... 1.3. SLDB3: SL (1), non-SL (0), SR (2), SDL (3) and SDR (4) ----
humansl <- readSLDB("gene_sl_gene.tsv")
human_sr <- readSLDB("gene_sr_gene.tsv", class = 2)
human_nonsl <- readSLDB("gene_nonsl_gene.tsv", class = 0)
human_sdl <- readSLDB("gene_sdl_gene.tsv", class = 3)
human_sdr <- readSLDB("gene_sdr_gene.tsv", class = 4)

allhuman_rel <- rbind(humansl, human_sr, human_nonsl, human_sdr, human_sdl) %>%
  setNames(c("entrez1", "Symbol1", "entrez2", "Symbol2", "Relation_abb", "Relation", "Source", "myclass"))

rm(humansl, human_sr, human_nonsl, human_sdr, human_sdl)
gc()



## 2. Preparing data ----
### ... 2.1. GENCODE ----
gencodenew <- gencode36 %>% mutate(version = "36") %>% rbind(gencode47 %>% mutate(version = "47")) %>%
  add_count(Symbol) %>% add_count(Gene, Symbol)

### ... 2.2. ENSEMBL: several Synonyms for the same ENSEMBL IDs ----
hENSEMBL <- hENSEMBL %>% select(-Synonym) %>% unique.data.frame() %>%
  rbind(hENSEMBL %>% select(-Symbol) %>% setNames(c("Gene", "Symbol")) %>% unique.data.frame()) %>%
  filter(Symbol != "")

### ... 2.3. SynLethDB3: unique pairs, reclassify (score by source) ----
### ... From publication
### ... Weight factors                                      ### ...  Quantitative Scores
###       Name                            Value             ###         Method 	                 Score
###         wm (biochemical experiment)     0.8             ###           CRISPR interference 	  0.85
###         wd (existing databases)         0.5             ###           Drug inhibition 	      0.75
###         wp (computational prediction)   0.3             ###           RNAi 	                  0.75
###         wt (text mining)                0.2             ###           Low throughput 	        0.80
###                                                         ###           High throughput 	      0.50

### ... 2.3.a. Create source table with the scores and weight factors
source_scores <- data.table(
  Source = c("Text Mining", "High Throughput", "High Throughput|Low Throughput", "Drug Screen", "CRISPR/CRISPRi",
             "Computational Prediction", "Daisy", "Decipher", "GenomeRNAi", "Low Throughput", "RNAi Screen", "Synlethality"),
  Source_type = c("Text Mining", "Biochemical experiment", "Biochemical experiment", "Biochemical experiment",
                  "Biochemical experiment", "Computational Prediction", "Computational Prediction", "Biochemical experiment",
                  "Biochemical experiment", "Biochemical experiment", "Biochemical experiment", "Existing Database")) %>%
  mutate(weigth_scores = case_when(Source_type == "Biochemical experiment" ~ 0.8,
                                   Source_type == "Existing Database" ~ 0.5,
                                   Source_type == "Computational Prediction" ~ 0.3,
                                   Source_type == "Text Mining" ~ 0.2),
         Quantitative_score = case_when(Source == "Text Mining" ~ 0,
                                        Source == "High Throughput" ~ 0.5,
                                        Source == "High Throughput|Low Throughput" ~ 0.8,
                                        Source == "Drug Screen" ~ 0.75,
                                        Source == "CRISPR/CRISPRi" ~ 0.85,
                                        Source == "Computational Prediction" ~ 0,
                                        Source == "Daisy" ~ 0, 
                                        Source == "Decipher" ~ 0.8, 
                                        Source == "GenomeRNAi" ~ 0.75,
                                        Source == "Low Throughput" ~ 0.8,
                                        Source == "RNAi Screen" ~ 0.75,
                                        Source == "Synlethality" ~ 0))

### ... 2.3.b. Reclassify the database pairs based on the scores & weights table
### ...      Each pair can only be in one category: based on Source scores and weights, and on repeated categories
allhuman_pairs <- allhuman_rel %>%
  mutate(GenePairs = paste(pmin(Symbol1, Symbol2), pmax(Symbol1, Symbol2), sep = "_")) %>%
  separate_longer_delim(Source, delim = ";") %>%
  add_count(GenePairs, name = "nGP") %>%
  add_count(Relation_abb, GenePairs, name = "nSameClassGP") %>%
  group_by(GenePairs) %>%
  mutate(newclassGP = ifelse(nGP>(nSameClassGP*2), names(which.max(table(Relation_abb))), Relation_abb)) %>%
  left_join(source_scores) %>%
  ungroup() %>%
  mutate(Quantitative_score = 1-Quantitative_score) %>%
  group_by(GenePairs, Relation_abb, Source_type) %>%
  mutate(Score = (1-prod(Quantitative_score))*weigth_scores) %>%
  ungroup() %>%
  group_by(GenePairs, Relation_abb) %>%
  mutate(FinalScore = sum(unique(Score))) %>%
  ungroup() %>%
  group_by(GenePairs) %>%
  mutate(newclassScore = Relation_abb[which.max(FinalScore)],
         FinalClass1 = case_when(newclassGP == newclassScore ~ newclassScore),
         CheckFinalClass = case_when(newclassGP == newclassScore ~ "SAME", .default = "CHECK"),
         FinalClass = case_when(newclassGP == newclassScore ~ newclassScore,
                                newclassGP != newclassScore & CheckFinalClass == "CHECK" ~ newclassScore,
                                newclassGP != newclassScore ~ max(FinalClass1, na.rm = TRUE),
                                .default = "Undecided")) %>%
  ungroup()



### ... 2.3.c. SLDB genes
sldbgenes <- allhuman_pairs %>% select(Symbol1, entrez1) %>% unique.data.frame() %>%
  rbind(allhuman_pairs %>% select(Symbol2, entrez2) %>% setNames(c("Symbol1", "entrez1")) %>% unique.data.frame()) %>%
  unique.data.frame() %>% setNames(c("Symbol", "entrez"))



## 3. Combining data ----
### ... 3.1. SynLethDB genes + GENCODE ENSEMBL IDs ----
gencode_sldb <- gencodenew %>% select(Gene, Symbol) %>% unique.data.frame() %>% full_join(sldbgenes) %>%
  filter(!is.na(Gene))

### ... 3.2. Missing values: ENSEMBL cases ----
matchedIDs <- hENSEMBL %>% anti_join(gencode_sldb, by = join_by(Symbol)) %>% rbind(gencode_sldb, .)

rm(hENSEMBL, gencode_sldb, gencode36, gencode47, gencodenew)
gc()

### ... 3.3. SynLethDB pairs ----
allhuman_pairs <- allhuman_pairs %>%
  left_join(matchedIDs %>% select(-entrez) %>% unique.data.frame(), 
            by = join_by("Symbol1" == "Symbol"), relationship = "many-to-many") %>%
  dplyr::rename("Gene1" = "Gene") %>%
  left_join(matchedIDs %>% select(-entrez) %>% unique.data.frame(), 
            by = join_by("Symbol2" == "Symbol"), relationship = "many-to-many") %>%
  dplyr::rename("Gene2" = "Gene") %>% filter(!is.na(Gene1)) %>% filter(!is.na(Gene2)) %>%
  mutate(ENSEMBLpair =  paste(pmin(Gene1, Gene2), pmax(Gene1, Gene2), sep = "_"),
         myFinalclass = case_when(FinalClass == "NONSL" ~ 0,
                                  FinalClass == "SDL" ~ 3,
                                  FinalClass == "SDR" ~ 4,
                                  FinalClass == "SL" ~ 1,
                                  FinalClass == "SR" ~ 2,
                                  FinalClass == "Undecided" ~ NA_integer_)) 




### 2. Preparing data #### 
### ... Run to exclude computational predictions and recalculate pairs scores
allhuman_pairs_nocomp <- allhuman_pairs %>%
    select(-c(entrez1, entrez2, myclass, nGP, nSameClassGP, newclassGP, newclassScore, FinalClass1, CheckFinalClass,
              Score, Gene1, Gene2, ENSEMBLpair, myFinalclass, weigth_scores, Quantitative_score))  %>%
    filter(Source_type == "Biochemical experiment") %>% select(-c(FinalScore, FinalClass)) %>%
    add_count(GenePairs, name = "nGP") %>%
    add_count(Relation_abb, GenePairs, name = "nSameClassGP") %>%
    group_by(GenePairs) %>%
    ## Class frequency
    mutate(newclassGP = ifelse(nGP>(nSameClassGP*2), names(which.max(table(Relation_abb))), Relation_abb)) %>%
    ## Source scores
    left_join(source_scores) %>%
    ungroup() %>%
    mutate(Quantitative_score = 1-Quantitative_score) %>%
    group_by(GenePairs, Relation_abb, Source_type) %>%
    mutate(Score = (1-prod(Quantitative_score))*weigth_scores) %>%
    ungroup() %>%
    group_by(GenePairs, Relation_abb) %>%
    mutate(FinalScore = sum(unique(Score))) %>%
    ungroup() %>%
    group_by(GenePairs) %>%
    ## Assign final scores
    mutate(newclassScore = Relation_abb[which.max(FinalScore)],
           FinalClass1 = case_when(newclassGP == newclassScore ~ newclassScore),
           CheckFinalClass = case_when(newclassGP == newclassScore ~ "SAME", .default = "CHECK"),
           FinalClass = case_when(newclassGP == newclassScore ~ newclassScore,
                                  newclassGP != newclassScore & CheckFinalClass == "CHECK" ~ newclassScore,
                                  newclassGP != newclassScore ~ max(FinalClass1, na.rm = TRUE),
                                  .default = "Undecided")) %>%
    ungroup()
  

### ... 3.3. SynLethDB pairs ----
allhuman_pairs_nocomp <- allhuman_pairs_nocomp %>%
  left_join(matchedIDs %>% select(-entrez) %>% unique.data.frame(), 
            by = join_by("Symbol1" == "Symbol"), relationship = "many-to-many") %>%
  dplyr::rename("Gene1" = "Gene") %>%
  left_join(matchedIDs %>% select(-entrez) %>% unique.data.frame(), 
            by = join_by("Symbol2" == "Symbol"), relationship = "many-to-many") %>%
  dplyr::rename("Gene2" = "Gene") %>% filter(!is.na(Gene1)) %>% filter(!is.na(Gene2)) %>%
  mutate(ENSEMBLpair =  paste(pmin(Gene1, Gene2), pmax(Gene1, Gene2), sep = "_"),
         myFinalclass = case_when(FinalClass == "NONSL" ~ 0,
                                  FinalClass == "SDL" ~ 3,
                                  FinalClass == "SDR" ~ 4,
                                  FinalClass == "SL" ~ 1,
                                  FinalClass == "SR" ~ 2,
                                  FinalClass == "Undecided" ~ NA_integer_)) 
  
  
  
  
  
  
  
  
  
### ... 3.4. Filtered SynLethDB pairs ----
sldb_allpairs <- allhuman_pairs %>% select(Gene1, Symbol1, Gene2, Symbol2, ENSEMBLpair, FinalClass, myFinalclass) %>%
  unique.data.frame() %>% dplyr::rename(Relation = FinalClass) %>% dplyr::rename(myclass = myFinalclass)

sldb_allpairs_nocomp <- allhuman_pairs_nocomp %>% select(Gene1, Symbol1, Gene2, Symbol2, ENSEMBLpair, FinalClass, myFinalclass) %>%
  unique.data.frame() %>% dplyr::rename(Relation = FinalClass) %>% dplyr::rename(myclass = myFinalclass)






## 4. Saving data ----
saveRDS(sldb_allpairs, sprintf("%s/002_input_data/datafiles/sldb3_classified_pairs.rds",path))
saveRDS(allhuman_pairs, sprintf("%s/002_input_data/datafiles/sldb3_pairs.rds",path))
saveRDS(matchedIDs, sprintf("%s/002_input_data/datafiles/matchedIDs.rds",path))

saveRDS(sldb_allpairs_nocomp, sprintf("%s/002_input_data/datafiles/BE/sldb3_classified_pairs_BE.rds",path))
saveRDS(allhuman_pairs_nocomp, sprintf("%s/002_input_data/datafiles/BE/sldb3_pairs_BE.rds",path))


## 5. Clean environment ----
rm(list = ls())
gc()
