## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- args[1]
path <- here::here()

### ... Libraries
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(arrow))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(purrr))
suppressPackageStartupMessages(library(Rediscover))

### ... Creating specific directory
if (!file.exists(sprintf("%s/003_mutex_data/%s",path,cancer_type))){
  dir.create(sprintf("%s/003_mutex_data/%s",path,cancer_type))}
if (!file.exists(sprintf("%s/003_mutex_data/%s/complete_matrices",path,cancer_type))){
  dir.create(sprintf("%s/003_mutex_data/%s/complete_matrices",path,cancer_type))}
if (!file.exists(sprintf("%s/003_mutex_data/%s/mutex_chunks",path,cancer_type))){
  dir.create(sprintf("%s/003_mutex_data/%s/mutex_chunks",path,cancer_type))}
### ... Functions
### ... Negate in function
"%!in%" <- Negate("%in%")





## 1. Loading data ----
met_exists <- file.exists(sprintf("%s/001_preprocessed_data/%s/Methylation/sample_table_%s.tsv",path,cancer_type,cancer_type))
if(met_exists) {
  met_m <- as.matrix(fread(sprintf("%s/002_input_data/%s/Methylation/met_input_%s.tsv",path,cancer_type,cancer_type)) %>%
                     tibble::column_to_rownames("V1"))
}
gain_m <- as.matrix(fread(sprintf("%s/002_input_data/%s/CNV/cnv_input_gain_%s.tsv",path,cancer_type,cancer_type)) %>%
                      tibble::column_to_rownames("V1"))
loss_m <- as.matrix(fread(sprintf("%s/002_input_data/%s/CNV/cnv_input_loss_%s.tsv",path,cancer_type,cancer_type)) %>%
                      tibble::column_to_rownames("V1"))
snv_m <- as.matrix(fread(sprintf("%s/002_input_data/%s/Mutations/snv_input_%s.tsv",path,cancer_type,cancer_type)) %>%
                     tibble::column_to_rownames("V1"))
over_m <- as.matrix(fread(sprintf("%s/002_input_data/%s/Expression/exp_input_over_%s.tsv",path,cancer_type,cancer_type)) %>%
                      tibble::column_to_rownames("V1"))
under_m <- as.matrix(fread(sprintf("%s/002_input_data/%s/Expression/exp_input_under_%s.tsv",path,cancer_type,cancer_type)) %>%
                       tibble::column_to_rownames("V1"))
path_exists <- file.exists(sprintf("%s/002_input_data/%s/Pathway/path_input_over_%s.tsv",path,cancer_type,cancer_type))
if(path_exists) {
  path_over_m <- as.matrix(fread(sprintf("%s/002_input_data/%s/Pathway/path_input_over_%s.tsv",path,cancer_type,cancer_type)) %>%
                             tibble::column_to_rownames("V1"))
  path_under_m <- as.matrix(fread(sprintf("%s/002_input_data/%s/Pathway/path_input_under_%s.tsv",path,cancer_type,cancer_type)) %>%
                              tibble::column_to_rownames("V1"))
}
if(met_exists) {
  met_m_na <- as.matrix(fread(sprintf("%s/002_input_data/%s/met_complete_bm_%s.tsv",path,cancer_type,cancer_type)) %>%
                        tibble::column_to_rownames("V1"))
}
gain_m_na <- as.matrix(fread(sprintf("%s/002_input_data/%s/gain_complete_bm_%s.tsv",path,cancer_type,cancer_type)) %>%
                         tibble::column_to_rownames("V1"))
loss_m_na <- as.matrix(fread(sprintf("%s/002_input_data/%s/loss_complete_bm_%s.tsv",path,cancer_type,cancer_type)) %>%
                         tibble::column_to_rownames("V1"))
snv_m_na <- as.matrix(fread(sprintf("%s/002_input_data/%s/snv_complete_bm_%s.tsv",path,cancer_type,cancer_type)) %>%
                        tibble::column_to_rownames("V1"))
over_m_na <- as.matrix(fread(sprintf("%s/002_input_data/%s/over_complete_bm_%s.tsv",path,cancer_type,cancer_type)) %>%
                         tibble::column_to_rownames("V1"))
under_m_na <- as.matrix(fread(sprintf("%s/002_input_data/%s/under_complete_bm_%s.tsv",path,cancer_type,cancer_type)) %>%
                          tibble::column_to_rownames("V1"))
if(path_exists) {
  path_over_m_na <- as.matrix(fread(sprintf("%s/002_input_data/%s/path_over_complete_bm_%s.tsv",path,cancer_type,cancer_type)) %>%
                              tibble::column_to_rownames("V1"))
  path_under_m_na <- as.matrix(fread(sprintf("%s/002_input_data/%s/path_under_complete_bm_%s.tsv",path,cancer_type,cancer_type)) %>%
                                 tibble::column_to_rownames("V1"))
}
CRG_list <- read.csv(sprintf("%s/002_input_data/datafiles/crgs/CRGs_dec22.csv",path))
gene_table <- as.data.table(fread(sprintf("%s/002_input_data/%s/main_gene_table_%s.tsv",path,cancer_type,cancer_type)))





## 2. Preparing data ----

## 2.1. For OMICS MutEx ----
if(met_exists) {
  
  ### ... Storing matrices in list
  single_omics_matrices_clean <- list(met_m,gain_m,loss_m,snv_m,over_m,under_m)
  names(single_omics_matrices_clean) <- c("met","gain","loss","snv","over","under")
  ### ... Storing matrices in list
  single_omics_matrices_complete <- list(met_m_na,gain_m_na,loss_m_na,snv_m_na,over_m_na,under_m_na)
  names(single_omics_matrices_complete) <- c("met","gain","loss","snv","over","under")
  
  ### ... MultiMutex omics that will be tested
  over_combinations <- list(c("met","snv"),c("met","gain"),c("met","over"),
                            c("snv","gain"),c("snv","over"),c("gain","over"),
                            c("met","snv","gain"),c("met","snv","over"),
                            c("met","gain","over"),c("snv","gain","over"),
                            c("met","snv","gain","over"))
  under_combinations <- list(c("met","snv"),c("met","loss"),c("met","under"),
                             c("snv","loss"),c("snv","under"),c("loss","under"),
                             c("met","snv","loss"),c("met","snv","under"),
                             c("met","loss","under"),c("snv","loss","under"),
                             c("met","snv","loss","under"))
  
  ### ... Mutex combinations
  o_o <- expand.grid(c("met","snv","gain","over",over_combinations),
                     c("met","snv","gain","over",over_combinations))
  o_u <- expand.grid(c("met","snv","gain","over",over_combinations),
                     c("met","snv","loss","under",under_combinations))
  u_o <- expand.grid(c("met","snv","loss","under",under_combinations),
                     c("met","snv","gain","over",over_combinations))
  u_u <- expand.grid(c("met","snv","loss","under",under_combinations),
                     c("met","snv","loss","under",under_combinations))

}else{
  
  ### ... Storing matrices in list
  single_omics_matrices_clean <- list(gain_m,loss_m,snv_m,over_m,under_m)
  names(single_omics_matrices_clean) <- c("gain","loss","snv","over","under")
  ### ... Storing matrices in list
  single_omics_matrices_complete <- list(gain_m_na,loss_m_na,snv_m_na,over_m_na,under_m_na)
  names(single_omics_matrices_complete) <- c("gain","loss","snv","over","under")
  
  ### ... MultiMutex omics that will be tested
  over_combinations <- list(c("snv","gain"),c("snv","over"),c("gain","over"),
                            c("snv","gain","over"))
  under_combinations <- list(c("snv","loss"),c("snv","under"),c("loss","under"),
                             c("snv","loss","under"))
  
  ### ... Mutex combinations
  o_o <- expand.grid(c("snv","gain","over",over_combinations),
                     c("snv","gain","over",over_combinations))
  o_u <- expand.grid(c("snv","gain","over",over_combinations),
                     c("snv","loss","under",under_combinations))
  u_o <- expand.grid(c("snv","loss","under",under_combinations),
                     c("snv","gain","over",over_combinations))
  u_u <- expand.grid(c("snv","loss","under",under_combinations),
                     c("snv","loss","under",under_combinations))
}

### ... Patients with any data (complete)
patients_complete <- colnames(gain_m_na)
# ### ... Genes with any data (complete)
genes_complete <- rownames(gain_m_na)


o_o$Set <- "O_O"
o_u$Set <- "O_U"
u_o$Set <- "U_O"
u_u$Set <- "U_U"
combinations <- rbind(o_o,o_u,u_o,u_u)
combinations <- unique(combinations)
combinations$Var1 <- unlist(lapply(combinations$Var1, paste0, collapse = "_"))
combinations$Var2 <- unlist(lapply(combinations$Var2, paste0, collapse = "_"))
combinations$Comparison <- unlist(lapply(1:nrow(combinations), function(r) return(paste0(combinations[r,]$Var1, "_VS_", combinations[r,]$Var2))))
combinations <- combinations %>%
  group_by(Comparison) %>%
  summarise(Set = paste0(Set, collapse=", "),
            Var1_m = unique(strsplit(Comparison, "_VS_")[[1]][1]),
            Var2_m = unique(strsplit(Comparison, "_VS_")[[1]][2]))
combinations <- combinations %>%
  group_by(Set) %>%
  arrange(Comparison) %>%
  mutate(subblock_id = ceiling(row_number() / 5)) %>%
  ungroup()
combinations$path <- paste0(str_replace_all(combinations$Set,", ","-"),"_", combinations$subblock_id)

### ... Possible pairs table
possible_pairs <- expand.grid(CRG = CRG_list$ensembl_gene_id,
                              Gene = gene_table[autosomic == T & protein_coding == T]$ensembl_gene_id)
gc()
possible_pairs$Pair_ID = paste0("P_",substr(possible_pairs$CRG,5,15),"_",substr(possible_pairs$Gene,5,15))
gc()
pairs_in_chunks <- split(possible_pairs$Pair_ID,ceiling(seq_along(possible_pairs$Pair_ID)/1000000))
pairs_in_chunks_df <- map_df(pairs_in_chunks,~as.data.frame(.x),.id="chunk")
possible_pairs$Chunk <- pairs_in_chunks_df$chunk
setDT(possible_pairs)
possible_pairs[, SubChunk := as.integer( floor((seq_len(.N) - 1) * 100 / .N) + 1L ), by = Chunk]
possible_pairs_arrow <- arrow_table(possible_pairs)
gc()


## 2.2. For PATHWAY MutEx ----
if(path_exists) {
  
  if(met_exists) {
    ### ... Multiomics combinations with pathways
    ### ... Mutex combinations
    o_a <- expand.grid(c("met","snv","gain","over",over_combinations),
                       "activ")
    o_d <- expand.grid(c("met","snv","gain","over",over_combinations),
                       "deactiv")
    u_a <- expand.grid(c("met","snv","loss","under",under_combinations),
                       "activ")
    u_d <- expand.grid(c("met","snv","loss","under",under_combinations),
                       "deactiv")
  }else{
    ### ... Multiomics combinations with pathways
    ### ... Mutex combinations
    o_a <- expand.grid(c("snv","gain","over",over_combinations),
                       "activ")
    o_d <- expand.grid(c("snv","gain","over",over_combinations),
                       "deactiv")
    u_a <- expand.grid(c("snv","loss","under",under_combinations),
                       "activ")
    u_d <- expand.grid(c("snv","loss","under",under_combinations),
                       "deactiv")
  }
  o_a$Set <- "O_A"
  o_d$Set <- "O_D"
  u_a$Set <- "U_A"
  u_d$Set <- "U_D"
  combinations_path <- rbind(o_a,o_d,u_a,u_d)
  combinations_path$Var1 <- unlist(lapply(combinations_path$Var1, paste0, collapse = "_"))
  combinations_path$Var2 <- unlist(lapply(combinations_path$Var2, paste0, collapse = "_"))
  combinations_path$Comparison <- unlist(lapply(1:nrow(combinations_path), function(r) return(paste0(combinations_path[r,]$Var1, "_VS_", combinations_path[r,]$Var2))))
  combinations_path <- combinations_path %>%
    group_by(Comparison) %>%
    summarise(Set = paste0(Set, collapse=", "),
              Var1_m = unique(strsplit(Comparison, "_VS_")[[1]][1]),
              Var2_m = unique(strsplit(Comparison, "_VS_")[[1]][2]))
  combinations_path <- combinations_path %>%
    group_by(Set) %>%
    arrange(Comparison) %>%
    mutate(subblock_id = ceiling(row_number() / 5)) %>%
    ungroup()
  ### ... added this line without checking
  combinations_path$path <- paste0(str_replace_all(combinations_path$Set,", ","-"),"_", combinations_path$subblock_id)
  
  ### ... Possible pairs with pathway table
  all_pathways <- rownames(path_under_m_na)
  path_possible_pairs <- expand.grid(CRG = CRG_list$ensembl_gene_id,
                                     Path = all_pathways)
  gc()
  path_possible_pairs$Pair_ID <- paste0("P_",substr(path_possible_pairs$CRG,5,15),"_",path_possible_pairs$Path)
  gc()
  path_pairs_in_chunks <- split(path_possible_pairs$Pair_ID,ceiling(seq_along(path_possible_pairs$Pair_ID)/10000))
  path_pairs_in_chunks_df <- map_df(path_pairs_in_chunks,~as.data.frame(.x),.id="chunk")
  path_possible_pairs$Chunk <- path_pairs_in_chunks_df$chunk
  setDT(path_possible_pairs)
  path_possible_pairs[, SubChunk := as.integer( floor((seq_len(.N) - 1) * 100 / .N) + 1L ), by = Chunk]
  path_possible_pairs_arrow <- arrow_table(path_possible_pairs)
  gc()
}




## 3. Modifying data ----
### ... Combining omics matrices
all_combinations <- unique(c(over_combinations,under_combinations))
combined_matrices <- lapply(seq_along(all_combinations),function(c_ind){
  cat(c_ind)
  cat("\n")
  
  matrices_to_merge_clean <- single_omics_matrices_clean[all_combinations[[c_ind]]]
  matrices_to_merge_complete <- single_omics_matrices_complete[all_combinations[[c_ind]]]
  
  patients <- lapply(matrices_to_merge_clean,colnames)
  all_patients <- unique(unlist(patients)) ### ... If there is only data for 1 omic, the NAs are removed
  
  genes <- lapply(matrices_to_merge_clean,rownames)
  intersect_genes <- Reduce(intersect,genes) ### ... Since we are using all patients, we can only use intersect genes
  
  ### ... Modifying dimensions of matrices to merge in order to match each other.
  matrices_to_merge <- lapply(matrices_to_merge_complete, function(x) x[sort(intersect_genes),sort(all_patients)])
  clean_matrix <- matrices_to_merge[[1]]
  for (i in 2:length(matrices_to_merge)) {
    ### ... Return the max value (event ~ 1) even if one of the 2 elements is a NA
    clean_matrix <- pmax(clean_matrix, matrices_to_merge[[i]], na.rm = TRUE)
  }
  if (! all(dim(clean_matrix) == dim(matrices_to_merge[[1]]))) stop("\nProblem with merged matrix dimensions")
  if (any(is.na(clean_matrix))) stop("\nProblem with NAs in clean merged matrix")
  
  ### ... Adding missing genes and patients to make complete matrix
  complete_matrix_patients <- matrix(nrow = nrow(clean_matrix),
                                     ncol = sum(patients_complete %!in% colnames(clean_matrix)),
                                     dimnames = list(rownames(clean_matrix),patients_complete[patients_complete %!in% colnames(clean_matrix)]))
  complete_matrix <- cbind(clean_matrix,complete_matrix_patients)
  complete_matrix_genes <- matrix(nrow = sum(genes_complete %!in% rownames(complete_matrix)),
                                  ncol = ncol(complete_matrix),
                                  dimnames = list(genes_complete[genes_complete %!in% rownames(complete_matrix)],colnames(complete_matrix)))
  complete_matrix <- rbind(complete_matrix,complete_matrix_genes)
  complete_matrix <- complete_matrix[genes_complete,patients_complete]
  if (! all(colnames(complete_matrix) %in% patients_complete)) stop("\nNA patients not added correctly.")
  if (! all(rownames(complete_matrix) %in% genes_complete)) stop("\nNA genes not added correctly.")
  return(list(complete = complete_matrix,
              clean = clean_matrix))})
names(combined_matrices) <- lapply(all_combinations,paste0,collapse="_")
multi_omics_matrices_clean <- lapply(combined_matrices,function(x) return(x$clean))
multi_omics_matrices_complete <- lapply(combined_matrices,function(x) return(x$complete))

### ... Lists of all clean and complete matrices
clean_matrices <- c(single_omics_matrices_clean,multi_omics_matrices_clean)
complete_matrices <- c(single_omics_matrices_complete,multi_omics_matrices_complete)

### ... Probability matrices from clean data
probability_matrices <- lapply(clean_matrices,getPM)






## 5. Saving data ----
saveRDS(probability_matrices,
        sprintf("%s/003_mutex_data/%s/all_probability_matrices_%s.rds",path,cancer_type,cancer_type))
