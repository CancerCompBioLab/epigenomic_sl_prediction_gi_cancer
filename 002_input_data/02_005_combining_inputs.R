## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- args[1]
path <- here::here()

### ... Libraries
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(ComplexHeatmap))
suppressPackageStartupMessages(library(grid))
suppressPackageStartupMessages(library(ggplot2))

### ... Functions
### ... Negate in function
"%!in%" <- Negate("%in%")





## 1. Loading data ----
### ... Binary matrix for: methylation, CNV gain and loss, mutations, over- and under- expression and pathways;
### ... CRG list, and gene and sample tables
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
if(path_exists){
  path_over_m <- as.matrix(fread(sprintf("%s/002_input_data/%s/Pathway/path_input_over_%s.tsv",path,cancer_type,cancer_type)) %>%
                             tibble::column_to_rownames("V1"))
  path_under_m <- as.matrix(fread(sprintf("%s/002_input_data/%s/Pathway/path_input_under_%s.tsv",path,cancer_type,cancer_type)) %>%
                              tibble::column_to_rownames("V1"))
}

CRG_list <- read.csv(sprintf("%s/002_input_data/datafiles/crgs/CRGs_dec22.csv",path))
gene_table <- as.data.table(fread(sprintf("%s/002_input_data/%s/main_gene_table_%s.tsv",path,cancer_type,cancer_type)))
sample_table <- as.data.table(fread(sprintf("%s/002_input_data/%s/main_sample_table_%s.tsv",path,cancer_type,cancer_type)))



## 2. Preparing data ----

if(met_exists) {
  ### ... Counting how many omics (N = 4) have data per each gene 
  gene_table$N_input_omics <- rowSums(gene_table[,.(gene_in_input_exp,gene_in_input_cnv,gene_in_input_met,gene_in_input_snv)])
  if(path_exists){
    gene_table$N_input_omics_path <- rowSums(gene_table[,.(gene_in_input_exp,gene_in_input_cnv,gene_in_input_met,gene_in_input_snv,gene_in_hallmarks_primary)])
  }
  
  gene_table$NA_omics <- apply(gene_table[,.(gene_in_input_exp,gene_in_input_cnv,gene_in_input_met,gene_in_input_snv)], 1, function(row) {
    c("exp","cnv","met","snv")[which(row == FALSE)] |> paste(collapse = ", ")})
  if(path_exists){
    gene_table$NA_omics_path <- apply(gene_table[,.(gene_in_input_exp,gene_in_input_cnv,gene_in_input_met,gene_in_input_snv,gene_in_hallmarks_primary)], 1, function(row) {
      c("exp","cnv","met","snv","path")[which(row == FALSE)] |> paste(collapse = ", ")
      })
  }
  
  ### ... Counting how many omics (N = 4) have data per each patient
  sample_table$N_input_omics <- rowSums(sample_table[,.(sample_in_input_exp,sample_in_input_cnv,sample_in_input_met,sample_in_input_snv)])
  if(path_exists){
    sample_table$N_input_omics_path <- rowSums(sample_table[,.(sample_in_input_exp,sample_in_input_cnv,sample_in_input_met,sample_in_input_snv,sample_in_input_hallmarks)])
  }
}else{
  ### ... Counting how many omics (N = 3) have data per each gene 
  gene_table$N_input_omics <- rowSums(gene_table[,.(gene_in_input_exp,gene_in_input_cnv,gene_in_input_snv)])
  if(path_exists){
    gene_table$N_input_omics_path <- rowSums(gene_table[,.(gene_in_input_exp,gene_in_input_cnv,gene_in_input_snv,gene_in_hallmarks_primary)])
  }
  
  gene_table$NA_omics <- apply(gene_table[,.(gene_in_input_exp,gene_in_input_cnv,gene_in_input_snv)], 1, function(row) {
    c("exp","cnv","snv")[which(row == FALSE)] |> paste(collapse = ", ")})
  
  if(path_exists){
    gene_table$NA_omics_path <- apply(gene_table[,.(gene_in_input_exp,gene_in_input_cnv,gene_in_input_snv,gene_in_hallmarks_primary)], 1, function(row) {
      c("exp","cnv","snv","path")[which(row == FALSE)] |> paste(collapse = ", ")
      })
  }
  
  ### ... Counting how many omics (N = 3) have data per each patient
  sample_table$N_input_omics <- rowSums(sample_table[,.(sample_in_input_exp,sample_in_input_cnv,sample_in_input_snv)])
  if(path_exists){
    sample_table$N_input_omics_path <- rowSums(sample_table[,.(sample_in_input_exp,sample_in_input_cnv,sample_in_input_snv,sample_in_input_hallmarks)])
  }
}

### ... Genes with data in at least 1 omics 
genes <- sort(gene_table[N_input_omics > 0]$ensembl_gene_id)

if(path_exists){
  ### ... Patients with data in at least 1 omics 
  patients <- sort(sample_table[N_input_omics_path > 0]$patient)
}else{
  ### ... Patients with data in at least 1 omics 
  patients <- sort(sample_table[N_input_omics > 0]$patient)
}



## 3. Modifying data ----
### ... For omics (genes x patients)
if(met_exists) {
  list_m <- list(met_m,gain_m,loss_m,snv_m,over_m,under_m)
  names_m <- c("met","gain","loss","snv","over","under")
}else{
  list_m <- list(gain_m,loss_m,snv_m,over_m,under_m)
  names_m <- c("gain","loss","snv","over","under")
}
complete_matrices <- lapply(list_m,function(m){
  if (any(is.na(m))) stop("\nNa values in input data.")
  dim(m)
  complete_matrix_patients <- matrix(nrow = nrow(m),
                                     ncol = sum(patients %!in% colnames(m)),
                                     dimnames = list(rownames(m),patients[patients %!in% colnames(m)]))
  dim(complete_matrix_patients)
  m <- cbind(m,complete_matrix_patients)
  dim(m)
  complete_matrix_genes <- matrix(nrow = sum(genes %!in% rownames(m)),
                                  ncol = ncol(m),
                                  dimnames = list(genes[genes %!in% rownames(m)],colnames(m)))
  dim(complete_matrix_genes)
  m <- rbind(m,complete_matrix_genes)
  dim(m)  
  if (! all(colnames(m) %in% patients)) stop("\nNA patients not added correctly.")
  if (! all(rownames(m) %in% genes)) stop("\nNA genes not added correctly.")
  m <- m[sort(rownames(m)),sort(colnames(m))]
  return(m)
})

names(complete_matrices) <- names_m

if(path_exists){
  ### ... For pathways (pathway x patients)
  path_complete_matrices <- lapply(list(path_over_m,path_under_m),function(m){
    if (any(is.na(m))) stop("\nNa values in input data.")
    dim(m)
    complete_matrix_patients <- matrix(nrow = nrow(m),
                                       ncol = sum(patients %!in% colnames(m)),
                                       dimnames = list(rownames(m),patients[patients %!in% colnames(m)]))
    dim(complete_matrix_patients)
    m <- cbind(m,complete_matrix_patients)
    dim(m)
    # complete_matrix_genes <- matrix(nrow = sum(genes %!in% rownames(m)),
    #                                 ncol = ncol(m),
    #                                 dimnames = list(genes[genes %!in% rownames(m)],colnames(m)))
    # dim(complete_matrix_genes)
    # m <- rbind(m,complete_matrix_genes)
    # dim(m)  
    if (! all(colnames(m) %in% patients)) stop("\nNA patients not added correctly.")
    # if (! all(rownames(m) %in% genes)) stop("\nNA genes not added correctly.")
    m <- m[,sort(colnames(m))]
    return(m)
  })
  
  names(path_complete_matrices) <- c("path_over","path_under")
}


## 4. Summarizing data ----
### ... Samples
if(met_exists){
  if(path_exists){
    boolean_table <- sample_table[,.(sample_in_input_snv,sample_in_input_exp,sample_in_input_cnv,sample_in_input_met,sample_in_input_hallmarks)] 
    colnames_m <- c("SNV","EXP","CNV","MET","PATH")
  }else{
    boolean_table <- sample_table[,.(sample_in_input_snv,sample_in_input_exp,sample_in_input_cnv,sample_in_input_met)] 
    colnames_m <- c("SNV","EXP","CNV","MET")
  }  
}else{
  if(path_exists){
    boolean_table <- sample_table[,.(sample_in_input_snv,sample_in_input_exp,sample_in_input_cnv,sample_in_input_hallmarks)]
    colnames_m <- c("SNV","EXP","CNV","PATH")
  }else{
    boolean_table <- sample_table[,.(sample_in_input_snv,sample_in_input_exp,sample_in_input_cnv)]
    colnames_m <- c("SNV","EXP","CNV")
  }
}
boolean_table <- as.matrix(boolean_table)
boolean_table[boolean_table == T] <- 1

# rownames(boolean_table) <- sample_table$patient
colnames(boolean_table) <- colnames_m
patient_heatmap <- Heatmap(t(boolean_table),
                           col = structure(names=c("0", "1"), c("darkgrey","black")),
                           # column_names_gp = gpar(fontsize = 1),
                           column_title = sprintf("Patient availability in %s",cancer_type),
                           name = "Available")

### ... Upset plot for patients in single omics ----
if(met_exists){
  list_patients <- list(MET = colnames(met_m),
                        CNV = colnames(gain_m),
                        SNV = colnames(snv_m),
                        EXP = colnames(over_m))
  comb_cols_m <- c("#b30749","#8507b3","#0e11c2","#0bc2de")
  row_max = 4
}else{
  list_patients <- list(CNV = colnames(gain_m),
                        SNV = colnames(snv_m),
                        EXP = colnames(over_m))
  comb_cols_m <- c("#8507b3","#0e11c2","#0bc2de")
  row_max = 3
}

mat_patients <- make_comb_mat(list_to_matrix(list_patients), mode = "intersect")

upset_patients <- UpSet(mat_patients,
                        top_annotation = upset_top_annotation(mat_patients, add_numbers = TRUE),
                        right_annotation = upset_right_annotation(mat_patients, add_numbers = TRUE),
                        set_order=1:row_max,
                        comb_col=comb_cols_m[comb_degree(mat_patients)])

### ... Upset plot for patients in multi omics ----
mat_patients_multi <- make_comb_mat(list_to_matrix(list_patients), mode = "union")

upset_patients_multi <- UpSet(mat_patients_multi,
                              top_annotation = upset_top_annotation(mat_patients_multi, add_numbers = TRUE),
                              right_annotation = upset_right_annotation(mat_patients_multi, add_numbers = TRUE),
                              set_order=1:row_max,
                              comb_col=comb_cols_m[comb_degree(mat_patients_multi)])


### ... Genes 
### ... Upset plot for genes in single omics ----
if(met_exists){
  list_genes <- list(MET = rownames(met_m), 
                     CNV = rownames(gain_m),
                     SNV = rownames(snv_m),
                     EXP = rownames(over_m),
                     `**CRG**` = CRG_list$ensembl_gene_id)
  comb_cols_m_long <- c("#b30749","#8507b3","#0e11c2","#0bc2de","#04b037")
  omics_avail <- c("MET","CNV","SNV","EXP")
  row_max_long <- 5
}else{
  list_genes <- list(CNV = rownames(gain_m),
                     SNV = rownames(snv_m),
                     EXP = rownames(over_m),
                     `**CRG**` = CRG_list$ensembl_gene_id)
  comb_cols_m_long <- c("#8507b3","#0e11c2","#0bc2de","#04b037")
  omics_avail <- c("CNV","SNV","EXP")
  row_max_long <- 4
}


mat_genes <- make_comb_mat(list_to_matrix(list_genes), mode = "intersect")

upset_genes <- UpSet(mat_genes,
                     top_annotation = upset_top_annotation(mat_genes, add_numbers = TRUE),
                     right_annotation = upset_right_annotation(mat_genes, add_numbers = TRUE),
                     set_order=1:row_max_long,
                     comb_col=comb_cols_m_long[comb_degree(mat_genes)])

### ... Upset plot for genes in multi omics ----
mat_genes_multi <- make_comb_mat(list_to_matrix(list_genes[omics_avail]), mode = "intersect")

upset_genes_multi <- UpSet(mat_genes_multi,
                           top_annotation = upset_top_annotation(mat_genes_multi, add_numbers = TRUE),
                           right_annotation = upset_right_annotation(mat_genes_multi, add_numbers = TRUE),
                           set_order=1:row_max,
                           comb_col=comb_cols_m[comb_degree(mat_genes_multi)])

### ... Upset plot for genes WITH VARIABILITY in single omics ----
if(met_exists){
  list_genes_variable <- list(MET = rownames(met_m)[rowSums(met_m) > 0 & rowSums(met_m) < ncol(met_m)],
                              GAIN = rownames(gain_m)[rowSums(gain_m) > 0 & rowSums(gain_m) < ncol(gain_m)],
                              LOSS = rownames(loss_m)[rowSums(loss_m) > 0 & rowSums(loss_m) < ncol(loss_m)],
                              SNV = rownames(snv_m)[rowSums(snv_m) > 0 & rowSums(snv_m) < ncol(snv_m)],
                              OVER = rownames(over_m)[rowSums(over_m) > 0 & rowSums(over_m) < ncol(over_m)],
                              UNDER = rownames(under_m)[rowSums(under_m) > 0 & rowSums(under_m) < ncol(under_m)])
  comb_cols_m_longer <- c("#b30749","#8507b3","#0e11c2","#0bc2de","#04b037","#a1ed3e")
  row_max_longer <- 6
}else{
  list_genes_variable <- list(GAIN = rownames(gain_m)[rowSums(gain_m) > 0 & rowSums(gain_m) < ncol(gain_m)],
                              LOSS = rownames(loss_m)[rowSums(loss_m) > 0 & rowSums(loss_m) < ncol(loss_m)],
                              SNV = rownames(snv_m)[rowSums(snv_m) > 0 & rowSums(snv_m) < ncol(snv_m)],
                              OVER = rownames(over_m)[rowSums(over_m) > 0 & rowSums(over_m) < ncol(over_m)],
                              UNDER = rownames(under_m)[rowSums(under_m) > 0 & rowSums(under_m) < ncol(under_m)])
  comb_cols_m_longer <- c("#8507b3","#0e11c2","#0bc2de","#04b037","#a1ed3e")
  row_max_longer <- 5
}

mat_genes_variable <- make_comb_mat(list_to_matrix(list_genes_variable), mode = "intersect")

upset_genes_variable <- UpSet(mat_genes_variable,
                              top_annotation = upset_top_annotation(mat_genes_variable, add_numbers = TRUE),
                              right_annotation = upset_right_annotation(mat_genes_variable, add_numbers = TRUE),
                              set_order=1:row_max_longer,
                              comb_col=comb_cols_m_longer[comb_degree(mat_genes_variable)])



## 5. Saving data ----
ggsave(sprintf("%s/003_mutex_data/%s/mutex_patient_upset_plot_%s.png",path,cancer_type,cancer_type),
       grid.grabExpr(draw(upset_patients)),
       width=10,
       height=4)

ggsave(sprintf("%s/003_mutex_data/%s/mutex_multi_patient_upset_plot_%s.png",path,cancer_type,cancer_type),
       grid.grabExpr(draw(upset_patients_multi)),
       width=10,
       height=4)

ggsave(sprintf("%s/003_mutex_data/%s/mutex_gene_upset_plot_%s.png",path,cancer_type,cancer_type),
       grid.grabExpr(draw(upset_genes)),
       width=10,
       height=4)

ggsave(sprintf("%s/003_mutex_data/%s/mutex_multi_gene_upset_plot_%s.png",path,cancer_type,cancer_type),
       grid.grabExpr(draw(upset_genes_multi)),
       width=10,
       height=4)

ggsave(sprintf("%s/003_mutex_data/%s/mutex_gene_variability_upset_plot_%s.png",path,cancer_type,cancer_type),
       grid.grabExpr(draw(upset_genes_variable)),
       width=20,
       height=4)

png(sprintf("%s/002_input_data/%s/heatmap_patient_availability_%s.png",path,cancer_type,cancer_type),
    width = 1500, height = 700,res = 200)
draw(patient_heatmap)
dev.off()

write.table(sample_table,
            sprintf("%s/002_input_data/%s/main_sample_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(gene_table,
            sprintf("%s/002_input_data/%s/main_gene_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)

if(met_exists){
  fwrite(complete_matrices$met,
         sprintf("%s/002_input_data/%s/met_complete_bm_%s.tsv",path,cancer_type,cancer_type),
         sep = "\t", quote = FALSE, row.names = TRUE)
}

fwrite(complete_matrices$gain,
       sprintf("%s/002_input_data/%s/gain_complete_bm_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)

fwrite(complete_matrices$loss,
       sprintf("%s/002_input_data/%s/loss_complete_bm_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)

fwrite(complete_matrices$snv,
       sprintf("%s/002_input_data/%s/snv_complete_bm_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)

fwrite(complete_matrices$over,
       sprintf("%s/002_input_data/%s/over_complete_bm_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)

fwrite(complete_matrices$under,
       sprintf("%s/002_input_data/%s/under_complete_bm_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
if(path_exists){
  fwrite(path_complete_matrices$path_under,
       sprintf("%s/002_input_data/%s/path_under_complete_bm_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
  
  fwrite(path_complete_matrices$path_over,
       sprintf("%s/002_input_data/%s/path_over_complete_bm_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
}