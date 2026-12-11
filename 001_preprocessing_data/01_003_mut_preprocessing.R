## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- args[1]
path <- here::here()
data_path <- file.path(path, "data")

### ... Primary samples code
primary_sample_code <- if (cancer_type != "LAML") 01 else 03

### ... Libraries
suppressPackageStartupMessages(library(maftools))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(data.table))

### ... Creating specific directory
if (!file.exists(sprintf("%s/001_preprocessed_data/%s/Mutations",path,cancer_type))){
  dir.create(sprintf("%s/001_preprocessed_data/%s/Mutations",path,cancer_type))}

### ... Functions
### ... Negate in function
"%!in%" <- Negate("%in%")

### ... From https://rdrr.io/bioc/maftools/src/R/oncomatrix.R#sym-createOncoMatrix
### ... Adapted to work with ensembl gene ids instead of gene symbols
createOncoMatrix = function(subMaf, m, g, chatty = TRUE, add_missing = FALSE){
  
  if(is.null(g)){
    stop("Please provide at least two genes!")
  }
  
  ### ... Changed (subset outside function, since query does not work inside here)
  # subMaf = subsetMaf(
  #   maf = m, 
  #   genes = g, 
  #   includeSyn = FALSE, 
  #   mafObj = FALSE)
  
  if(nrow(subMaf) == 0){
    if(add_missing){
      numericMatrix = matrix(data = 0, nrow = length(g), ncol = length(levels(getSampleSummary(x = m)[,Tumor_Sample_Barcode])))
      rownames(numericMatrix) = g
      colnames(numericMatrix) = levels(getSampleSummary(x = m)[,Tumor_Sample_Barcode])
      
      oncoMatrix = matrix(data = "", nrow = length(g), ncol = length(levels(getSampleSummary(x = m)[,Tumor_Sample_Barcode])))
      rownames(oncoMatrix) = g
      colnames(oncoMatrix) = levels(getSampleSummary(x = m)[,Tumor_Sample_Barcode])
      
      vc = c("")
      names(vc) = 0
      
      return(list(oncoMatrix = oncoMatrix, numericMatrix = numericMatrix, vc = vc))
    }else{
      return(NULL)
    }
  }
  
  if(add_missing){
    ### ... Changed
    # subMaf[, Hugo_Symbol := factor(x = Hugo_Symbol, levels = g)]
    subMaf[, Gene := factor(x = Gene, levels = g)]
  }
  
  cnv_events = c(c("Amp", "Del"), 
                 as.character(subMaf[Variant_Type == "CNV"][, .N, Variant_Classification][, Variant_Classification]))
  cnv_events = unique(cnv_events)
  
  ### ... Changed
  # oncomat = data.table::dcast(data = subMaf[,.(Hugo_Symbol, Variant_Classification, Tumor_Sample_Barcode)], formula = Hugo_Symbol ~ Tumor_Sample_Barcode,
  oncomat = data.table::dcast(data = subMaf[,.(Gene, Variant_Classification, Tumor_Sample_Barcode)], formula = Gene ~ Tumor_Sample_Barcode,
                              fun.aggregate = function(x, cnv = cnv_events){
                                #x = unique(as.character(x)) #>=2 distinct variant classification = Multi_Hit
                                x = as.character(x) # >= 2 same/distinct variant classification = Multi_Hit See #347
                                xad = x[x %in% cnv]
                                xvc = x[!x %in% cnv]
                                
                                if(length(xvc)>0){
                                  xvc = ifelse(test = length(xvc) > 1, yes = 'Multi_Hit', no = xvc)
                                }
                                
                                x = ifelse(test = length(xad) > 0, yes = paste(xad, xvc, sep = ';'), no = xvc)
                                x = gsub(pattern = ';$', replacement = '', x = x)
                                x = gsub(pattern = '^;', replacement = '', x = x)
                                return(x)
                              } , value.var = 'Variant_Classification', fill = '', drop = FALSE)
  
  #convert to matrix
  data.table::setDF(oncomat)
  ### ... Changed
  # rownames(oncomat) = oncomat$Hugo_Symbol
  rownames(oncomat) = oncomat$Gene
  oncomat = as.matrix(oncomat[,-1, drop = FALSE])
  
  variant.classes = as.character(unique(subMaf[,Variant_Classification]))
  variant.classes = c('',variant.classes, 'Multi_Hit')
  names(variant.classes) = 0:(length(variant.classes)-1)
  
  #Complex variant classes will be assigned a single integer.
  vc.onc = unique(unlist(apply(oncomat, 2, unique)))
  vc.onc = vc.onc[!vc.onc %in% names(variant.classes)]
  names(vc.onc) = rep(as.character(as.numeric(names(variant.classes)[length(variant.classes)])+1), length(vc.onc))
  variant.classes2 = c(variant.classes, vc.onc)
  
  oncomat.copy <- oncomat
  #Make a numeric coded matrix
  for(i in 1:length(variant.classes2)){
    oncomat[oncomat == variant.classes2[i]] = names(variant.classes2)[i]
  }
  
  #If maf has only one gene
  if(nrow(oncomat) == 1){
    mdf  = t(matrix(as.numeric(oncomat)))
    rownames(mdf) = rownames(oncomat)
    colnames(mdf) = colnames(oncomat)
    return(list(oncoMatrix = oncomat.copy, numericMatrix = mdf, vc = variant.classes))
  }
  
  #convert from character to numeric
  mdf = as.matrix(apply(oncomat, 2, function(x) as.numeric(as.character(x))))
  rownames(mdf) = rownames(oncomat.copy)
  
  
  #If MAF file contains a single sample, simple sorting is enuf.
  if(ncol(mdf) == 1){
    sampleId = colnames(mdf)
    mdf = as.matrix(mdf[order(mdf, decreasing = TRUE),])
    colnames(mdf) = sampleId
    
    oncomat.copy = as.matrix(oncomat.copy[rownames(mdf),])
    colnames(oncomat.copy) = sampleId
    
    return(list(oncoMatrix = oncomat.copy, numericMatrix = mdf, vc = variant.classes))
  } else{
    #Sort by rows as well columns if >1 samples present in MAF
    #Add total variants per gene
    mdf = cbind(mdf, variants = apply(mdf, 1, function(x) {
      length(x[x != "0"])
    }))
    #Sort by total variants
    mdf = mdf[order(mdf[, ncol(mdf)], decreasing = TRUE), ]
    #colnames(mdf) = gsub(pattern = "^X", replacement = "", colnames(mdf))
    nMut = mdf[, ncol(mdf)]
    
    mdf = mdf[, -ncol(mdf)]
    
    mdf.temp.copy = mdf #temp copy of original unsorted numeric coded matrix
    
    mdf[mdf != 0] = 1 #replacing all non-zero integers with 1 improves sorting (& grouping)
    tmdf = t(mdf) #transposematrix
    mdf = t(tmdf[do.call(order, c(as.list(as.data.frame(tmdf)), decreasing = TRUE)), ]) #sort
    
    mdf.temp.copy = mdf.temp.copy[rownames(mdf),] #organise original matrix into sorted matrix
    mdf.temp.copy = mdf.temp.copy[,colnames(mdf)]
    mdf = mdf.temp.copy
    
    #organise original character matrix into sorted matrix
    oncomat.copy <- oncomat.copy[,colnames(mdf)]
    oncomat.copy <- oncomat.copy[rownames(mdf),]
    
    return(list(oncoMatrix = oncomat.copy, numericMatrix = mdf, vc = variant.classes, cnvc = cnv_events))
  }
}





## 1. Loading data ----
### ... MAF, expression data summary
maf <- read.maf(readRDS(sprintf("%s/datasets/TCGA_v38/%s/SNV/%s_TCGA_filtered_snv.maf.RDS",
                                data_path,cancer_type,cancer_type)))

genexp_gene_table <- as.data.table(read.delim(sprintf("%s/001_preprocessed_data/%s/Expression/gene_table_%s.tsv",
                                                      path,cancer_type,cancer_type)))



## 2. Preparing data ----

### ... Adding sample code to SE object (Primary)
maf@clinical.data$primary_sample_code <- as.numeric(substr(maf@clinical.data$Tumor_Sample_Barcode,14,15))

### ... Retrieving gene symbol - ensembl id table
gene_name_id_table <- unique(rbind(maf@data[,.(Hugo_Symbol,Gene)],maf@maf.silent[,.(Hugo_Symbol,Gene)]))

### ... Removing "Unknown" gene
gene_name_id_table <- gene_name_id_table[Hugo_Symbol != "Unknown"]

if (any(duplicated(gene_name_id_table$Gene))) stop("\nDuplicated ensembl ids in raw maf file.")
if (any(mafSummary(maf)$gene.summary$Hugo_Symbol[mafSummary(maf)$gene.summary$Hugo_Symbol != "Unknown"] %!in% 
        gene_name_id_table$Hugo_Symbol)) stop("\nProblem with gene names in raw maf file.")
if (! all(maf@gene.summary$Hugo_Symbol %in% mafSummary(maf)$gene.summary$Hugo_Symbol)) stop("\nProblem with gene names in raw maf file.")

### ... Samples of interest
primary_barcodes <- maf@clinical.data$Tumor_Sample_Barcode[maf@clinical.data$primary_sample_code == primary_sample_code]

### ... Genes of interest: autosomic, protein-coding
all_genes <- gene_name_id_table$Gene

if (! all(all_genes %in% genexp_gene_table$ensembl_gene_id)) stop("\nNot all genes are found in expression data.")

autosomic_genes <- all_genes[all_genes %in% genexp_gene_table[autosomic == T]$ensembl_gene_id]
coding_genes <- all_genes[all_genes %in% genexp_gene_table[protein_coding == T]$ensembl_gene_id]



## 3. Modifying data ----

### ... Subsetting data (query does not work inside createOncoMatrix function)
primary_maf <- subsetMaf(maf, 
                         tsb = primary_barcodes)

primary_maf_forOM <- subsetMaf(primary_maf,
                               query = "Gene %in% intersect(autosomic_genes,coding_genes)",
                               includeSyn = F,
                               mafObj = F)



### ... Creating matrix
### ... Important: add_missing = T adds missing genes (input genes not in @data object) with 0s
complete_om <- createOncoMatrix(
  subMaf = primary_maf_forOM,
  m = primary_maf,
  g = intersect(autosomic_genes,coding_genes),
  add_missing = T)

oncomatrix <- complete_om$numericMatrix
oncomatrix_string <- complete_om$oncoMatrix

### ... Adding missing patients (without any variant) if any
if (any(primary_barcodes %!in% colnames(oncomatrix))){
  bc <- primary_barcodes[primary_barcodes %!in% colnames(oncomatrix)]
  wt_mat <- matrix(0,
                   ncol = length(bc), nrow = nrow(oncomatrix),
                   dimnames = list(rownames(oncomatrix), bc))
  oncomatrix <- cbind(oncomatrix,wt_mat)
  oncomatrix_string <- cbind(oncomatrix_string,wt_mat)
}

if (! all(sort(rownames(oncomatrix)) == sort(intersect(autosomic_genes,coding_genes)))) stop("Genes problem in oncomatrix.")
if (any(all_genes[all_genes %!in% intersect(autosomic_genes,coding_genes)] %in%
        rownames(oncomatrix))) stop("Genes problem in oncomatrix.")
if (! all(sort(colnames(oncomatrix)) == sort(primary_barcodes))) stop("Primary samples problem in oncomatrix.")

### ... Changing column names (sample barcodes to patient barcodes)
colnames(oncomatrix) <- substr(colnames(oncomatrix),1,12)
colnames(oncomatrix_string) <- substr(colnames(oncomatrix_string),1,12)



## 4. Summarizing data ----
### ... Samples
### ... Table of unique samples and characteristics
sample_table <- data.table(patient = unique(substr(maf@clinical.data$Tumor_Sample_Barcode,1,12)))
sample_table$primary_sample_snv <- primary_barcodes[match(sample_table$patient,substr(primary_barcodes,1,12))]

if (! all(sort(primary_barcodes) == sort(sample_table$primary_sample_snv))) stop("Problem with primary samples.")

### ... Genes
### ... Table of unique genes and characteristics
### ... Subsetting gene table from expression since all mut genes are contained there
gene_table <- genexp_gene_table[ensembl_gene_id %in% all_genes][,.(ensembl_gene_id,gene_name,hgnc_id,autosomic,protein_coding)]
gene_table$gene_in_raw_snv <- gene_table$ensembl_gene_id %in% all_genes
if (! all(sort(all_genes) == sort(gene_table$ensembl_gene_id))) stop("\nProblem preprocessing primary sample genes.")

gene_table$gene_in_preproc_snv <- gene_table$ensembl_gene_id %in% rownames(oncomatrix)
if (! all(sort(rownames(oncomatrix)) == sort(gene_table[gene_in_preproc_snv == T]$ensembl_gene_id))) stop("\nProblem preprocessing primary sample genes.")
if (any(gene_table[gene_in_preproc_snv == T]$ensembl_gene_id %in% all_genes[all_genes %!in% rownames(oncomatrix)])) stop("\nProblem preprocessing primary samples.")



## 5. Saving data ----
fwrite(oncomatrix,
       sprintf("%s/001_preprocessed_data/%s/Mutations/snv_oncomatrix_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)

fwrite(oncomatrix_string,
       sprintf("%s/001_preprocessed_data/%s/Mutations/snv_string_oncomatrix_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)

png(sprintf("%s/001_preprocessed_data/%s/Mutations/oncoplot_%s.png",path,cancer_type,cancer_type),
    width=4500,
    height=2600,res = 350)

oncoplot(primary_maf,
         top = 40,
         titleText = paste0("Oncomatrix for primary mutations in ",cancer_type,". Only showing top 40 mutated genes."))

dev.off()

write.table(sample_table,
            sprintf("%s/001_preprocessed_data/%s/Mutations/sample_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(gene_table,
            sprintf("%s/001_preprocessed_data/%s/Mutations/gene_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)