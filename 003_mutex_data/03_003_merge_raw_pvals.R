## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- args[1]
set <- args[2]
pair <- args[3] # OMICS or PATH
# omics_set <- args[3] # "O_O" / "O_U" / "O_O, O_U" / "U_O" / "U_U" / "U_O, U_U" / "O_O, U_O" / "O_U, U_U" / "O_O, O_U, U_O, U_U"
# path_set <- args[4] # "O_A" / "O_D" / "U_A" / "U_D" / "O_A, U_A" / "O_D, U_D"
path <- here::here()
path <- gsub("/000_scripts","",path)

### ... Libraries
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(arrow))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(data.table))

### ... Helper function
# Convierte factores a character para evitar conflictos de tipo
# dictionary<int16> vs dictionary<int32> al usar arrow_table()
factors_to_character <- function(df) {
  df[] <- lapply(df, function(x) if (is.factor(x)) as.character(x) else x)
  df
}




## 1. Loading data ----
if(pair == "OMICS"){
  possible_pairs_arrow <- arrow_table(read_parquet(sprintf("%s/003_mutex_data/%s/possible-pairs_%s.parquet",path,cancer_type,cancer_type)))
  max_chunks <- 14
}else if(pair == "PATH"){
  possible_pairs_arrow <- arrow_table(read_parquet(sprintf("%s/003_mutex_data/%s/possible-pairs_%s_path.parquet",path,cancer_type,cancer_type)))
  max_chunks <- 4
}
possible_pairs <- collect(possible_pairs_arrow)
possible_pairs <- factors_to_character(possible_pairs)





## 2. Modifying data ----

### ... Merge all set files together
set <- str_replace_all(set,", ","-")
message("\nMerging set: ",set)

### ... Retrieving all repos per set
block_repos_list <- list.files(sprintf("%s/003_mutex_data/%s/mutex_chunks", path, cancer_type), pattern = paste0("mutex_pvals_",set, "_"))
if(any(which(block_repos_list == sprintf("mutex_pvals_%s_%s",set,cancer_type)))){
  block_repos_list <- block_repos_list[-which(block_repos_list == sprintf("mutex_pvals_%s_%s",set,cancer_type))]
}

### ... Setting main repo name
block_repo <- file.path(sprintf("%s/003_mutex_data/%s/mutex_chunks", path, cancer_type), paste0("mutex_pvals_", set, "_", cancer_type))

### ... Creating directory
if (!dir.exists(block_repo)) {
  dir.create(block_repo)}





## 3. Processing and storing data ----

### ... Collect all chunks and load in memory
all_chunks <- lapply(1:max_chunks,function(chunk){
  gc()
  st <- Sys.time()
  message("\nLoading chunk:\n")
  message(chunk)
  chunk_name <- sprintf("Chunk=%s/part-0.parquet",chunk)
  chunk_block <- pbapply::pblapply(block_repos_list,function(sub_block){
    df <- read_parquet(sprintf("%s/003_mutex_data/%s/mutex_chunks/%s/%s",
                               path, cancer_type,sub_block,chunk_name))
    df <- factors_to_character(df)
    arrow_table(df)
  })
  message("Loaded")
  possible_pairs_chunk <- possible_pairs[possible_pairs$Chunk==chunk,]
  possible_pairs_chunk$Chunk <- as.integer(possible_pairs_chunk$Chunk)
  possible_pairs_chunk <- arrow_table(possible_pairs_chunk)
  chunk_block <- Reduce(full_join,chunk_block)
  chunk_block <- left_join(possible_pairs_chunk,chunk_block)
  big_t <- collect(chunk_block)
  message("Collected")
  en <- Sys.time()
  message(en-st)
  return(big_t)
})
gc()

### ... Bind all pairs
set_pvals <- rbindlist(all_chunks, use.names = TRUE, fill = TRUE)
gc()





## 4. Storing ----
fwrite(set_pvals,
       sprintf("%s/all_pvals.tsv", block_repo),
       sep="\t",
       row.names = F,
       quote = F)
gc()
rm(all_chunks)
set_pvals <- arrow_table(set_pvals)
gc()
pq_start <- Sys.time()
write_dataset(
  set_pvals,
  path = block_repo,
  partitioning = "SubChunk",
  format = "parquet")
gc()
pq_end <- Sys.time()
cat("Writing parquet time")
cat(pq_end - pq_start)
