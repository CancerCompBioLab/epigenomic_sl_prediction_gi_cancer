## 0. INPUT ARGUMENTS --------------------------------------------------------------------------------------------------
parse_args <- function(args, defaults = list(), required = character()) {
  keys <- sub("^--", "", args[grepl("^--", args)])
  values <- args[match(paste0("--", keys), args) + 1]
  
  is_flag <- grepl("^--", values) | is.na(values)
  values[is_flag] <- TRUE
  
  params <- as.list(setNames(values, keys))
  
  # apply defaults
  for (name in names(defaults)) {
    if (!(name %in% names(params))) {
      params[[name]] <- defaults[[name]]
    }
  }
  
  # required check
  missing <- setdiff(required, names(params))
  if (length(missing) > 0) {
    stop(paste("Missing required arguments:", paste(missing, collapse = ", ")), call. = FALSE)
  }
  params
}


## 1. READ FILES -------------------------------------------------------------------------------------------------------
read_expr_matrix <- function(filepath) {
  fread(filepath) %>% dplyr::rename(ENSEMBL = V1) %>% as.matrix()
  }

to_long <- function(data, value_col) {
  data %>% as.data.frame() %>% pivot_longer(cols = starts_with("TCGA"), names_to = "Sample", values_to = value_col) %>%
    mutate(across(all_of(value_col), as.numeric))
  }

# expr_subset <- function(data, condition) {
#   data %>% filter({{condition}}) %>% select(ENSEMBL, Sample, expr) %>% pivot_wider(names_from = Sample,
#                                                                                    values_from = expr)
#   }

get_pairwise_stats <- function(data, group_var) {
  
  data %>% mutate(expr = as.numeric(expr)) %>% 
    pairwise_wilcox_test(reformulate(group_var, response = "expr"), p.adjust.method = "holm") %>%
    add_xy_position(x = rlang::as_name(rlang::ensym(group_var))) %>%
    mutate(plot.pval = case_when(p.adj <= 2.2e-16 ~ "<2.2e-16",
                                 TRUE ~ scales::label_scientific(digits = 2)(p.adj)))
  }

make_expr_matrix <- function(data, condition) {
  
  data %>% filter({{ condition }}) %>% select(ENSEMBL, Sample, expr) %>% pivot_wider(names_from = Sample,
                                                                                     values_from = expr)
  }

## 2. DEA --------------------------------------------------------------------------------------------------------------
deaexpr_wcoxtest <- function(group0, groupcomp, method = "standard"){
  
  group0 <- group0 %>% as.data.frame() %>%
    pivot_longer(cols = starts_with("TCGA"), names_to = "Sample", values_to = "expr") %>%
    mutate(expr = as.numeric(expr)) %>% add_count(ENSEMBL, name = "nGenes") %>% filter(nGenes >= 8)
  
  groupcomp <- groupcomp %>% as.data.frame() %>% 
    pivot_longer(cols = starts_with("TCGA"), names_to = "Sample", values_to = "expr") %>%
    mutate(expr = as.numeric(expr)) %>% add_count(ENSEMBL, name = "nGenes") %>% filter(nGenes >= 8)
  
  genes <- sort(intersect(group0$ENSEMBL, groupcomp$ENSEMBL))
  
  group0 <- group0[,1:3] %>% dplyr::filter(ENSEMBL %in% genes) %>% 
    pivot_wider(values_from = expr, values_fill = 0, names_from = Sample, names_glue = "{Sample}_0")
  
  groupcomp <- groupcomp[,1:3] %>% dplyr::filter(ENSEMBL %in% genes) %>%
    pivot_wider(values_from = expr, values_fill = 0, names_from = Sample, names_glue = "{Sample}_1")
  
  count_norm <- full_join(group0, groupcomp) %>% tibble::column_to_rownames("ENSEMBL")
  count_norm <- count_norm[rowSums(is.na(count_norm)) < ncol(count_norm), ]
  # count_norm2 <- count_norm %>% mutate_all(~replace(., is.na(.), 0))
  
  group <- factor(c(rep(0, ncol(group0)-1), rep(1, ncol(groupcomp)-1)))
  
  if (method == "raw") {
    y <- edgeR::DGEList(counts = count_norm, group = group)
    keep <- edgeR::filterByExpr(y)
    
    ### ... Perform TMM normalization and transfer to CPM
    y <- edgeR::calcNormFactors(y[keep, keep.lib.sizes = FALSE])
    
    count_norm <- edgeR::cpm(y) %>%
      as.data.frame()
  }
  
  # table(group)
  # levels(group)
  # ncol(group0) - 1
  # ncol(groupcomp) - 1
  
  # pvalues <- sapply(1:nrow(count_norm), function(i){
  #   data <- cbind.data.frame(gene = count_norm[i,] %>% t() %>% as.numeric(), group)
  #   
  #   p <- wilcox.test(gene ~ group, data)$p.value
  #   return(p)})
  
  
  pvalues <- sapply(seq_len(nrow(count_norm)), function(i){
    df <- data.frame(gene = as.numeric(count_norm[i, ]), group = group) %>% tidyr::drop_na(gene)
    
    if (length(unique(df$group)) < 2) {
      return(NA_real_)
      }
    
    suppressWarnings(wilcox.test(gene ~ group, data = df, exact = FALSE)$p.value)
    })
  
  
  dea_results <- data.frame(
    Gene1 = rownames(count_norm),
    logFC = log2(rowMeans(dplyr::select(count_norm, any_of(colnames(groupcomp))), na.rm = T)
                 /rowMeans(dplyr::select(count_norm, any_of(colnames(group0))), na.rm = T)),
    PValue = pvalues,
    FDR = p.adjust(pvalues, method = "fdr"),
    Nsamples_wt = ncol(group0)-1,
    Nsamples_event = ncol(groupcomp)-1) %>%
    tibble::remove_rownames()
  
  return(dea_results)
}


volcanoplot <- function(data, pointsize = 0.6, xlim_up = 5, xlim_dw = -5, ptitle = "", color1, color2,
                        logfc_cutoff = 0.05, fdr_cutoff = 0.01, facet = "no") {
  
  # plotdata <- data %>% mutate(dfcolors = case_when(logFC < -logfc_cutoff & FDR < fdr_cutoff  ~ color2,
  #                                                  logFC >  logfc_cutoff & FDR < fdr_cutoff ~ color1,
  #                                                  TRUE ~ "grey80"))
  
  plotdata <- data %>%
    mutate(Direction = case_when(logFC >  logfc_cutoff & FDR < fdr_cutoff ~ "Tumor",
                                 logFC < -logfc_cutoff & FDR < fdr_cutoff ~ "Normal",
                                 TRUE                                     ~ "Not significant"))
  
  # plotcols <- unique(plotdata$dfcolors)
  # names(plotcols) <- plotcols
  
  p <- ggplot(plotdata, # %>% filter(logFC < 5 & logFC > -5),
              aes(logFC, -log10(FDR), colour = Direction)) +
    geom_point_rast(alpha = 0.5, size = pointsize) +
    geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), colour = "grey70", linetype = 2) +
    geom_hline(yintercept = -log10(fdr_cutoff), colour = "grey70", linetype = 2) +
    # scale_colour_manual(values = plotcols) +
    scale_colour_manual(values = c("Tumor" = color1,  "Normal" = color2, "Not significant" = "grey80"),
                        breaks = c("Tumor", "Normal"),
                        name = "Direction") +
    # coord_cartesian(xlim = c(xlim_dw, xlim_up)) +
    labs(title = ptitle, x = expression(log[2]~FC), y = expression(-log[10]~FDR)) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          legend.position = "top",
          axis.title = element_text(face = "bold"))
  
  if (facet == "yes") {
    p <- p + facet_wrap(~comp)
  }
  
  p
}



save_png <- function(plot, filename,
                     width = 6,
                     height = 5,
                     dpi = 300) {
  
  ggplot2::ggsave(filename = filename, plot = plot, width = width, height = height, dpi = dpi, units = "in", bg = "white")
  
  cat("Exists:", file.exists(filename), "\n")
  
  if (file.exists(filename)) {
    print(file.info(filename)[, c("size", "mtime")])
  }
}

# 
# save_png <- function(plot, filename, width = 1800, height = 1400, res = 300) {
#   png(filename, width = width, height = height, res = res)
#   
#   print(plot)
#   
#   dev.off()
#   }

# save_png <- function(plot, filename,
#                      width = 1800,
#                      height = 1400,
#                      res = 300) {
#   
#   png(filename, width = width,
#       height = height,
#       res = res)
#   
#   tryCatch({
#     plot
#     # print(plot)
#     
#     cat("Rendered OK\n")
#   }, error = function(e) {
#     cat("Plot rendering failed:\n")
#     print(e)
#   })
#   
#   dev.off()
#   
#   cat("Exists:", file.exists(filename), "\n")
#   
#   if (file.exists(filename)) {
#     print(file.info(filename)[c("size", "mtime")])
#   }
# }

