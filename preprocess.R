# Library of functions related to preprocessing
# Mani Subramaniyan 2026-04-29

filter_genes_by_avg_cpm <- function(counts_df, cpm_th = 10) {
  # Remove genes with an average counts per million below provided threshold
  # Inputs:
  #   counts_df - dataframe of shape: genes x samples
  #   cpm_th - threshold for counts per million
  # Outputs:
  #   counts_df - dataframe with genes with averge cpm below threshold removed
  
  
  lib_sizes <- colSums(df)
  cpm_mat <- sweep(counts_df, 2, lib_sizes, FUN = "/") * 1e6
  avg_cpm <- rowMeans(cpm_mat)
  
  return(counts_df[avg_cpm >= cpm_th, ])
  
}

filter_genes_by_cpm <- function(counts_df, sample_frac_th=0.1, cpm_th = 10) {
  # Remove genes with an average counts per million below provided threshold
  # Inputs:
  #   counts_df - dataframe of shape: genes x samples
  #   sample_frac_th - fraction of total samples that must have at a cpm of at least cpm_th
  #   cpm_th - threshold for counts per million
  # Outputs:
  #   counts_df - dataframe with genes meeting the threshold criteria
  
  
  lib_sizes <- colSums(df)
  n_samples_th = round(ncol(df) * sample_frac_th)
  cpm_mat <- sweep(counts_df, 2, lib_sizes, FUN = "/") * 1e6
  keep <- rowSums(cpm_mat > 10) > n_samples_th 
  
  return(counts_df[keep, ])
  
}


apply_vst_blind <- function(df) {
  # Apply variance stabilizing transformation without regard to conditions
  # This is useful for discovery of hidden patterns that may separate samples into
  # clusters
  col_names = names(df)
  n_samples = length(col_names)
  colData = data.frame(condition = factor(rep("all_samples", n_samples)),row.names = col_names)
  
  dds <- DESeqDataSetFromMatrix(countData=df, colData=colData, design = ~ 1)
  dds <- DESeq(dds)
  
  vsd <- vst(dds, blind=TRUE)
  
  return(assay(vsd)) # extract vst values
}