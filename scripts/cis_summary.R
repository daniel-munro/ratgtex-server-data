# Single-modality and joint summaries share a schema. Keep statistics as text
# so reading and writing them adds no rounding to the upstream results.
suppressPackageStartupMessages(library(tidyverse))

analysis <- snakemake@wildcards$modality
tissues <- snakemake@params$tissues
genes <- read_tsv(snakemake@input$genes, col_types = cols(
  gene_id = "c", strand = "c", tss = "i", .default = "-"
))
alleles <- read_tsv(
  snakemake@input$alleles, col_names = c("variant_id", "ref", "alt"), col_types = "ccc"
)

by_tissue <- function(paths) {
  map2(paths, tissues, function(path, tissue_id) {
    read_tsv(path, col_types = cols(.default = "c")) |>
      mutate(tissue = tissue_id)
  }) |> list_rbind()
}

if (analysis == "expression") {
  afc <- by_tissue(snakemake@input$afc) |>
    select(tissue, phenotype_id = pid, variant_id = sid, log2_afc = log2_aFC)
}

summarize_cis <- function(paths, result_columns, output) {
  data <- by_tissue(paths) |>
    mutate(
      modality = str_split_i(phenotype_id, fixed("~"), 1),
      gene_id = if (snakemake@params$grouped) group_id else str_remove(phenotype_id, "^[^~]+~")
    ) |>
    separate_wider_delim(
      variant_id, ":", names = c("chromosome", "position"), cols_remove = FALSE
    ) |>
    left_join(genes, by = "gene_id", relationship = "many-to-one") |>
    mutate(tss_distance = as.integer(position) - tss,
           tss_distance = if_else(strand == "+", tss_distance, -tss_distance)) |>
    left_join(alleles, by = "variant_id", relationship = "many-to-one") |>
    select(
      tissue, modality, gene_id, phenotype_id, variant_id, chromosome, position,
      ref, alt, af, start_distance, end_distance, tss_distance, num_var,
      pval_nominal, slope, slope_se, pval_beta, all_of(result_columns)
    )
  stopifnot(!anyNA(data[c("gene_id", "tss_distance", "ref", "alt")]))
  if (analysis != "cross_modality") stopifnot(all(data$modality == analysis))
  if (analysis == "expression") {
    data <- left_join(data, afc, by = c("tissue", "phenotype_id", "variant_id"),
                      relationship = "one-to-one")
  }
  write_tsv(data, output)
}

summarize_cis(snakemake@input$cis_qtl, c("qval", "pval_nominal_threshold"), snakemake@output$top)
summarize_cis(snakemake@input$cis_indep, "rank", snakemake@output$independent)
