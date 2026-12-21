# Process and aggregate xQTL results from tensorQTL

suppressPackageStartupMessages(library(tidyverse))

load_assoc_ungrouped <- function(tensorqtl_out) {
  read_tsv(tensorqtl_out, col_types = "ci----c----cccc-ccc") |>
    mutate(gene_id = str_remove(phenotype_id, "^[^~]+~"))
}

load_assoc_grouped <- function(tensorqtl_out) {
  read_tsv(tensorqtl_out, col_types = "ci----c----cccc-cc-cc") |>
    rename(gene_id = group_id)
}

load_indep_ungrouped <- function(tensorqtl_out) {
  read_tsv(tensorqtl_out, col_types = "ci----c----cccc-ci") |>
    mutate(gene_id = str_remove(phenotype_id, "^[^~]+~"))
}

load_indep_grouped <- function(tensorqtl_out) {
  read_tsv(tensorqtl_out, col_types = "ci----c----cccc-cc-i") |>
    rename(gene_id = group_id)
}

tissues <- snakemake@params$tissues
modality <- snakemake@wildcards$modality
load_assoc <- if (snakemake@params$grouped) load_assoc_grouped else load_assoc_ungrouped
load_indep <- if (snakemake@params$grouped) load_indep_grouped else load_indep_ungrouped

genes <- read_tsv(
  snakemake@input$genes,
  col_types = cols(geneId = "c", strand = "c", tss = "i", .default = "-")
) |>
  rename(gene_id = geneId)

alleles <- read_tsv(
  snakemake@input$alleles,
  col_types = "ccc",
  col_names = c("variant_id", "ref", "alt")
)

top_assoc <- tibble(tissue = tissues, path = snakemake@input$cis_qtl) |>
  reframe(
    load_assoc(path),
    .by = tissue
  ) |>
  separate(
    variant_id, c("chrom", "pos"), sep = ":", convert = TRUE, remove = FALSE
  ) |>
  left_join(genes, by = "gene_id", relationship = "many-to-one") |>
  mutate(tss_distance = if_else(strand == "+", pos - tss, tss - pos)) |>
  left_join(alleles, by = "variant_id", relationship = "many-to-one") |>
  select(
    tissue, phenotype_id, gene_id, num_var, variant_id, chrom, pos, ref, alt,
    af, tss_distance, pval_nominal, slope, slope_se, pval_beta, qval,
    pval_nominal_threshold
  )

if (modality == "cross_modality") {
  top_assoc <- top_assoc |>
    mutate(modality = str_split_i(phenotype_id, "~", 1), .before = phenotype_id)
}

write_tsv(top_assoc, snakemake@output$top_assoc)

xqtls_ind <- tibble(tissue = tissues, path = snakemake@input$cis_indep) |>
  reframe(
    load_indep(path),
    .by = tissue
  ) |>
  separate(
    variant_id, c("chrom", "pos"), sep = ":", convert = TRUE, remove = FALSE
  ) |>
  left_join(genes, by = "gene_id", relationship = "many-to-one") |>
  mutate(tss_distance = if_else(strand == "+", pos - tss, tss - pos)) |>
  left_join(alleles, by = "variant_id", relationship = "many-to-one") |>
  select(
    tissue, phenotype_id, gene_id, num_var, variant_id, chrom, pos, ref, alt,
    af, tss_distance, pval_nominal, slope, slope_se, pval_beta, rank
  )

if (modality == "cross_modality") {
  xqtls_ind <- xqtls_ind |>
    mutate(modality = str_split_i(phenotype_id, "~", 1), .before = phenotype_id)
}

write_tsv(xqtls_ind, snakemake@output$xqtls_indep)
