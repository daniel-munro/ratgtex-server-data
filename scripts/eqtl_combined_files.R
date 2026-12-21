# Process and aggregate eQTL results from tensorQTL

suppressPackageStartupMessages(library(tidyverse))

load_tensorqtl <- function(tensorqtl_out) {
  read_tsv(tensorqtl_out, col_types = "ci----c----dddd-ddd") |>
    rename(gene_id = phenotype_id) |>
    mutate(gene_id = str_remove(gene_id, "^expression~")) |>
    separate(variant_id, c("chrom", "pos"),
      sep = ":", convert = TRUE,
      remove = FALSE
    )
}

load_tensorqtl_ind <- function(tensorqtl_out) {
  read_tsv(tensorqtl_out, col_types = "ci----c----dddd-cd") |>
    rename(gene_id = phenotype_id) |>
    mutate(gene_id = str_remove(gene_id, "^expression~")) |>
    separate(variant_id, c("chrom", "pos"),
      sep = ":", convert = TRUE,
      remove = FALSE
    )
}

load_afc <- function(afc_out) {
  read_tsv(afc_out, col_types = "cc--d--") |>
    rename(
      gene_id = pid,
      variant_id = sid
    ) |>
    mutate(gene_id = str_remove(gene_id, "^expression~"), log2_aFC = signif(log2_aFC, 6))
}

tissues <- snakemake@params$tissues

genes <- read_tsv(
  snakemake@input$genes,
  col_types = cols(geneId = "c", strand = "c", tss = "i", .default = "-")
) |>
  rename(gene_id = geneId)

alleles <- read_tsv(snakemake@input$alleles,
  col_types = "ccc",
  col_names = c("variant_id", "ref", "alt")
)

afc <- tibble(tissue = tissues, path = snakemake@input$afc) |>
  reframe(
    load_afc(path),
    .by = tissue
  )

top_assoc <- tibble(tissue = tissues, path = snakemake@input$cis_qtl) |>
  reframe(
    load_tensorqtl(path),
    .by = tissue
  ) |>
  left_join(afc, by = c("tissue", "gene_id", "variant_id"), relationship = "one-to-one") |>
  left_join(genes, by = "gene_id", relationship = "many-to-one") |>
  mutate(tss_distance = if_else(strand == "+", pos - tss, tss - pos)) |>
  select(-strand, -tss) |>
  left_join(alleles, by = "variant_id", relationship = "many-to-one") |>
  relocate(tss_distance, .after = af) |>
  relocate(ref, alt, .after = pos)

write_tsv(top_assoc, snakemake@output$top_assoc)

eqtls_ind <- tibble(tissue = tissues, path = snakemake@input$cis_indep) |>
  reframe(
    load_tensorqtl_ind(path),
    .by = tissue
  ) |>
  left_join(afc, by = c("tissue", "gene_id", "variant_id"), relationship = "one-to-one") |>
  left_join(genes, by = "gene_id", relationship = "many-to-one") |>
  mutate(tss_distance = if_else(strand == "+", pos - tss, tss - pos)) |>
  select(-strand, -tss) |>
  left_join(alleles, by = "variant_id", relationship = "many-to-one") |>
  relocate(tss_distance, .after = af) |>
  relocate(ref, alt, .after = pos)

write_tsv(eqtls_ind, snakemake@output$eqtls_indep)
