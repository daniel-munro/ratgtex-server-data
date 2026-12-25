# Calculate median gene expression for web interface

suppressPackageStartupMessages(library(tidyverse))

version <- snakemake@params$version
chroms <- read_tsv(
  snakemake@input$genes,
  col_types = cols(gene_id = "c", chromosome = "c", .default = "-")
)

# Reduce one tissue at a time without materializing a gene-by-sample long table.
med <- tibble(tissue = snakemake@params$tissues, path = snakemake@input$expr) |>
  reframe(
    {
      bed <- read_tsv(path, col_types = cols(
        `#chr` = "-", start = "-", end = "-", phenotype_id = "c", .default = "d"
      ))
      tibble(
        gene_id = str_remove(bed$phenotype_id, "^expression~"),
        median = apply(bed[-1], 1, median)
      )
    },
    .by = tissue
  ) |>
  arrange(tissue, gene_id)

med |>
  pivot_wider(names_from = tissue, values_from = median) |>
  write_tsv(snakemake@output$median)

top <- med |>
  filter(gene_id %in% chroms$gene_id) |>
  left_join(chroms, by = "gene_id", relationship = "many-to-one") |>
  mutate(mt_gene = if_else(chromosome == "chrM", "True", "False")) |>
  arrange(tissue, desc(median)) |>
  filter(
    cumsum(mt_gene == "False") <= 50, # Need 50 non-MT genes for heatmap
    .by = tissue
  ) |>
  mutate(
    dataset_id = str_glue("ratgtex_{version}"),
    unit = "TPM"
  )

write_tsv(top, snakemake@output$top)
