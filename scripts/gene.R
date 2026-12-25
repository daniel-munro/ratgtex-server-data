# Generate gene info table for web interface

suppressPackageStartupMessages(library(tidyverse))

twas_genes <- read_tsv(
  snakemake@input$twas_models,
  col_types = cols(ID = "c", .default = "-")
) |>
  transmute(gene_id = str_remove(ID, "^[^~]+~") |> str_remove("__.+$")) |>
  distinct() |>
  pull()

genes <- read_tsv(
  snakemake@input$gtf,
  col_types = "c-cii-c-c",
  col_names = c("chromosome", "type", "start", "end", "strand", "etc"),
  comment = "#"
) |>
  filter(
    type == "gene",
    chromosome %in% str_glue("chr{c(1:20, 'X', 'Y', 'M')}")
  ) |>
  mutate(
    gene_id = str_match(etc, 'gene_id "([^"]+)"')[, 2],
    description = str_match(etc, 'description "([^"]+)"')[, 2],
    tss = if_else(strand == "+", start, end)
  ) |>
  replace_na(list(description = "")) |>
  select(gene_id, chromosome, start, end, strand, tss, description)

# Identify genes with significant cis-eQTL pairs in the download archive.
signif <- snakemake@input$signif |>
  map(function(path) {
    read_tsv(path, col_types = cols(phenotype_id = "c", .default = "-")) |>
      distinct(phenotype_id) |>
      pull(phenotype_id)
  }) |>
  unlist() |>
  str_remove("^expression~")

df <- genes |>
  mutate(
    has_eqtl = if_else(gene_id %in% signif, "True", "False"),
    has_twas = if_else(gene_id %in% twas_genes, "True", "False")
  )

write_tsv(df, snakemake@output$gene)

# Save list of all gene IDs for search autocomplete:
df |>
  pull(gene_id) |>
  sort() |>
  jsonlite::toJSON() |>
  write_file(snakemake@output$autocomplete)
