# Calculate median gene expression for web interface

suppressPackageStartupMessages(library(tidyverse))

version <- snakemake@params$version
chroms <- read_tsv(
  snakemake@input$genes,
  col_types = cols(geneId = "c", chromosome = "c", .default = "-")
)

# Reduce one tissue at a time without materializing a gene-by-sample long table.
med <- tibble(tissueSiteDetailId = snakemake@params$tissues, path = snakemake@input$expr) |>
  reframe(
    {
      bed <- read_tsv(path, col_types = cols(
        `#chr` = "-", start = "-", end = "-", phenotype_id = "c", .default = "d"
      ))
      tibble(
        geneId = str_remove(bed$phenotype_id, "^expression~"),
        median = round(apply(bed[-1], 1, median), 3)
      )
    },
    .by = tissueSiteDetailId
  ) |>
  arrange(tissueSiteDetailId, geneId)

med |>
  pivot_wider(names_from = tissueSiteDetailId, values_from = median) |>
  write_tsv(snakemake@output$median)

top <- med |>
  filter(geneId %in% chroms$geneId) |>
  left_join(chroms, by = "geneId", relationship = "many-to-one") |>
  mutate(mtGene = if_else(chromosome == "chrM", "True", "False")) |>
  arrange(tissueSiteDetailId, desc(median)) |>
  filter(
    cumsum(mtGene == "False") <= 50, # Need 50 non-MT genes for heatmap
    .by = tissueSiteDetailId
  ) |>
  mutate(
    datasetId = str_glue("ratgtex_{version}"),
    unit = "TPM"
  )

write_tsv(top, snakemake@output$top)
