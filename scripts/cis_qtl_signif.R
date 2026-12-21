# Process all significant cis-xQTL pair file for one tissue

suppressPackageStartupMessages(library(tidyverse))

genes <- read_tsv(
  snakemake@input$genes,
  col_types = cols(geneId = "c", strand = "c", tss = "i", .default = "-")
)

read_tsv(snakemake@input$signif, col_types = "cccccccccc") |>
  separate(
    variant_id, c("chrom", "pos"), sep = ":", convert = TRUE, remove = FALSE
  ) |>
  mutate(geneId = str_remove(phenotype_id, "^[^~]+~") |> str_remove("__.*$")) |>
  left_join(genes, by = "geneId", relationship = "many-to-one") |>
  mutate(start_distance = if_else(strand == "+", pos - tss, tss - pos)) |>
  rename(tss_distance = start_distance) |>
  select(-geneId, -chrom, -pos, -strand, -tss) |>
  write_tsv(snakemake@output$signif)
