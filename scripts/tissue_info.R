# Generate tissue info table for web interface

suppressPackageStartupMessages(library(tidyverse))

tissues <- snakemake@params$tissues

expr <- tibble(tissue = tissues, path = snakemake@input$expr) |>
  reframe(
    sample_count = length(str_split_1(read_lines(path, n_max = 1), "\t")) - 4L,
    expressed_gene_count = nrow(read_tsv(
      path, col_types = cols(phenotype_id = "c", .default = "-")
    )),
    .by = tissue
  )

egenes <- read_tsv(snakemake@input$eqtl, col_types = cols(tissue = "c", qval = "d", .default = "-")) |>
  filter(qval < snakemake@params$fdr) |>
  count(tissue, name = "egene_count")

d <- read_tsv(snakemake@input$info, col_types = "cccccc")
stopifnot(all(tissues %in% d$tissue))
d |>
  filter(tissue %in% tissues) |>
  rename(name = tissueSiteDetail, site = tissueSite, color_hex = colorHex,
         color_rgb = colorRgb, genotype_panel = dataset) |>
  left_join(expr, by = "tissue", relationship = "one-to-one") |>
  left_join(egenes, by = "tissue", relationship = "one-to-one") |>
  replace_na(list(egene_count = 0L)) |>
  write_tsv(snakemake@output[[1]])
