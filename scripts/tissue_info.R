# Generate tissue info table for web interface

suppressPackageStartupMessages(library(tidyverse))

tissues <- snakemake@params$tissues
version <- snakemake@params$version

expr <- tibble(tissue = tissues, path = snakemake@input$expr) |>
  reframe(
    rnaSeqSampleCount = length(str_split_1(read_lines(path, n_max = 1), "\t")) - 4L,
    expressedGeneCount = nrow(read_tsv(
      path, col_types = cols(phenotype_id = "c", .default = "-")
    )),
    .by = tissue
  )

egenes <- read_tsv(snakemake@input$eqtl, col_types = cols(tissue = "c", qval = "d", .default = "-")) |>
  filter(qval < 0.05) |>
  count(tissue, name = "eGeneCount")

d <- read_tsv(snakemake@input$info, col_types = "cccccc")
stopifnot(all(tissues %in% d$tissue))
d <- d |>
  filter(tissue %in% tissues) |>
  mutate(tissueSiteDetailAbbr = tissue, .after = tissue) |>
  left_join(expr, by = "tissue", relationship = "one-to-one") |>
  mutate(
    rnaSeqAndGenotypeSampleCount = rnaSeqSampleCount,
    .after = rnaSeqSampleCount
  ) |>
  left_join(egenes, by = "tissue", relationship = "one-to-one") |>
  mutate(
    datasetId = str_glue("ratgtex_{version}"),
    hasEGenes = "True"
  ) |>
  rename(tissueSiteDetailId = tissue)

write_tsv(d, snakemake@output[[1]])
