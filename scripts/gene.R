# Generate gene info table for web interface

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
indir <- args[1]
outdir <- args[2]
input_twas_models <- args[3]
tissues <- args[4:length(args)]

input_anno <- str_glue("{indir}/ref/GCF_036323735.1_GRCr8_genomic.chr.gtf")
input_signif_template <- "{indir}/{tissue}/{tissue}.expression.cis_qtl_signif.txt.gz"

output_gene <- str_glue("{outdir}/gene.v4.tsv")
output_autocomplete <- str_glue("{outdir}/autocomplete.v4.json")

twas_genes <- read_tsv(
  input_twas_models,
  col_types = cols(ID = "c", .default = "-")
) |>
  transmute(gene_id = str_replace(ID, "__.+$", "")) |>
  distinct() |>
  pull()

genes <- read_tsv(
  input_anno,
  col_types = "c-cii-c-c",
  col_names = c("chromosome", "type", "start", "end", "strand", "etc"),
  comment = "#"
) |>
  filter(
    type == "gene",
    chromosome %in% str_glue("chr{c(1:20, 'X', 'Y', 'M')}")
  ) |>
  mutate(
    geneId = str_match(etc, 'gene_id "([^"]+)"')[, 2],
    description = str_match(etc, 'description "([^"]+)"')[, 2],
    tss = if_else(strand == "+", start, end)
  ) |>
  replace_na(list(description = "")) |>
  select(geneId, chromosome, start, end, strand, tss, description)

# Identify genes with significant cis-eQTL pairs in the download archive.
signif <- tibble(tissue = tissues) |>
  reframe(
    read_tsv(str_glue(input_signif_template),
      col_types = "c---------"
    ),
    .by = tissue
  ) |>
  distinct(phenotype_id) |>
  pull()

df <- genes |>
  mutate(
    hasEqtl = if_else(geneId %in% signif, "True", "False"),
    hasTwas = if_else(geneId %in% twas_genes, "True", "False")
  )

write_tsv(df, output_gene)

# Save list of all gene IDs for search autocomplete:
df |>
  pull(geneId) |>
  sort() |>
  jsonlite::toJSON() |>
  write_file(output_autocomplete)
