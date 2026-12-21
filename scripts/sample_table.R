# Generate sample and rat tables for web interface

suppressPackageStartupMessages(library(tidyverse))

field_values <- function(lines, field_name, keyword = NULL) {
  # Some field names are not unique, so a keyword can be supplied that must
  # be present anywhere in the line, e.g. "BioSample" or "SRA"
  if (!is.null(keyword) && !is.na(keyword)) {
    lines <- str_subset(lines, keyword)
  }
  lines |>
    str_subset(str_glue("^!{field_name}\\t")) |>
    str_replace(str_glue("^!{field_name}\\t"), "") |>
    str_replace_all('"', "") |>
    str_split(pattern = "\\t", simplify = TRUE) |>
    c()
}

load_geo <- function(filename, rat_id_field = "Sample_title", rat_id_keyword = NULL) {
  lines <- read_lines(filename)
  tibble(
    rat_id = field_values(lines, rat_id_field, rat_id_keyword),
    GEO_accession = field_values(lines, "Sample_geo_accession"),
    BioSample_accession = field_values(lines, "Sample_relation", "BioSample"),
    SRA_accession = field_values(lines, "Sample_relation", "SRA"),
  ) |>
    mutate(
      BioSample_accession = str_replace(
        BioSample_accession,
        "BioSample: https://www.ncbi.nlm.nih.gov/biosample/",
        ""
      ),
      SRA_accession = str_replace(
        SRA_accession,
        fixed("SRA: https://www.ncbi.nlm.nih.gov/sra?term="),
        ""
      ),
    )
}

geo <- tibble(tissue = snakemake@params$geo_datasets, path = snakemake@input$geo) |>
  reframe(
    load_geo(
      path,
      rat_id_field = if_else(
        tissue == "Liver",
        "Sample_characteristics_ch1",
        "Sample_title"
      ),
      rat_id_keyword = if_else(
        tissue == "Liver",
        "sample_common_id_with adipose_tissue",
        NA_character_
      )
    ),
    .by = tissue
  ) |>
  mutate(
    # IDs have tissue appended to rat ID
    rat_id = if_else(
      tissue %in% c("IL", "LHb", "NAcc1", "OFC", "PL1"),
      str_replace(rat_id, "_.+$", ""),
      rat_id
    ),
    # RFIDs are stored in a different metadata field
    rat_id = if_else(
      tissue == "Liver",
      str_replace(rat_id, "sample_common_id_with adipose_tissue: ", ""),
      rat_id
    ),
    # IDs use underscore instead of hyphen
    rat_id = if_else(
      tissue %in% c("Adipose", "Liver"),
      str_replace(rat_id, "_", "-"),
      rat_id
    ),
    # GEO added arbitrary suffixes to some RFIDs
    rat_id = if_else(
      tissue == "NAcc3",
      str_replace(rat_id, fixed(" (Nacc)"), ""),
      rat_id
    ),
    rat_id = if_else(
      tissue == "PL3",
      str_replace(rat_id, ", PL", ""),
      rat_id
    ),
    rat_id = if_else(
      tissue == "pVTA1",
      str_replace(rat_id, ", pVTA", ""),
      rat_id
    )
  )

samples <- tibble(tissue = snakemake@params$datasets, path = snakemake@input$rat_ids) |>
  reframe(
    tibble(rat_id = read_lines(path)),
    .by = tissue
  ) |>
  left_join(geo, by = c("tissue", "rat_id"), relationship = "one-to-one")

rats <- samples |>
  group_by(rat_id) |>
  summarise(tissues = str_c(tissue, collapse = ", "))

# Sex and coat color describe the rat. Some libraries omit coat color.
# Conflicting values must not be resolved by the order of the libraries.
rat_value <- function(x) {
  values <- unique(x[!is.na(x)])
  stopifnot(length(values) <= 1)
  values[1]
}

meta <- read_csv(
  snakemake@input$geno_log,
  col_types = cols(rfid = "c", sex = "c", coatcolor = "c", .default = "-")
) |>
  rename(rat_id = rfid) |>
  semi_join(rats, by = "rat_id") |>
  mutate(
    coatcolor = coatcolor |> # Collapse equivalent labels
      str_to_upper() |>
      str_replace("BLK HOOD", "BLACKHOOD") |>
      str_replace("BRN HOOD", "BROWNHOOD")
  ) |>
  summarise(across(c(sex, coatcolor), rat_value), .by = rat_id)

stopifnot(setequal(rats$rat_id, meta$rat_id))
rats <- rats |>
  left_join(meta, by = "rat_id", relationship = "one-to-one") |>
  select(rat_id, sex, coatcolor, tissues)

write_tsv(samples, snakemake@output$samples_tsv)

write_tsv(rats, snakemake@output$rats_tsv)

# Generate the HTML fragments embedded on the About Samples page.
link <- function(url, accession, label = accession, missing = "-") {
  if_else(is.na(accession), missing, str_glue('<a href="{url}{accession}">{label}</a>'))
}

geo_url <- "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
sample_rows <- samples |>
  transmute(
    geo = link(geo_url, GEO_accession),
    biosample = link("https://www.ncbi.nlm.nih.gov/biosample/", BioSample_accession),
    sra = link("https://www.ncbi.nlm.nih.gov/sra?term=", SRA_accession),
    row = str_glue("<tr><td>{rat_id}</td><td>{tissue}</td><td>{geo}</td><td>{biosample}</td><td>{sra}</td></tr>")
  )
tissue_links <- samples |>
  group_by(rat_id) |>
  summarise(links = str_c(link(geo_url, GEO_accession, tissue, tissue), collapse = ", "))
rat_rows <- rats |>
  left_join(tissue_links, by = "rat_id", relationship = "one-to-one") |>
  replace_na(list(sex = "-", coatcolor = "-")) |>
  mutate(row = str_glue("<tr><td>{rat_id}</td><td>{sex}</td><td>{coatcolor}</td><td>{links}</td></tr>"))

write_table <- function(path, id, headers, rows) {
  write_lines(c(
    str_glue('<table id="{id}"><thead><tr><th>'),
    str_c(headers, collapse = "</th><th>"),
    "</th></tr></thead><tbody>",
    rows,
    "</tbody></table>"
  ), path)
}

write_table(
  snakemake@output$samples_html, "sample-table",
  c("Rat ID", "Tissue", "GEO Accession", "BioSample Accession", "SRA Accession"),
  sample_rows$row
)
write_table(
  snakemake@output$rats_html, "rat-table",
  c("Rat ID", "Sex", "Coat Color", "Tissues"), rat_rows$row
)
