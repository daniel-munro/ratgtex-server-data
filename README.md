# ratgtex-server-data

This Snakemake workflow prepares the [RatGTEx pipeline](https://github.com/daniel-munro/ratgtex-pipeline)
results for [ratgtex.org](https://ratgtex.org). It produces public downloads,
inputs for the [API](https://github.com/daniel-munro/ratgtex-portal/tree/main/api),
an autocomplete list and a release manifest.

## Building a release

Run from this checkout after the upstream workflow has completed QTL extras.
Install Snakemake, PyYAML, pandas, gtfparse, R with tidyverse and jsonlite,
bgzip and GNU sort. The API jobs also use NumPy, SciPy and pysam. Keep the
pipeline, server-data and [portal](https://github.com/daniel-munro/ratgtex-portal)
checkouts separate. The manifest records all three Git revisions.

Review `config.yaml` before building.

- `ratgtex` points to the pipeline checkout. Its `config/config.yaml` supplies
  the release, annotation, genotype panel, tissue composition and modalities.
  `config/datasets.txt` lists source datasets and `config/tissues.txt` lists
  portal tissues. For example, NAcc1 through NAcc4 are combined into NAcc.
- `portal` points to the site checkout, by default `../ratgtex-portal`. Use
  a revision containing `api/prepare_release.py` and `api/validate_associations.py`. Keep
  this checkout fixed during the build and use the same builder version
  when deploying. The workflow reads these modules directly from disk.
- `assembly` and `mapping` describe the upstream run for consumers of the
  manifest. Verify these against the pipeline when changing releases. The
  cis FDR also defines the threshold used for tissue eGene counts.
- `twas_models` points to the Rat TWAS Hub inventory. A gene's `has_twas`
  flag indicates a Hub model regardless of release.
- `geo` maps source datasets to GEO series. For a new series, download
  `samples/geo/{accession}_series_matrix.txt.gz` in the pipeline checkout
  and check its rat ID conventions in `scripts/sample_table.R`.
- `mash_leads` enables an optional expression mash download. Set it to the
  matching release's `tissue_gene_leads.tsv.gz` when available.

Preview and build with the Slurm profile.

```sh
snakemake -n --profile slurm all validate
snakemake --profile slurm all validate
```

Use the `downloads`, `site` or `api` targets to build one part of the release.
Individual outputs are also valid targets.

```sh
snakemake -n --profile slurm downloads
snakemake -n --profile slurm data/v5/downloads/qtl/trans.RNA_editing.NAcc.v5_rn8.tsv.gz
```

The default target builds `data/v5/manifest.json` after all products are ready.
The manifest includes release metadata, source datasets, tissue counts,
modalities, analyses, build-time Git revisions and a file inventory. Each
entry identifies its kind, applicable tissue and modality, relative path,
size in bytes and SHA-256. For covariates and combined cis tables the file's
modality denotes the analysis, including `cross_modality`.

Use the manifest as the transfer list. Only publish files under `downloads/`
as bulk downloads. Earlier builds can leave unrelated files in `data/v5/`,
including FASTQ maps containing local paths. Do not publish the whole working
directory. Verify which tissues are cleared for publication before deploying
the release, including the shared panel and combined tables.

## Downloads

Paths below are relative to `data/v5/downloads/`. The assembly is GRCr8
(rn8). The workflow uses the upstream modality names and case.

### Metadata and samples

| File | Contents |
| --- | --- |
| `metadata/genes.v5_rn8.tsv.gz` | RefSeq gene annotations, strand, TSS, description, `has_eqtl` and `has_twas` |
| `metadata/exons.v5_rn8.tsv.gz` | Gene-level collapsed exon annotations |
| `metadata/tissues.v5.tsv` | Display names, colors, genotype panel, sample and gene counts |
| `metadata/rats.v5.tsv` | Sex, coat color and source datasets for each rat |
| `metadata/samples.v5.tsv` | Source dataset and rat ID with available GEO, BioSample and SRA accessions |
| `samples/rat_ids.{tissue}.v5.txt` | Rat IDs for the tissue mapping cohort |
| `genotypes/{panel}.rn8.vcf.gz` and `.tbi` | Shared genotype panel and tabix index |
| `covariates/{analysis}.{tissue}.v5.tsv` | Pheast mapping covariates for each single modality and the joint analysis |

The rat table combines nonmissing values across genotype metadata records.
Conflicting values after coat color normalization fail the build. FASTQ maps
stay in the upstream pipeline. The website can render sample tables from the
two metadata TSVs.

### Phenotypes

For each tissue and modality, `phenotypes/{modality}.{tissue}.` has three suffixes.

| Suffix | Contents |
| --- | --- |
| `normalized.v5_rn8.bed.gz` | Normalized matrix |
| `unnormalized.v5_rn8.bed.gz` | Original scale, including TPM for expression |
| `annotations.v5_rn8.tsv.gz` | One row per phenotype in the union of both matrices |

The annotations include `tissue`, `modality`, `gene_id`, `phenotype_id`,
`chromosome`, `start`, `end` and binary membership indicators `normalized`
and `unnormalized`. Coordinates are the original zero-based, half-open BED
mapping intervals. For example, an editing phenotype's BED interval can
represent the gene TSS while its ID encodes the editing site. Grouped
normalized phenotypes use Pantry's group table. For raw-only phenotypes
and ungrouped modalities the gene comes from the canonical phenotype ID.

Use `phenotypes/expression.{tissue}.unnormalized.v5_rn8.bed.gz` for TPM.
The additional `phenotypes/expression.{tissue}.log2_counts.v5_rn8.bed.gz`
contains log2(read count + 1) used for aFC. The gene-by-tissue median TPM
matrix is `expression/median_tpm.v5.tsv.gz`.

### QTL results

| File under `qtl/` | Scope |
| --- | --- |
| `cis_top.{analysis}.v5_rn8.tsv.gz` | Top cis association per gene and tissue including nonsignificant results |
| `cis_independent.{analysis}.v5_rn8.tsv.gz` | Conditionally independent cis associations with rank |
| `cis_significant.{modality}.{tissue}.v5_rn8.tsv.gz` | Significant nominal cis pairs from QTL extras |
| `trans.{modality}.{tissue}.v5_rn8.tsv.gz` | Trans pairs reported by QTL extras |

Both pair downloads cover all eight individual modalities. The combined
tables also cover `cross_modality`. The row's `modality` is always the
phenotype's modality, including the winning modality in the joint analysis.
Expression-only summaries include `log2_afc` where available. The nominal
threshold in each top table belongs to that analysis.

All tables carry the canonical `phenotype_id` and bare `gene_id`. Cis
tables retain upstream `start_distance` and, when supplied, `end_distance`.
The separate `tss_distance` uses variant position minus gene TSS on the
plus strand and the reverse on the minus strand. Numeric QTL statistics
are copied as text to preserve upstream precision. Trans columns `pval`,
`b` and `b_se` become `pval_nominal`, `slope` and `slope_se`.

Optional mash results are copied to
`mash/tissue_gene_leads.expression.v5_rn8.tsv.gz`.

## API and site inputs

- `api/gene_status.tsv.gz` has one row per annotated gene and portal tissue.
  Each analysis column records the furthest stage reached by that gene.
  `unavailable` means no normalized phenotype, `available` means a phenotype
  without a cis result, `tested` means a cis result and `significant` means an
  independent cis result. The joint analysis has its own column.
- `api/top_expressed_genes.tsv` ranks genes by median TPM for each tissue.
- `api/significant_eqtls.zip` contains one `{gene_id}.tsv` member per gene
  with significant expression pairs. Columns are `gene_id`, `tissue`,
  `variant_id`, `pval_nominal` and `slope`. The archive uses a stable
  external sort in project scratch space.
- `site/autocomplete.json` is the sorted list of gene IDs.

### SQLite indexes

The default build and the `api` target run the portal's v5 builders through
`steps/api.smk`. The portal reads the manifest and indexes at `/api/v5/`. From its
checkout, refresh the public site inventory after a release build with
`python scripts/prepare_site.py --data-dir ../ratgtex-server-data/data/v5`.
The portal README covers the static build and integration tests.

- `api/phenotypes/{tissue}/{modality}.normalized.sqlite3` stores per-gene
  vectors, coordinates, canonical IDs, sample order and gene thresholds from
  the matching single-modality top table. There is no joint phenotype index.
- `api/phenotypes/{tissue}/expression.tpm.sqlite3` uses the unnormalized BED
  and includes genes filtered out of the normalized matrix.
- `api/catalog.sqlite3` indexes genes, tissues, exons, status, top expression
  and independent associations for all analyses. The joint analysis retains
  the selected phenotype's modality separately.

The manifest checks each database's release, builder hash and input hashes
against the release inventory. Transfer the manifest and the files it lists
together. Verify hashes before switching releases. The metadata does not
require preserving filesystem timestamps. Keep space for the final databases
and temporary copies of the databases being built concurrently.

To rebuild a single missing index or preview a subset, target its path.

```sh
snakemake -n --profile slurm data/v5/api/phenotypes/Brain/RNA_editing.normalized.sqlite3
```

### Nominal validation

The separate `validate` target checks the **indexed** normalized vectors,
gene thresholds, VCF alleles, tissue cohort filters and modality-specific
covariates against released top associations. For each tissue and modality
it selects up to 12 positive-p-value leads, including strong, weak and
fixed-seed random examples. The default maximum absolute difference in
log10 p-values is 0.001. Both settings are in `config.yaml`.

Each modality writes `reports/v5/nominal.{modality}.json`. The aggregate
target fails on numerical disagreements and leaves these reports for review.
Structural input errors fail the affected job immediately. Run `all validate`
for a release check. Running Snakemake without targets builds the release
and manifest without running the nominal tests. Running `api` alone does
not refresh the manifest.

## RNA prediction releases

The separate `predictions` target packages one panel from
[ratgtex-predict](https://github.com/daniel-munro/ratgtex-predict).
Run this target separately from `all` and `api`. It uses the main release's
model version, tissues and modalities. To publish predictions for another
genotype round, change `prediction_cohort` in config.yaml. Review the upstream
`model_coverage.tsv.gz` before publishing. The prediction inputs come from
`../ratgtex-predict/data/predictions/{version}/{cohort}/`.

```sh
snakemake -n --profile slurm predictions
snakemake --profile slurm predictions
```

Under `data/predictions/{version}/{cohort}/`, the workflow copies the original
matrices into `downloads/` and builds one gene-indexed ZIP per matrix in
`api/`. Allow room for the downloads, ZIPs and one uncompressed matrix per
concurrent index job. Packaged filenames include both the genotype round
and model version. For example, the v5 round11_3 panel includes

- `downloads/pred-round11_3-Heart-splicing.v5.tsv.gz`
- `api/pred-round11_3-Heart-splicing.v5.zip`
- `downloads/phenotype_stats.round11_3.v5.tsv.gz`
- `downloads/gene_heritable_phenotype_counts.round11_3.v5.tsv`

To test indexing for one matrix, target the corresponding ZIP under
`data/predictions/v5/round11_3/api/`.

The final step checks RFID membership across archives and matches the
indexed phenotype IDs to each tissue and modality's statistics. The resulting
`predictions.json` records the model version, genotype round and release
counts. Counts include distinct modality and phenotype
ID pairs across tissues and include zero-count genes in the gene table.

Publish the matching pieces together. Serve `downloads/` at `/data/predict/`,
point `RATGTEX_PREDICTION_DIR` to the private `api/` directory, and copy
`predictions.json` to the portal's `_data/predictions.json` before rebuilding
the site and restarting the API. Keep the upstream sample mapping private.

## Testing

Run `python -m unittest discover -s tests` from the checkout to exercise the complete
workflow locally with a temporary synthetic dataset. The test checks file
checksums, phenotype membership, grouped and joint results, distance signs
and precision through the per-gene archive. It also queries both SQLite
formats and runs the nominal validator against an indexed synthetic VCF.
Prediction tests cover canonical phenotype IDs, score string
preservation, RFID ordering, model inventory mismatches and gene counts.

## Original study downloads

Place files from the original publications in `data/studies/{tissue}/` and
link them from the original study data page. These files can differ from the
unified pipeline results and are provided only for download.
