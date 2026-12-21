# ratgtex-server-data

This Snakemake workflow prepares [RatGTEx pipeline](https://github.com/daniel-munro/ratgtex-pipeline)
results for [ratgtex.org](https://ratgtex.org), including downloads and tables
for the [API](https://github.com/daniel-munro/ratgtex/tree/main/api).

## Build the v5 release

Install Snakemake, PyYAML, pandas, gtfparse, R with tidyverse and jsonlite,
and the command-line tools bgzip, gzip, zcat and GNU sed. Run from this checkout
after the upstream workflow has completed QTL extras.

Review `config.yaml` before building.

- `ratgtex` points to the pipeline checkout, by default `../ratgtex`.
- `twas_models` points to the Rat TWAS Hub inventory. The gene table uses this
  to indicate whether the Hub has a model for the gene, regardless of release.
- `geo` maps source datasets to GEO series. For a new series, download its
  series matrix to `samples/geo/{accession}_series_matrix.txt.gz` in the pipeline
  checkout and check how the series encodes rat IDs in `scripts/sample_table.R`.
- `mash_leads` is disabled by default. Set it to the path of the v5 expression
  `tissue_gene_leads.tsv.gz` when available. The workflow copies it unchanged.

Preview the full build, then run it with the Slurm profile.

```sh
snakemake -n --profile slurm
snakemake --profile slurm
```

To build a subset, specify output paths. For example, the following previews
the normalized intron retention download for NAcc.

```sh
snakemake -n --profile slurm data/v5/phenos/phenos.NAcc.intron_retention.norm.v5_rn8.bed.gz
```

## Workflow and inputs

The Snakefile reads the release version, reference annotation, genotype panel,
modalities and grouping settings from the pipeline's `config/config.yaml`.
It reads source datasets from `config/datasets.txt` and portal tissues from
`config/tissues.txt`. For example, NAcc1 through NAcc4 appear separately in
the sample table and together as NAcc in the QTL results.

Rules pass inputs, outputs and parameters directly to the scripts through
Snakemake. Paths in the following table are relative to the pipeline checkout.

| Rules | Inputs and purpose |
| --- | --- |
| `steps/metadata.smk` | Uses `config/tissue_info.tsv`, the configured RefSeq GTF, collapsed GTF in `v5/ref/`, genotype metadata, GEO matrices and `v5/samples/` to build portal tables and sample downloads. |
| `steps/genotypes.smk` | Copies the shared panel VCF and index from `v5/geno/`. |
| `steps/phenotypes.smk` | Packages normalized and unnormalized BEDs from `v5/pantry/phenotyping/{tissue}/output/`, Pheast covariates and log2 expression from `v5/qtl_extra/{tissue}/`. Calculates median TPM and top expressed genes. |
| `steps/qtl.smk` | Combines Pheast cis results from `v5/pantry/pheast/{tissue}/output/qtl/` with alleles, gene annotations and expression aFC. Processes significant cis pairs and trans pairs from `v5/qtl_extra/{tissue}/`. |

The rat table combines nonmissing sex and coat color across genotype metadata
records for each rat. Conflicting values after coat color normalization fail the build.

Phenotype-level outputs retain Pantry IDs such as `expression~Pcmt1` and
`intron_retention~Pcmt1__chr1_3933735-3938008_minus_t`. Gene-level columns
and archive filenames use `Pcmt1`. Joint QTL tables also have a separate
`modality` column. The default build includes covariates and combined cis tables
for all seven modalities and the joint analysis, individual phenotype downloads
and significant cis pairs for the seven modalities, and expression trans pairs.

## Outputs under `data/v5/`

- `geno/{panel}.rn8.vcf.gz{,.tbi}`
- `autocomplete.v5.json`
- `exon.v5.tsv`
- `gene.v5.tsv`
- `gene_status.v5.tsv`
- `expr/medianGeneExpression.v5.tsv.gz`
- `tissue_info.v5.tsv`
- `expr/topExpressedGene.v5.tsv`
- `covar/covar.{tissue}.{modality}.v5.tsv`
- `eqtl/all_gene_esnps.v5.zip`
- `eqtl/eqtls_indep.v5_rn8.tsv`
- `eqtl/top_assoc.v5_rn8.tsv`
- `mash/mash_tissue_gene_leads.expression.v5_rn8.tsv.gz` (optional)
- `expr/expr.{log2,tpm}.{tissue}.v5_rn8.bed.gz`
- `fastq_map/fastq_map.{tissue}.v5.txt`
- `phenos/phenos.{tissue}.{modality}.norm.v5_rn8.bed.gz`
- `phenos/phenos.{tissue}.{modality}.unnorm.v5_rn8.bed.gz`
- `rat_ids/rat_ids.{tissue}.v5.txt`
- `ref/RatGTEx_rats.v5.tsv`
- `ref/RatGTEx_samples.v5.tsv`
- `ref/rats.v5.html` for the About Samples page
- `ref/samples.v5.html` for the About Samples page
- `xqtl/cis_qtl_signif.{tissue}.{modality}.v5_rn8.txt.gz`
- `xqtl/top_assoc.{modality}.v5_rn8.tsv`
- `xqtl/trans_qtl_pairs.{tissue}.expression.v5_rn8.txt.gz`
- `xqtl/xqtls_indep.{modality}.v5_rn8.tsv`

### Gene page status grid

Build the grid and its gene metadata dependency with `snakemake --profile slurm data/v5/gene_status.v5.tsv`.
`gene.v5.tsv` contains one row per gene with annotation, `hasEqtl` (significant
expression pairs in the download archive), and `hasTwas` (a TWAS Hub model).
All tissue-specific statuses are in `gene_status.v5.tsv`.
For the expanded `/gene` response, look up all rows of `gene_status.v5.tsv` by
`geneId`. Each gene has one row per portal tissue, including tissues where
all phenotypes are unavailable.

The columns are `geneId`, `tissue`, `alt_polyA`, `alt_TSS`, `expression`,
`intron_retention`, `isoforms`, `splicing`, `stability`, and `cross_modality`. The last column
reports the separate joint analysis. Each cell gives the furthest stage reached
by the gene in that analysis.

| Value | Meaning |
| --- | --- |
| `unavailable` | No phenotype for the gene in the normalized data |
| `available` | At least one phenotype, no cis test result |
| `tested` | Cis test result, no significant independent cis-QTL |
| `significant` | At least one independent cis-QTL |

Expression and stability use the gene after the modality prefix in the normalized BED phenotype ID. Grouped analyses
use the gene in the phenotype group mapping and the QTL result's `group_id`.
Testing and significance follow membership in the cis and independent cis
result files, respectively.

## Original study downloads

Place files from the original publications in `data/studies/{tissue}/` and link
them from the original study data page. These files can differ from the unified
pipeline results and are provided only for download.
