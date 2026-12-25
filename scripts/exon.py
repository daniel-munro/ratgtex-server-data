from gtfparse import read_gtf

d = read_gtf(snakemake.input.gtf)
# Newer versions return a polars DF by default, but not all versions allow
# return type to be specified, so this handles older and newer versions:
if type(d).__module__ == 'polars.dataframe.frame':
    d = d.to_pandas()

d = d.loc[d['feature'] == 'exon', :]
# Seems to be a formatting problem with this GTF file:
d['exon_number'] = d['exon_number'].str.replace('"', '').str.replace("'", '').astype(int)
d = d.rename(columns={"seqname": "chromosome", "feature": "feature_type"})
d.loc[d["transcript_id"] == "", "transcript_id"] = d.loc[d["transcript_id"] == "", "gene_id"]
d = d[["chromosome", "start", "end", "strand", "gene_id", "transcript_id",
       "exon_id", "exon_number", "feature_type"]]
d.to_csv(snakemake.output.exon, sep="\t", index=False)
