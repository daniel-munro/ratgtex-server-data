from gtfparse import read_gtf

d = read_gtf(snakemake.input.gtf)
# Newer versions return a polars DF by default, but not all versions allow
# return type to be specified, so this handles older and newer versions:
if type(d).__module__ == 'polars.dataframe.frame':
    d = d.to_pandas()

d = d.loc[d['feature'] == 'exon', :]
# Seems to be a formatting problem with this GTF file:
d['exon_number'] = d['exon_number'].str.replace('"', '').str.replace("'", '').astype(int)
d = d.rename(
    columns={
        'seqname': 'chromosome',
        'exon_id': 'exonId',
        'exon_number': 'exonNumber',
        'feature': 'featureType',
        'gene_id': 'geneId',
        'transcript_id': 'transcriptId',
    }
)
# Fill empty transcriptId with geneId
d.loc[d['transcriptId'] == '', 'transcriptId'] = d.loc[d['transcriptId'] == '', 'geneId']
d = d[
    [
        'chromosome',
        'end',
        'exonId',
        'exonNumber',
        'featureType',
        'geneId',
        'start',
        'strand',
        'transcriptId',
    ]
]
d.to_csv(snakemake.output.exon, sep='\t', index=False)
