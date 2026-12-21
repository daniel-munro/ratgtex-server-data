localrules: copy_geno_files

rule copy_geno_files:
    input:
        multiext(str(release / f"geno/{panel}"), ".vcf.gz", ".vcf.gz.tbi")
    output:
        multiext(f"{out}/geno/{panel}.rn8", ".vcf.gz", ".vcf.gz.tbi")
    shell:
        "cp {input[0]:q} {output[0]:q} && cp {input[1]:q} {output[1]:q}"
