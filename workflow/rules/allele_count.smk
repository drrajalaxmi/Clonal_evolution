import glob

rule run_unique_mutations:
  input: 
    vcfs =lambda wildcards: glob.glob(f"data/{wildcards.patient}/variant/*mutect2_filtered.vcf")
  output:
    vcf="results/{patient}/variant/deduplicated.vcf.gz",
    als="results/{patient}/variant/als.tsv.gz",
    bed="results/{patient}/variant/unique_mutations.bed",
  log: 
    "logs/{patient}/run_uniq_mutations.log"
  conda:
    "/projects/sd948/Raji/helix/workflow/envs/pyclone-vi.yml"
  shell:
    """    
      VCF_FILES=$(ls {input.vcfs} | tr '\n' ' ')
      bash scripts/allele_bcf.sh results/{wildcards.patient}/variant $VCF_FILES > {log} 2>&1
    """


rule run_var_allele_counts:
  input:
    tsv = "results/{patient}/variant/als.tsv.gz",
    bams =lambda wildcards: glob.glob(f"data/{wildcards.patient}/*recal.bam"),
    reference= f"""{config["reference"]["fa"]}"""
  output:
    tsv="results/{patient}/variant/pileup_all_mut.tsv",
  log:
    "logs/{patient}/run_var_allele_count.log"
  threads:config.get("threads", 8)
  conda:
    "/projects/sd948/Raji/helix/workflow/envs/pyclone-vi.yml"
  shell:
    """
      export THREADS={threads}
      BAM_FILES=$(ls {input.bams} | tr '\n' ' ')
      bash scripts/allele_counts.sh results/{wildcards.patient}/variant {input.tsv} {input.reference} $BAM_FILES > {log} 2>&1
    """

rule run_cnv_allele_counts:
  input:
    tsv = "results/{patient}/variant/als.tsv.gz",
    cnvs =lambda wildcards: glob.glob(f"data/{wildcards.patient}/cnv/*facets.vcf.gz"),
    reference= f"""{config["reference"]["fa"]}"""
  output:
    tsv="results/{patient}/cnv/cnv_counts_all_sample.tsv",
  log:
    "logs/{patient}/run_cnv_counts.log"
  threads:config.get("threads", 8)
  conda:
    "/projects/sd948/Raji/helix/workflow/envs/pyclone-vi.yml"
  shell:
    """
      export THREADS={threads}
      CNV_FILES=$(ls {input.cnvs} | tr '\n' ' ')
      bash scripts/cnv_counts.sh results/{wildcards.patient}/cnv {input.tsv} {input.reference} {output.tsv} $CNV_FILES > {log} 2>&1
    """

