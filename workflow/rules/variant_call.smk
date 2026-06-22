rule mutect2_list:
  input:
    fasta="/projects/sd948/Raji/refGenome/GRCh38/GRCh38.primary_assembly.genome.fa",
    map="data/{patient}/normal/{patient}_A.recal.bam",
  output:
    vcf="results/{patient}/normal/{patient}_A.vcf.gz",
  threads: 1
  resources:
    mem_mb=1024,
  log:
    "logs/{patient}/mutect2.log",
  params:
    extra="--max-mnp-distance 0",
  wrapper:
    "v7.6.0/bio/gatk/mutect"


rule genomics_db_import:
  input:
    gvcfs="results/{patient}/normal/{patient}_A.vcf.gz",
  output:
    db=directory("data/{patient}/normal/pon_db"),
  log:
    "logs/{patient}/genomicsdbimport.log",
  params:
    intervals="ref",
    db_action="create",  # optional
    extra="",  # optional
    java_opts="",  # optional
  threads: 2
  resources:
    mem_mb=lambda wildcards, input: max([input.size_mb * 1.6, 200]),
  wrapper:
    "v7.6.0/bio/gatk/genomicsdbimport"


rule create_smoatic_PON:
  input:
    fasta="/projects/sd948/Raji/refGenome/GRCh38/GRCh38.primary_assembly.genome.fa",
    db="data/{patient}/normal/pon_db",
    germline_resource="/projects/sd948/Raji/refGenome/GRCh38/gatk_resource/af-only-gnomad.hg38.vcf.gz"
  output:
    output="results/{patient}/normal/{patient}_pon.vcf.gz",
  log:
    "logs/{patient}/genomicsdbimport.log",
  params:
    extra="",  # optional
  threads: 2
  shell:
    """
      gatk CreateSomaticPanelOfNormals -R {input.fasta} \
          --germline-resource {input.germline_resource} \
          -V {input.db} \
          -O {output.output}
    """
