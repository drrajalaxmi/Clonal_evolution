# 🧬 Snakemake Pipeline:Clonal evolution


A data analysis pipeline built to identify clones and its evolution using the Snakemake workflow management system.

---

## 📂 Repository Structure

The workflow adheres to Snakemake deployment best practices:

```text
├── README.md               # This documentation file
├── scripts/                # Custom Python/R script executions
├── config/
│   └── config.yaml         # Configuration parameters and data links
└── workflow/
    ├── Snakefile           # Main workflow execution engine
    ├── envs/               # Isolated Conda environment profiles (.yaml)
    └── rules/              # Modular pipelines
        ├── allele_count.smk
        ├── phyclone.smk
        ├── process_for_clones_input.smk
        ├── pyclone_vi.smk
        └── variant_call.smk

```

---

## 🧬 Workflow Architecture and Steps

The workflow executes through 5 key module layers included dynamically from your core `Snakefile` configurations:

```text
       [Input Files] 
             │
             ▼
     1. Variant Calling & Allele Counting  (variant_call.smk, allele_count.smk)
             │
             ▼
     2. Input Formatting & Normalization   (process_for_clones_input.smk)
             │
             ▼
     3. Clonal Population Clustering       (pyclone_vi.smk)
             │
             ▼
     4. Phylogenetic Tree Construction     (phyclone.smk)
             │
             ▼
    [Output: Consensus Tree Plot (.png)]
```

### Main Pipeline Stages

1. **Variant Calling (`rules/variant_call.smk`)**
   Processes sequence datasets to extract genomic variation files and panel-of-normals filtering mechanisms (`_pon.vcf.gz`).
   
2. **Allele Counting (`rules/allele_count.smk`)**
   Generates targeted variant allele depth structures (`pileup_all_mut.tsv`) alongside Copy Number Variation tables (`cnv_counts_all_sample.tsv`).

3. **Data Formatting (`rules/process_for_clones_input.smk`)**
   Slices, normalizes, and aggregates genomic mutation depths and CNV profiles into a unified matrix file (`pyclone_vi_input.tsv`).

4. **Clonal Clustering (`rules/pyclone_vi.smk`)**
   Runs deep cellular prevalence clustering to estimate clonal populations and fraction models across sequential tumor profiles (`_pyclone_vi.tsv`).

5. **Phylogenetic Tree Reconstruction (`rules/phyclone.smk`)**
   Takes cellular clustering properties to deduce explicit evolutionary lineages, writing cross-comparison indices (`_phyclone_table.tsv`, `_phyclone_consensus_table.tsv`) and plotting final trees.

### Target Execution Endpoints
The ultimate evaluation boundary evaluated by `rule all` loops through patient metrics defined inside your configuration files (`config['data']['name']`) to render visual tree architectures:
* `results/{patient}/pyclone_vi/{patient}_phyclone_consensus_tree_plot.png`


---

## Getting Started

### 1. Prerequisites
Ensure you have `Mamba` or `Conda` installed on your machine. Mamba is highly recommended for faster dependency resolution.

### 2. Clone the Repository
```bash
git clone https://github.com/drrajalaxmi/Clonal_evolution.git
cd Clonal_evolution
```

### 3. Install Snakemake
Create an isolated environment containing Snakemake:
```bash
mamba create -c conda-forge -c bioconda -n snakemake snakemake
conda activate snakemake
```

---

## 🚀 Execution

### Configuration
Before running, customize the system parameters, input paths, and analysis options inside the `config/config.yaml` file.

### Test with a Dry-Run
Always perform a dry-run first to check your pipeline's syntax, logic, and rule graph execution path without consuming resources:
```bash
snakemake --cores 1 --dry-run
```

### Production Run
Execute the entire pipeline locally, automatically deploying individual package dependencies via Conda:
```bash
snakemake --cores [number_of_cores] --use-conda
```

---

