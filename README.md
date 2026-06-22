# 🧬 Snakemake Pipeline:Clonal evolution

[![Pipeline CI](https://github.com[your-username]/[your-repo]/actions/workflows/ci.yml/badge.svg)](https://github.com[your-username]/[your-repo]/actions)
[![Snakemake](https://shields.io≥8.0-brightgreen.svg)](https://github.io)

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
    ├── rules/              # Modular pipeline rules
    └── envs/               # Isolated Conda environment profiles (.yaml)
  
```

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

## 📈 Generating Reports

Snakemake can automatically build an interactive HTML quality control and results report summary. Run the following command after your pipeline completes successfully:
```bash
snakemake --report report.html
```

---

## 🤝 Contributions and Feedback

Issues and pull requests are welcome! If you notice any code errors, please open a GitHub issue with reproducible sample errors.

