#!/bin/bash

#SBATCH --partition=main             # Partition (job queue)

#SBATCH --job-name=snake_clone           # Assign an short name to your job

#SBATCH --nodes=1                    # Number of nodes you require

#SBATCH --ntasks=1                   # Total # of tasks across all nodes

#SBATCH --cpus-per-task=30            # Cores per task (>1 if multithread tasks)

#SBATCH --mem=100G                  # Real memory (RAM) required (MB)

#SBATCH --time=14:30:00              # Total run time limit (HH:MM:SS)

#SBATCH --output=slurm.%N.%j.out     # STDOUT output file

#SBATCH --error=slurm.%N.%j.err      # STDERR output file (optional)


### activate conda envs to snakemake
source ~/.bashrc
conda activate neoAntigen
mamba activate scanneo2


snakemake --cores all \
    --software-deployment-method conda \
    --conda-frontend conda


