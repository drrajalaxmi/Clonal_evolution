#!/bin/bash

#SBATCH --partition=main             # Partition (job queue)

#SBATCH --job-name=cnv_facets          # Assign an short name to your job

#SBATCH --nodes=1                    # Number of nodes you require

#SBATCH --ntasks=1                   # Total # of tasks across all nodes

#SBATCH --cpus-per-task=10            # Cores per task (>1 if multithread tasks)

#SBATCH --mem=100G                  # Real memory (RAM) required (MB)

#SBATCH --time=10:30:00              # Total run time limit (HH:MM:SS)

#SBATCH --output=slurm.%N.%j.out     # STDOUT output file

#SBATCH --error=slurm.%N.%j.err      # STDERR output file (optional)


#conda activate neoAntigen
#mamba activate r_mamba

# cnv_facets_workflow.sh

cd data/10yP3/
REFERENCE="/projects/sd948/Raji/refGenome/GRCh38/GRCh38.p14.genome.fa"
OUTPUT_DIR="cnv"
THREADS=10
DBSNP_VCF="/projects/sd948/Raji/refGenome/GRCh38/dbsnp_withchr.vcf.gz"  # Download from NCBI



# Function to process one sample
process_sample() {
    local tumor_bam="$1"
    local sample_name=$(basename "$tumor_bam" .recal.bam)
    local normal_bam="normal/P3_3775_W_1_normal.recal.bam"  # Your control

    echo "Processing $sample_name with FACETS"

    # Run cnv_facets wrapper
    cnv_facets.R \
        -t "$tumor_bam" \
        -n "$normal_bam" \
        -vcf "$DBSNP_VCF" \
        -o "${OUTPUT_DIR}/${sample_name}_facets"
    echo "  $sample_name complete"
}

export -f process_sample
export REFERENCE OUTPUT_DIR DBSNP_VCF

# Process all tumor samples (excluding normal)

parallel -j "$THREADS" process_sample {} ::: P3_3775_W_1.recal.bam P3_3775_W_2.recal.bam P3_3775_W_3.recal.bam



