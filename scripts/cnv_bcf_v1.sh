#!/bin/bash
# get cnv from bcftools

bcftools cnv -c control_sample -s query_sample -o outdir/ -p 0 

cd data/E7P1_P05/
REFERENCE="/projects/sd948/Raji/refGenome/GRCh38/GRCh38.p14.genome.fa"
OUTPUT_DIR="cnv/"
THREADS=8


# Function to process one sample
process_sample() {
    local bam="$1"
    local sample_name=$(basename "$bam" .recal.bam)
    local normal_bam="normal/E7P1_P05_A.recal.bam"

    echo "Processing $sample_name"
    
    # First, you need to generate a VCF with LRR/BAF annotations from your BAMs
    # This step requires a reference and produces the input for cnv
    bcftools mpileup -f "$REFERENCE" -a "AD,DP" -Ou "$normal_bam" "$bam" | \
    bcftools call -mv -Ob -o "${OUTPUT_DIR}/${sample_name}_tumor.bcf"
    
   echo "Processing for cnv $sample_name"
    
    # Then run cnv on the resulting VCF/BCF
    bcftools cnv \
        -c "${OUTPUT_DIR}/E7P1_P05_A.bcf" \
        -s "${OUTPUT_DIR}/${sample_name}_tumor.bcf" \
        -o "${OUTPUT_DIR}/${sample_name}_cnv" \
        -p 0.5
}

export -f process_sample

#find . -name "*.recal.bam" ! -name "*E7P1_P05_A*" | \
#parallel -j "$THREADS" process_sample {}
parallel -j "$THREADS" process_sample {} ::: E7P1_P05_A.recal.bam E7P1_P05_B.recal.bam

