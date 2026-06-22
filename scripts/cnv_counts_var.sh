#!/bin/bash
# get_pyclone_cnv_counts.sh

cd data/E7P1_P05/cnv/
REFERENCE="/projects/sd948/Raji/refGenome/GRCh38/GRCh38.p14.genome.fa"
OUTPUT_FILE="cnv_counts_all_sample.tsv"
THREADS=8

#echo -e "chromosome\tstart\tend\ttotal_cn\tmajor_cn\tminor_cn\tsample_id" > "$OUTPUT_FILE"
#chromosome, start, end, Sample_Barcode, copyNumber, minorHaplotypeCopyNumber
echo -e "chromosome\tstart\tend\tcopyNumber\tminorHaplotypeCopyNumber\tSample_Barcode" > "$OUTPUT_FILE"

# Function to process one sample
process_sample() {
    local CNV_VCF="$1"
    local sample_name=$(basename "$CNV_VCF" _facets.vcf.gz)
    #local bed="unique_mutations.bed"
    local bed="als.tsv.gz"

    
    bcftools query \
        -f '%CHROM\t%POS\t%INFO/END\t%INFO/TCN_EM\t%INFO/LCN_EM\n' "$CNV_VCF" 2>/dev/null | \
    awk -v sample="$sample_name" '{
        total_cn = $4
        minor_cn = $5
        if (minor_cn == ".") minor_cn = 1
        #major_cn = total_cn - minor_cn
        print $1, $2, $3, total_cn, minor_cn, sample
         }' OFS='\t'
}


export -f process_sample
export REFERENCE OUTPUT_FILE


# Process in parallel
find . -name "*facets.vcf.gz" | \
parallel -j "$THREADS" process_sample {}  >> "$OUTPUT_FILE"


