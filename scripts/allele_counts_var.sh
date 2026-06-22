#!/bin/bash
# get_pyclone_counts.sh

cd data/E7P1_P05/variant/
REFERENCE="/projects/sd948/Raji/refGenome/GRCh38/GRCh38.p14.genome.fa"
OUTPUT_DIR="../../"
THREADS=8

mkdir -p "$OUTPUT_DIR"


# Function to process one sample
process_sample() {
    local bam="$1"
    local sample_name=$(basename "$bam" .recal.bam)
    #local bed="unique_mutations.bed"
    local bed="als.tsv.gz"

    echo "Processing $sample_name"
    
    bcftools mpileup \
        -T "$bed" \
        -f "$REFERENCE" \
        -A -q 0 -Q 0 --no-BAQ \
        -a "AD,DP" \
        -Ou \        
         "$bam"  | \
    bcftools query \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%DP\t[%AD]\n' | \
    awk -v sample="$sample_name" 'BEGIN{OFS="\t"; FS="\t"}
         {
             split($6, ad, ",")
             ref_count = ad[1]
             alt_count = ad[2]
             depth = $5
             chrom = $1
             pos = $2
             ref =$3  
             split($4, alt_allele, ",")
             alt = alt_allele[1]
             mutation_id = $1 "_" $2 "_" $3 "_" alt_allele[1]
          if (depth >= 10 && alt_count >= 1) {             
                 print chrom, pos, ref, alt, mutation_id, sample, ref_count, alt_count, depth
             }
         }' > "$OUTPUT_DIR/${sample_name}_pyclone.tsv"
    
    echo "  $sample_name: $(wc -l < "$OUTPUT_DIR/${sample_name}_pyclone.tsv") variants"
}

export -f process_sample
export REFERENCE OUTPUT_DIR

# Process in parallel
find ../ -name "*.recal.bam" | \
parallel -j "$THREADS" process_sample {}

# Combine all files
echo ""
echo "Combining results..."
cat "$OUTPUT_DIR"/*_pyclone.tsv | \
awk 'BEGIN{OFS="\t"; print "chrom\tpos\tref\talt\tmutation_id\tsample_id\tref_counts\talt_counts\tdepth"}
     {print $0}' > "$OUTPUT_DIR/pyclone_vi_input_all_mut.tsv"

