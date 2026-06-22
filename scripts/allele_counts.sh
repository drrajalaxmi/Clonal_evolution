#!/bin/bash
# get_pyclone_counts.sh
THREADS=8
OUTPUT_DIR=$1
bed=$2
REFERENCE=$3

shift 3
BAM_FILES=("$@")

TEMP_DIR="$OUTPUT_DIR/temp_$$"
mkdir -p "$TEMP_DIR"
abs_path=$PWD

REAL_BAMS=()
for bam in "${BAM_FILES[@]}"; do
  real_bam=$(ls -l "$bam" | awk '{print $NF}')
  REAL_BAMS+=("$real_bam")
  echo $real_bam
done

cd "$TEMP_DIR"

# Function to process one sample
process_sample() {
    local bam="$1"
    local sample_name=$(basename "$bam" .recal.bam)
    #local bed="unique_mutations.bed"
    #local bed="$bed"
    bed_file="$abs_path/$bed"
    echo "Processing $sample_name"
    echo "$bed_file"
    echo "$bam"
    bcftools mpileup \
        -T "$bed_file" \
        -f "$REFERENCE" \
        -A -q 0 -Q 0 --no-BAQ \
        -a "AD,DP" \
        -Ou \
         "$bam" 2> "${sample_name}_mpileup.err" | \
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
         }' > "${sample_name}_pyclone.tsv"
    
    echo "  $sample_name: $(wc -l < "${sample_name}_pyclone.tsv") variants"
}

export -f process_sample
export REFERENCE OUTPUT_DIR bed abs_path

# Process in parallel
#find . -name "*.recal.bam" | \
parallel -j "$THREADS" process_sample ::: "${REAL_BAMS[@]}"

# Combine all files
echo ""
echo "Combining results..."
cat *_pyclone.tsv | \
awk 'BEGIN{OFS="\t"; print "chrom\tpos\tref\talt\tmutation_id\tsample_id\tref_counts\talt_counts\tdepth"}
     {print $0}' > "pileup_all_mut.tsv"

# Copy to output directory
cp pileup_all_mut.tsv "../"

# Cleanup
#cd .. && rm -rf "$abs_path/$TEMP_DIR"
