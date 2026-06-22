#!/bin/bash
# get_pyclone_counts.sh

OUTPUT_DIR=$1
shift
VCF_FILES=("$@")
abs_path=$PWD
echo "Started from: $abs_path"

TEMP_DIR="$OUTPUT_DIR/temp_$$"
mkdir -p "$TEMP_DIR"

for vcf in "${VCF_FILES[@]}"; do
    ln -sf "$vcf" "$TEMP_DIR/"
    [ -f "$vcf.tbi" ] && ln -sf "$vcf.tbi" "$TEMP_DIR/"
done

cd "$TEMP_DIR"

# Filter for SNPs only in each VCF using realpath
for vcf in *.vcf ; do
    echo "Filtering SNPs from: $vcf"
    real_vcf=$(ls -l "$vcf" | awk '{print $NF}')
    echo $real_vcf
    base="${vcf%.vcf}"
    full_path="$abs_path/$real_vcf"
    echo "Full path: $full_path"
    # Use the real path for bcftools
    bcftools view -v snps "$full_path" -Oz -o "${base}_snps.vcf.gz"
    tabix -p vcf "${base}_snps.vcf.gz"
done

# First, normalize each file
for vcf in *_snps.vcf.gz; do
    bcftools norm -m -any "$vcf" -Oz -o "norm_$vcf"
    tabix -p vcf "norm_$vcf"
done

# Then merge
bcftools merge norm_*.vcf.gz -Oz -o merged_snps.vcf.gz
tabix -p vcf merged_snps.vcf.gz

# deduplicating
bcftools sort merged_snps.vcf.gz | \
bcftools norm -d snps -Oz -o deduplicated.vcf.gz
tabix -p vcf deduplicated.vcf.gz

#creating als.tsv.gz and unique_mutations.bed
bcftools query -f'%CHROM\t%POS\t%REF,%ALT\n' deduplicated.vcf.gz | bgzip -c > als.tsv.gz && tabix -s1 -b2 -e2 als.tsv.gz
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' deduplicated.vcf.gz | \
awk 'BEGIN{OFS="\t"; FS="\t"; count=0}
     {
         chrom = $1
         pos = $2
         ref = $3
         alt = $4
         
         # Convert to 0-based BED coordinates
         start = pos - 1
         end = pos  # For SNPs, end = start + 1
         
         # Create unique name for each variant
         mutation_id = sprintf("%s_%d_%s_%s", chrom, pos, ref, alt)
         
         # BED format: chrom, start, end, name, score, strand
         # Strand is "." for unknown
         print chrom, pos,  ref, alt, mutation_id
         
     }' > unique_mutations.bed

# Copy to output directory
cp deduplicated.vcf.gz* "../"
cp als.tsv.gz* "../"
cp unique_mutations.bed "../"

# Cleanup
cd .. && rm -rf "$abs_path/$TEMP_DIR"

