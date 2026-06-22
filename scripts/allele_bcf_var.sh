#!/bin/bash
# get_pyclone_counts.sh

#cd data/E7P1_P05/variant/
OUTPUT_DIR=$1
shift
VCF_FILES=("$@")



# Filter for SNPs only in each VCF, then merge
for vcf in *.vcf ; do
    echo "Filtering SNPs from: $vcf"
    bcftools view -v snps "$vcf" -Oz -o "${vcf%.vcf*}_snps.vcf.gz"
    tabix -p vcf "${vcf%.vcf*}_snps.vcf.gz"
done

# Merge all SNP VCFs
bcftools merge *_snps.vcf.gz -Oz -o merged_snps.vcf.gz
tabix -p vcf merged_snps.vcf.gz

bcftools sort merged_snps.vcf.gz | \
bcftools norm -d snps -Oz -o deduplicated.vcf.gz
tabix -p vcf deduplicated.vcf.gz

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



