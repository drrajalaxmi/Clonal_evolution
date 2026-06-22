set.seed(1)

##### Libraries
suppressPackageStartupMessages({
library(tidyverse)
library(data.table) 

})

### from sankemake
# Read input files
mut_data <- fread(snakemake@input[['variant']])
cnv_data <- fread(snakemake@input[['cnv']])
tumor_content <- fread(snakemake@input[['tumor_content']])

# Use parameters
output <- snakemake@output[[1]]
output_dir <- snakemake@params[['output_dir']]


dir.create(output_dir)

##### combined maf, cnv and tumor_content

match_cnv_to_mutations_fast <- function(mutations, cnv, tumor_content) {
print("B")  
mutations <- mutations %>% as.data.frame() %>%
           mutate( chrom = gsub("^chr", "", chrom),
             pos_start = as.numeric(pos)-1,
             pos_end = as.numeric(pos)
      )# %>% dplyr::select( - pos ) #mutation_id, sample_id, chrom, pos_start, pos_end, 


  
  cnv <- cnv  %>% dplyr::select( chromosome, start, end, Sample_Barcode, copyNumber, minorHaplotypeCopyNumber) %>%
        mutate(chrom = gsub("^chr", "", chromosome)) %>% select(-chromosome)

  setDT(mutations)
  setDT(cnv)
  setDT(tumor_content)
  setkey(cnv, chrom,Sample_Barcode, start, end)

  # Perform overlap join
  matched <- foverlaps(mutations, cnv, 
                       by.x = c("chrom", "sample_id", "pos_start", "pos_end" ),
                       by.y = c("chrom", "Sample_Barcode",  "start", "end"),
                       type='within',
                          nomatch = NA)
  # Calculate major_cn and handle missing values
  matched[, minor_cn := ifelse(is.na(minorHaplotypeCopyNumber), 1, minorHaplotypeCopyNumber)]
  matched[, major_cn := ifelse(is.na(copyNumber), 1, copyNumber - minorHaplotypeCopyNumber)]
  matched[, major_cn := ifelse(major_cn ==0, 1, major_cn)]
  matched[, normal_cn := ifelse(chrom=="Y", 1, 2 )]
  matched <-  merge(matched, tumor_content, by = "sample_id", all.x = TRUE)

  # Select final columns
  for_pyclone <- matched[, .(mutation_id, 
                        sample_id, ref_counts, alt_counts, major_cn, minor_cn, normal_cn, tumour_content)]
  
  return(for_pyclone)
  
  
}




###### run functions

  combined <- match_cnv_to_mutations_fast(mut_data, cnv_data, tumor_content)
  for_pyclone <- combined %>% mutate(major_cn = as.numeric(ifelse(is.na(major_cn), 2, major_cn)) )  %>%
                           filter(!is.na(tumour_content))  %>%
                           filter(!minor_cn>major_cn)
  fwrite(for_pyclone, output, sep = "\t", append = FALSE, col.names =TRUE)

  
  rm(cnv_data); rm(mut_data); rm(tumor_content); rm(combined);
  
  


