set.seed(1)

##### Libraries
suppressPackageStartupMessages({
library(tidyverse)
library(jsonlite)
library(data.table) 

})




##### CNV extraction function (null-safe)

extract_cnv <- function(json_path) {
  con <- gzfile(json_path, "rb")
  on.exit(close(con))
  
  json_data <- fromJSON(con, simplifyVector = FALSE)
  positions <- if (is.null(json_data$positions)) list() else json_data$positions

  cnv_list <- lapply(positions, function(entry) {

    if (!is.null(entry$id) && grepl("DRAGEN:(GAIN|LOSS|CNLOH)", entry$id)) {
      sample <- entry$samples[[1]]

      
      # collect HGNC symbols if present
      hgnc_symbols <- if (!is.null(entry$variants)) {
        unique(na.omit(unlist(lapply(entry$variants, function(v) {
          if (!is.null(v$transcripts)) {
            sapply(v$transcripts, function(tx) ifelse(is.null(tx$hgnc), NA, tx$hgnc))
          }
        }))))
      } else NA
      
      data.frame(
        chromosome = ifelse(is.null(entry$chromosome), NA, entry$chromosome),
        start = ifelse(is.null(entry$position), NA, entry$position),
        end = ifelse(is.null(entry$svEnd), NA, entry$svEnd),
        copyNumber = ifelse(is.null(sample$copyNumber), NA, sample$copyNumber),
        minorHaplotypeCopyNumber = ifelse(is.null(sample$minorHaplotypeCopyNumber), NA, sample$minorHaplotypeCopyNumber),
        Sample_Barcode = json_data$samples[[1]]$id,
        stringsAsFactors = FALSE
      )
    } else NULL
  })
  
  bind_rows(cnv_list)
}


##### combined maf, cnv and tumor_content

match_cnv_to_mutations_fast <- function(mutations, cnv, tumor_content) {
print("B")  
mutations <- mutations %>% as.data.frame() %>%
    mutate(#sample_id = ifelse(sample_id =="E7P1_P05_A", "E7P1N05F1",
            #           ifelse(sample_id =="E7P1_P05_B", "E7P1N05F2", sample_id)),
            chrom = gsub("^chr", "", chrom),
             pos_start = as.numeric(pos)-1,
             pos_end = as.numeric(pos)
      )# %>% dplyr::select( - pos ) #mutation_id, sample_id, chrom, pos_start, pos_end, 


    #filter(HGVSc!=".") %>% 
 #   dplyr::select(Hugo_Symbol, Chromosome, Start_Position, End_Position, Tumor_Sample_Barcode, Variant_Frequencies, Total_Depth, Allele_Depths, HGVSc, Tumor_Seq_Allele2) %>%
  #  separate(Allele_Depths, sep = ",", c("ref_counts", "alt_counts"))

  
  cnv <- cnv  %>% dplyr::select( chromosome, start, end, Sample_Barcode, copyNumber, minorHaplotypeCopyNumber) %>%
        mutate(chrom = gsub("^chr", "", chromosome)) %>% select(-chromosome)
print(str(mutations))
 print(str(cnv))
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
  
print("Matched")
print(str(for_pyclone))
  return(for_pyclone)
  
  
}



# Write header once
#fwrite(
df <- data.frame(
  mutation_id = character(),
  sample_id = character(),
  ref_counts = integer(),
  alt_counts = integer(),
  major_cn = integer(),
  minor_cn = integer(),
  normal_cn = integer(),
  tumour_content = numeric()
  
) #, file = "data/E7P1_P05/pyclone_input_all_mut_cnv.tsv",sep = "\t",  col.names = TRUE)

cnv_data <- data.frame(
        chromosome = character(),
        start = integer(),
        end = integer(),
        copyNumber = integer(),
        minorHaplotypeCopyNumber = integer(),
        Sample_Barcode = character(),  
        stringsAsFactors = FALSE
      )

###### run functions
sample_ids <- c("E7P1N05F1", "E7P1N05F2")
 mut_data <-  read.table("data/E7P1_P05/pyclone_vi_input_all_mut.tsv", sep ="\t",header = TRUE)
 mut_data <- mut_data %>% mutate(sample_id = sample,
                                 alt_counts = alt_count,
                                 ref_counts = ref_count) %>% select(-c(sample, alt_count, ref_count))
 cat("mut done\n")
 tumor_content <- read.table( "data/E7P1_P05/tumour_content.tsv", sep ="\t", header = TRUE)
 tumor_content <- tumor_content %>% #separate(sample_id , sep ="_", c(NA, "sample_id"))%>%
                 mutate(#sample_id = stringr::str_replace( sample_id,"P", "E7P1N"),
                        sample_id = ifelse(sample_id =="P05P1_P05F1", "E7P1_P05_A",
                                    ifelse(sample_id =="P05P2_P05F2", "E7P1_P05_B", sample_id)) )
str(tumor_content)
 cnv_data <- read.table("data/E7P1_P05/cnv/cnv_counts_all_sample.tsv", sep ="\t",header = TRUE)
str(cnv_data)
#for (i in sample_ids) {
   #i <- sample_ids[i]
 # cat("Processing sample_id: ", i,"in",sample_ids, "\n")
 # json_files <- list.files("data/E7P1_P05/cnv",  pattern = paste0(i,".*\\.json.gz$"), full.names = TRUE)
 # print(json_files)
 # cnv_data <-rbind(cnv_data, extract_cnv(json_files))
 #}
#print(str(cnv_data))
  combined <- match_cnv_to_mutations_fast(mut_data, cnv_data, tumor_content)
  for_pyclone <- combined %>% mutate(major_cn = as.numeric(ifelse(is.na(major_cn), 2, major_cn)) )
  
  fwrite(for_pyclone, "data/E7P1_P05/pyclone_input_all_mut_cnv_v2.tsv", sep = "\t", append = FALSE, col.names =TRUE)
  #fwrite(for_clonevol,paste0(results,"temp/", i,"_clonevol.tsv"), sep = "\t", append = FALSE, col.names = TRUE)

  
  rm(cnv_data); rm(mut_data); rm(tumor_content); rm(combined);
  
  


