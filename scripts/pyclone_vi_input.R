
set.seed(1)

# =============================
# Libraries
# =============================
library(tidyverse)
# BiocManager::install("maftools")
library(maftools)
library(jsonlite)
library(data.table)   # fread, fwrite
# library(biomaRt)


# =============================
# Combine MAF files (null-safe)
# =============================
# maf_files <- list.files(maf_dir, pattern = "\\.maf$", full.names = TRUE)
# maf_files <- list.files(maf_dir, pattern = "E7P1N05P1_E7P1N05F1.refseq.maf", full.names = TRUE)

# combined_maf <- map_dfr(maf_files, function(f) {

mutation <- function(maf_path) {
  maf <- fread(maf_path, sep = "\t", quote = "")
  
  if (nrow(maf) == 0) return(NULL)
  
  # Ensure source_file column exists
  maf[, source_file := ifelse(!"source_file" %in% colnames(maf), basename(maf_path), maf$source_file)]
  
  # Make sure all expected columns exist
  expected_cols <- c("Hugo_Symbol","Chromosome","Start_Position","End_Position",
                     "Variant_Classification","Variant_Type","Reference_Allele",
                     "Tumor_Seq_Allele2", "dbSNP_RS", "Tumor_Sample_Barcode","source_file", 
                     "HGVSc", "HGVSp", "HGVSp_Short", "Protein_position", "Codons", "EXON", "IMPACT", 
                     "Variant_Frequencies", "Total_Depth", "Allele_Depths")
  
  for (col in expected_cols) {
    if (!col %in% colnames(maf)) {
      maf[, (col) := NA]
    }
  }
  
  maf[, ..expected_cols]
}


# fwrite(combined_maf, paste0(i,"_mutation_data.csv") )

# =============================
# CNV extraction function (null-safe)
# =============================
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
        svLength = ifelse(is.null(entry$svLength), NA, entry$svLength),
        cytogeneticBand = ifelse(is.null(entry$cytogeneticBand), NA, entry$cytogeneticBand),
        id = entry$id,
        quality = ifelse(is.null(entry$quality), NA, entry$quality),
        copyNumber = ifelse(is.null(sample$copyNumber), NA, sample$copyNumber),
        minorHaplotypeCopyNumber = ifelse(is.null(sample$minorHaplotypeCopyNumber), NA, sample$minorHaplotypeCopyNumber),
        segmentMean = ifelse(is.null(sample$segmentMean), NA, sample$segmentMean),
        hgnc = paste(hgnc_symbols, collapse = "; "),
        segmentMean = ifelse(is.null(sample$segmentMean), NA, sample$segmentMean),
        Sample_Barcode = json_data$samples[[1]]$id,
        stringsAsFactors = FALSE
      )
    } else NULL
  })
  
  bind_rows(cnv_list)
}


# =============================
# combined maf, cnv and tumor_content
# =============================

match_cnv_to_mutations_fast <- function(mutations, cnv, tumor_content) {
  mutations <- mutations %>% as.data.frame() %>% 
    #filter(HGVSc!=".") %>% 
    dplyr::select(Hugo_Symbol, Chromosome, Start_Position, End_Position, Tumor_Sample_Barcode, Variant_Frequencies, Total_Depth, Allele_Depths, HGVSc, Tumor_Seq_Allele2) %>%
    separate(Allele_Depths, sep = ",", c("ref_counts", "alt_counts"))

  
  cnv <- cnv %>% dplyr::select(hgnc, chromosome, start, end, Sample_Barcode, copyNumber, minorHaplotypeCopyNumber) 
  
  setDT(mutations)
  setDT(cnv)
  
  # Clean chromosome names
  mutations[, chrom := gsub("^chr", "", Chromosome)]
  cnv[, chrom := gsub("^chr", "", chromosome)]
  
  # Set keys for overlap join
  setkey(cnv, chrom, start, end)
  
  # Create temporary columns for mutation positions
  mutations[, `:=`(
    pos_start = Start_Position-1,
    pos_end = Start_Position
  )]
  
  # Perform overlap join
  matched <- foverlaps(mutations, cnv, 
                       by.x = c("chrom", "pos_start", "pos_end"),
                       by.y = c("chrom", "start", "end"),
                       nomatch = NA)
  
  # Calculate major_cn and handle missing values
  matched[, major_cn := ifelse(is.na(copyNumber), 2, copyNumber - minorHaplotypeCopyNumber)]
  matched[, minor_cn := ifelse(is.na(minorHaplotypeCopyNumber), 1, minorHaplotypeCopyNumber)]
  matched[, normal_cn := 2]
  matched[, tumour_content := tumor_content$tumour_content[grepl( sub(".*(.{4})$", "\\1", i) , tumor_content$sample_id)] ]
  matched[, mutation_id := paste0(Chromosome, ":", Start_Position, ":", Tumor_Seq_Allele2)]
  
  setnames(matched, old = c( "Tumor_Sample_Barcode"), new = c( "sample_id"))
        
  
  # Select final columns
  for_pyclone <- matched[, .(mutation_id, 
                        sample_id, ref_counts, alt_counts, major_cn, minor_cn, normal_cn, tumour_content)]
  
  for_pyclone <- matched[, .(mutation_id, 
                             sample_id, Hugo_Symbol, Variant_Frequencies, ref_counts, alt_counts, Total_Depth, IMPACT)]
  colnames(for_clonevol) <- c("mutation_id", "sample_id", "gene", "vaf", "ref.count", "var.count", "depth", "IMPACT")
  colnames(for_clonevol)[4:ncol(for_clonevol)] <- paste0(for_clonevol$sample_id[1],"_",colnames(for_clonevol)[4:ncol(for_clonevol)] )
  for_clonevol <- for_clonevol %>% dplyr::select(-sample_id)
  
  # return(result)
  return(list(pyclone = for_pyclone, clonevol = for_clonevol))
  
  
}






# =============================
# Paths
# =============================

dat_dir <- "/home/rs2398/hinrichs_lab/for_Rajalaxmi/E7P1-Pt5/"
results <- "/projects/sd948/Raji/helix/data/E7P1-Pt5/"
maf_dir <- dat_dir
json_dir <- dat_dir
# working dir





# Write header once
fwrite(data.frame(
  mutation_id = character(),
  sample_id = character(),
  ref_counts = integer(),
  alt_counts = integer(),
  major_cn = integer(),
  minor_cn = integer(),
  normal_cn = integer(),
  tumour_content = numeric()
  
), file = paste0(results,"input_pyclone_vi.tsv"),sep = "\t",  col.names = TRUE)


# =============================
# run functions
# =============================
sample_ids <- c("P1N05F2","P1N05F1")
for (i in sample_ids) {
  cat("Processing:", i, "\n")
  json_files <- list.files(json_dir, pattern = paste0(i,".*\\.json.gz$"), full.names = TRUE)
  maf_files <- list.files(maf_dir, pattern = paste0(i,".*\\.maf$"), full.names = TRUE)
  tumor_content <- read.csv(paste0(dat_dir,"tumour_content.tsv"), sep ="\t") 
  cnv_data <- extract_cnv(json_files)
  # cat("Processing:mutations", "\n")
  mut_data <- mutation(maf_files)
  # cat("Processing:combine", "\n")
  combined <- match_cnv_to_mutations_fast(mut_data, cnv_data, tumor_content)
  for_pyclone <- combined$pyclone
  for_clonevol <- combined$clonevol

  if (!is.null(cnv_data) && nrow(cnv_data) > 0) {
    cnv_data$source_file <- basename(json_files)
    # fwrite(cnv_data, paste0(results,i,"_cnv_data.csv"), append = FALSE, col.names = TRUE)
  } else {
    return(paste0("No cnv data"))
    }
  # fwrite(mut_data, paste0(results,i,"_mut_data.csv"), append = FALSE, col.names = TRUE)
  
  fwrite(for_pyclone, paste0(results,"pyclone_vi_input.tsv"), sep = "\t", append = TRUE, col.names = FALSE)
  fwrite(for_clonevol, paste0(results,"clonevol_",i,"_input.tsv"), sep = "\t", append = FALSE, col.names = TRUE)
  print("Shared muatations within samples")
  print(for_pyclone %>%  group_by(mutation_id) %>% count(mutation_id) %>% arrange(desc(n)) %>% filter(n>1))
  

  
  rm(cnv_data); rm(mut_data); rm(tumor_content); rm(combined);
  
  
}

all_mut <- fread(paste0(results,"input_pyclone_vi.tsv") ,sep = "\t", quote = "")
print("Shared muatations across samples")
print(all_mut %>%  group_by(mutation_id) %>% count(mutation_id) %>% arrange(desc(n)) %>% filter(n>1))

rm(all_mut)




file_list <- list.files(results, pattern = ".*clonevol.*\\.tsv$",  full.names = TRUE)

# Read all files into a list of data.tables
data_list <- lapply(file_list, fread, sep = "\t", quote = "")


# Assuming first file is the main/base dataset
joined_data <- data_list[[1]]

# Left join all datasets based on a common key (e.g., "id")

for (i in 2:length(data_list)) {
  joined_data <- left_join(joined_data, data_list[[i]], 
                       by = c("mutation_id", "Hugo_Symbol") ) 
}

fwrite(joined_data, paste0(results,"clonevol_input.tsv"), sep = "\t", append = FALSE, col.names = TRUE)

if(nrow(joined_data)>0 & file.exists(paste0(results,"clonevol_input.tsv")) ){
  file.remove(file_list)
}

rm(data_list); rm(joined_data);
