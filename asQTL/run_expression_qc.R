library(dplyr)
library(data.table)
library(tidyr)
rm(list=ls())


library(optparse)
option_list <- list(
    make_option(c("-c", "--count"), type = "character", default = FALSE, help = "Count file"),
    make_option(c("-t", "--tpm"), type = "character", default = FALSE, help = "TPM file"),
    make_option(c("-g", "--gff"), type = "character", default = FALSE, help = "GFF file"),
    make_option(c("-o", "--output_dir"), type = "character", default = FALSE, help = "Output file name"),
    make_option(c("-s", "--sample_id"), type = "character", default = FALSE, help = "List of sample")
)
opt <- parse_args(OptionParser(option_list = option_list))
count_file <- opt$count
tpm_file <- opt$tpm
gff_file <- opt$gff
output_dir <- opt$output_dir
sample_id_file <- opt$sample_id
dir.create(output_dir)
setwd(output_dir)


#### expression qc
exp_Count <- read.delim(count_file, row.names = 1, sep=',')
exp_TPM <- read.delim(tpm_file, row.names = 1, sep=',')
sample_id <- read.table(sample_id_file, header=FALSE)

Count_qc <- exp_Count[apply(exp_Count > 6, 1, sum) > 0.2 * ncol(exp_Count), ]
TPM_qc <- exp_TPM[, colnames(exp_TPM) %in% sample_id$V1]
TPM_qc <- TPM_qc[(apply(TPM_qc > 0.1, 1, sum) > 0.2 * ncol(TPM_qc)) & (row.names(TPM_qc) %in% row.names(Count_qc)), ]

print(dim(sample_id))
print(dim(TPM_qc))

write.table(TPM_qc, paste0(output_dir, '/enhanced_lrRNA_isoform_TPM_qc.txt'), row.names=T, quote=F, sep='\t')

#### save gtf_qc for seQTL
gff_file_ext <- tools::file_ext(gff_file)
gff <- rtracklayer::import(gff_file, format = gff_file_ext)
gff_qc <- gff[gff$transcript_id %in% row.names(TPM_qc),]
rtracklayer::export(gff_qc, con = paste0(output_dir, '/ars_ucd2.0_enhanced_qc.gtf'), format = "GTF") 
