library(dplyr)
library(data.table)
library(stringr)
library(coloc)


qtl_coloc <- function(df, gwas_sampleSize, qtl_sampleSize, prefix, SNP_cojo, case_is_ieQTL = 'FALSE'){
    coloc_res <- data.frame()
    for (phenotype in unique(df$pheno_id)){
        mid <- df %>% filter(pheno_id == phenotype) %>% distinct() %>% as.data.frame()
        cat('======', phenotype, nrow(mid), '======\n')
        ctrl_coloc <- list(beta=mid$BETA, pvalues=mid$P, varbeta = mid$SE^2, 
                        snp=mid$variant_id, type="quant", N=rep(gwas_sampleSize, nrow(mid)),
                        MAF=as.numeric(ifelse(mid$Freq <= 0.5, mid$Freq, 1-mid$Freq)))

        if (case_is_ieQTL == 'FALSE'){
            case_coloc <- list(beta=mid$beta_g1, pvalues=mid$pval_g1, varbeta = mid$beta_se_g1^2, 
                            snp=mid$variant_id, type="quant", N=rep(qtl_sampleSize, nrow(mid)),
                            MAF=as.numeric(ifelse(mid$af <= 0.5, mid$af, 1-mid$af)))
        }else{
            case_coloc <- list(beta=mid$beta_g2, pvalues=mid$pval_g2, varbeta = mid$beta_se_g2^2, 
                            snp=mid$variant_id, type="quant", N=rep(qtl_sampleSize, nrow(mid)),
                            MAF=as.numeric(ifelse(mid$af <= 0.5, mid$af, 1-mid$af)))
        }

        coloc.res <- coloc.abf(dataset1=ctrl_coloc, dataset2=case_coloc)
        #### save all result
        all_results <- as.data.frame(coloc.res$results)
        variant_PP.H4 <- max(all_results$SNP.PP.H4)
        variant_coloc <- all_results$snp[which(all_results$SNP.PP.H4 == variant_PP.H4)][1]
        #### save summary
        results <- as.data.frame(t(as.matrix(coloc.res$summary)))
        results$gene <- unique(mid$group_id)
        results$variant <- variant_coloc
        results$variant_PP.H4 <- variant_PP.H4
        results$gwas_P <- mid$P[mid$variant_id == variant_coloc]
        results$qtl <- phenotype
        if (case_is_ieQTL == 'FALSE'){
            results$qtl_P <- mid$pval_g1[mid$variant_id == variant_coloc]
            results$qtl_P_threshold <- unique(mid$pval_g1_threshold)
        }else{
            results$qtl_P <- mid$pval_g2[mid$variant_id == variant_coloc]
            results$qtl_P_threshold <- unique(mid$pval_g2_threshold)
        }         
        results$type <- prefix
        results$SNP_nums <- nrow(mid)
        results$SNP_cojo <- SNP_cojo

        #### save
        coloc_res <- rbind(coloc_res, results) %>% distinct()
    }
    #### save
    return(coloc_res)
}



load_qtl <- function(pair_qtl_file, leading_qtl_file, group_qtl_file){
    #### qtl pairs
    pair_qtl_df <- na.omit(fread(pair_qtl_file))
    if (grepl('/eQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(qval_g1 < 0.05 & pval_g1 < pval_g1_threshold) %>% mutate(group_id = pheno_id)
        df <- pair_qtl_df %>% inner_join(leading_qtl_df[, c('pheno_id', 'pval_g1_threshold', 'qval_g1', 'group_id')],  by = c("pheno_id")) %>% filter(qval_g1 < 0.05)

    }else if (grepl('/asQTL|/sQTL', leading_qtl_file)){
        #### leading qtl
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(qval_g1 < 0.05 & pval_g1 < pval_g1_threshold) 
        #### pair qtl
        group_qtl_df <- fread(group_qtl_file, header = F, sep = '\t') %>% rename(pheno_id = V1, group_id = V2)
        qtl_all <- pair_qtl_df %>% inner_join(group_qtl_df, by = 'pheno_id') %>% inner_join(leading_qtl_df[, c('group_id', 'pval_g1_threshold', 'qval_g1')],  by = c("group_id"))
        target <- qtl_all %>% filter(pval_g1 < pval_g1_threshold & qval_g1 < 0.05) %>% distinct()
        df <- qtl_all %>% filter(pheno_id %in% target$pheno_id)

    }else if(grepl('/isoQTL|/irQTL', leading_qtl_file)){
        #### leading qtl
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(group_size >= 2 & qval_g1 < 0.05 & pval_g1 < pval_g1_threshold)
        #### pair qtl
        group_qtl_df <- fread(group_qtl_file, header = F, sep = '\t') %>% rename(pheno_id = V1, group_id = V2)
        qtl_all <- pair_qtl_df %>% inner_join(group_qtl_df, by = 'pheno_id') %>% inner_join(leading_qtl_df[, c('group_id', 'pval_g1_threshold', 'qval_g1')],  by = c("group_id"))
        target <- qtl_all %>% filter(pval_g1 < pval_g1_threshold & qval_g1 < 0.05) %>% distinct()
        df <- qtl_all %>% filter(pheno_id %in% target$pheno_id)

    }else if(grepl('/ieQTL', leading_qtl_file) & grepl('ceQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(qval_g2 < 0.05 & pval_g2 < pval_g2_threshold) %>% mutate(group_id = pheno_id)
        df <- pair_qtl_df %>% inner_join(leading_qtl_df[, c('pheno_id', 'pval_g2_threshold', 'qval_g2', 'group_id')],  by = c("pheno_id"))
        
    }else if(grepl('/iisoQTL', leading_qtl_file) & grepl('ceQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(group_size >= 2 & qval_g2 < 0.05 & pval_g2 < pval_g2_threshold)
        #### pair qtl
        group_qtl_df <- fread(group_qtl_file, header = F, sep = '\t') %>% rename(pheno_id = V1, group_id = V2)
        qtl_all <- pair_qtl_df %>% inner_join(group_qtl_df, by = 'pheno_id') %>% inner_join(leading_qtl_df[, c('group_id', 'pval_g2_threshold', 'qval_g2')],  by = c("group_id"))
        target <- qtl_all %>% filter(pval_g2 < pval_g2_threshold & qval_g2 < 0.05) %>% distinct()
        df <- qtl_all %>% filter(pheno_id %in% target$pheno_id)

    }else if(grepl('/ieQTL', leading_qtl_file) & grepl('metabolite', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(qval_g2 < 0.05 & pval_g2_acat < 0.05) %>% mutate(group_id = pheno_id)
        df <- pair_qtl_df %>% inner_join(leading_qtl_df[, c('pheno_id', 'pval_g2_acat', 'qval_g2', 'group_id')],  by = c("pheno_id")) %>% rename(pval_g2_threshold = pval_g2_acat) 

    }else if(grepl('/iisoQTL', leading_qtl_file) & grepl('metabolite', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(group_size >= 2 & pval_g2_acat < 0.05 & qval_g2 < 0.05)
        #### pair qtl
        acat_df <- fread(paste0(dirname(leading_qtl_file), '/', gsub('.cis_qtl.txt.gz', '', basename(leading_qtl_file)), '.cis_qtl.detail.txt.gz')) %>% filter(pval_g2_acat < 0.05) %>% select(group_id, pheno_id, pval_g2_acat)
        group_qtl_df <- fread(group_qtl_file, header = F, sep = '\t') %>% rename(pheno_id = V1, group_id = V2)
        qtl_all <- pair_qtl_df %>% inner_join(group_qtl_df, by = 'pheno_id') %>% 
            inner_join(leading_qtl_df[, c('group_id', 'qval_g2')],  by = c("group_id")) %>% 
            inner_join(acat_df, by = c("group_id", 'pheno_id')) %>% 
            distinct() 
        target <- qtl_all %>% filter(pval_g2_acat < 0.05 & qval_g2 < 0.05) %>% distinct() 
        df <- qtl_all %>% filter(pheno_id %in% target$pheno_id) %>% rename(pval_g2_threshold = pval_g2_acat) 
    }
    return (df)
}


load_lead_qtl <- function(leading_qtl_file){
    #### leading qtl 
    if (grepl('/eQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(qval_g1 < 0.05 & pval_g1 < pval_g1_threshold) %>% mutate(group_id = pheno_id)
    }else if (grepl('/asQTL|/sQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(qval_g1 < 0.05 & pval_g1 < pval_g1_threshold) 
    }else if(grepl('/isoQTL|/irQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(group_size >= 2 & qval_g1 < 0.05 & pval_g1 < pval_g1_threshold)
    }else if(grepl('/ieQTL', leading_qtl_file) & grepl('ceQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(qval_g2 < 0.05 & pval_g2 < pval_g2_threshold) %>% mutate(group_id = pheno_id)
    }else if(grepl('/iisoQTL', leading_qtl_file) & grepl('ceQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(group_size >= 2 & qval_g2 < 0.05 & pval_g2 < pval_g2_threshold)
    }else if(grepl('/ieQTL', leading_qtl_file) & grepl('metabolite', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(qval_g2 < 0.05 & pval_g2_acat < 0.05) %>% mutate(group_id = pheno_id)
    }else if(grepl('/iisoQTL', leading_qtl_file) & grepl('metabolite', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(group_size >= 2 & pval_g2_acat < 0.05 & qval_g2 < 0.05)
    }
    return (leading_qtl_df)
}



library(optparse)
option_list <- list(
    make_option(c("--gwas"), type = "character", default = NULL, help = "GWAS summary file"),
    make_option(c("--gwas_cojo"), type = "character", default = NULL, help = "GWAS COJO file"),
    make_option(c("--outdir"), type = "character", default = NULL, help = "Output path"),
    make_option(c("--stage"), type = "character", default = "All", help = "QTL period/stage"),
    make_option(c("--case_is_ieQTL"), type = "character", default = 'F', help = "Whether molQTL is iQTL")
)
opt <- parse_args(OptionParser(option_list = option_list))

gwas_file <- opt$gwas
gwas_cojo_file <- opt$gwas_cojo
output_dir <- opt$outdir
stage <- opt$stage
case_is_ieQTL <- opt$case_is_ieQTL


print(gwas_file)
print(gwas_cojo_file)
print(output_dir)

dir.create(output_dir, recursive = TRUE)
setwd(output_dir)


trait <- gsub('.fastGWA|.mlma', '', basename(gwas_file))


gtex_freq <- fread('/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/wgs_all.renamed.freq.frq')
bim <- fread(
    '/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/wgs_all.renamed.bim',header = FALSE)

colnames(bim) <- c("CHR_bim", "variant_id", "CM", "POS_bim", "BIM_A1", "BIM_A2")

gtex_freq <- gtex_freq %>% mutate(variant_id = SNP)
    
gtex_freq <- gtex_freq %>%
    left_join(
        bim %>% select(variant_id, CHR_bim, POS_bim),
        by = "variant_id")
cat("Total variants in freq:", nrow(gtex_freq), "\n")
cat("Variants without BIM position:", sum(is.na(gtex_freq$POS_bim)), "\n")
gtex_freq <- gtex_freq %>%
    select(variant_id, CHR = CHR_bim, POS = POS_bim, A1, A2)



#### 1. 构建染色体编号转换表
chr_map <- data.table(
    chr_num = as.character(1:30),
    chr_nc  = paste0("NC_", sprintf("%06d", 37328:37357), ".1")
)

map_chr_to_nc <- function(x){
    x <- as.character(x)
    out <- chr_map$chr_nc[match(x, chr_map$chr_num)]
    ifelse(is.na(out), x, out)
}

is_sv_id <- function(x){
    grepl("^(INS|DEL)\\.", x)
}
#### =========================
#### GWAS information
#### =========================
gwas_data <- fread(gwas_file) 

if (endsWith(gwas_file, "mlma")){
    gwas_sampleSize <- 16283
    names(gwas_data) <- c(
        'CHR', 'variant_id', 'POS', 'A1', 'A2', 
        'Freq', 'BETA', 'SE', 'P')
} else if (endsWith(gwas_file, "fastGWA")){
    gwas_sampleSize <- min(unique(gwas_data$N))
    gwas_data <- gwas_data %>% 
        select(CHR, SNP, POS, A1, A2, AF1, BETA, SE, P)
    names(gwas_data) <- c(
        'CHR', 'variant_id', 'POS', 'A1', 'A2', 
        'Freq', 'BETA', 'SE', 'P' )}
gwas_data[, CHR_old := as.character(CHR)]
gwas_data[, CHR := map_chr_to_nc(CHR)]
gwas_data[, variant_id := ifelse(
    is_sv_id(variant_id),
    variant_id,
    paste0(CHR, ":", POS)
)]
#### =========================
#### COJO information
#### =========================
gwas_cojo_df <- fread(gwas_cojo_file)
gwas_cojo_df[, Chr_old := as.character(Chr)]
gwas_cojo_df[, Chr := map_chr_to_nc(Chr)]
gwas_cojo_df[, SNP := ifelse(
    is_sv_id(SNP),
    SNP,
    paste0(Chr, ":", bp)
)]


source('/public/home/99017/02users/sj/SV_GTEx/10GWAS_coloc/run_adjust_allel.R')
gwas_data <- harmonize_alleles(gtex_freq, gwas_data, beta_col='BETA')


coloc_result <- data.frame()
file_path <- '/public/home/99017/02users/sj/SV_GTEx/07molQTL_coloc/file_path.txt'
file_paths <- fread(file_path)
file_paths_sub <- file_paths[file_paths$period == stage, ]
qtl_list <- unique(file_paths_sub$molQTL)
is_interaction_qtl <- function(x){
    grepl("ieQTL|iisoQTL", x)
}

clean_group_file <- function(x){
    if (length(x) == 0 || is.na(x) || x %in% c("", "NA", "NaN")) {
        return("")
    } else {
        return(x)
    }
}

find_pair_qtl_file <- function(pair_qtl_path, chr, molQTL){
    hit <- grep(
        paste0("pairs.", chr, ".txt.gz"),
        pair_qtl_path,
        fixed = TRUE,
        value = TRUE)
    if (length(hit) > 1) {
        qtl_tokens <- strsplit(molQTL, "_")[[1]]
        for (tok in qtl_tokens) {
            hit <- hit[grepl(tok, hit)]
        }
    }
    
    if (length(hit) == 0) {
        stop("No pair QTL file found for chr = ", chr, ", molQTL = ", molQTL)
    }
    
    if (length(hit) > 1) {
        stop(
            "Multiple pair QTL files found for chr = ", chr, 
            ", molQTL = ", molQTL, "\n",
            paste(hit, collapse = "\n")
        )
    }
    
    return(hit[1])
}


for (case_molQTL in qtl_list){
    qtl_info <- file_paths_sub[file_paths_sub$molQTL == case_molQTL, ]
    if (nrow(qtl_info) != 1) {
        stop("file_path.txt 中 ", case_molQTL, " 对应的记录不是 1 行，请检查。")
    }
    case_pair_qtl_path_dir <- qtl_info$qtl_pair_path
    case_leading_qtl_file <- qtl_info$qtl_leading_file
    case_group_qtl_file <- clean_group_file(qtl_info$group_file)
    qtl_sampleSize <- as.numeric(qtl_info$sample_size)
    case_is_ieQTL <- ifelse(is_interaction_qtl(case_molQTL), "TRUE", "FALSE")
    pair_qtl_path <- list.files(
        path = case_pair_qtl_path_dir,
        pattern = "\\.cis_qtl_pairs",
        full.names = TRUE,
        recursive = TRUE
    )
    if (length(pair_qtl_path) == 0) {
        stop("No cis_qtl_pairs files found in: ", case_pair_qtl_path_dir)
    }
    
    chr_vec <- unique(gwas_cojo_df$Chr)
    for (chr in chr_vec){
        cojo_snps <- unique(gwas_cojo_df$SNP[gwas_cojo_df$Chr == chr])
        if (length(cojo_snps) == 0) {
            next
        }
        pair_qtl_file <- tryCatch({
            find_pair_qtl_file(pair_qtl_path, chr, case_molQTL)
        }, error = function(e){
            cat("Skip:", conditionMessage(e), "\n")
            return(NA)
        })
        if (is.na(pair_qtl_file)) {
            next
        }
        qtl_df <- tryCatch({
            load_qtl(pair_qtl_file, case_leading_qtl_file, case_group_qtl_file)
        }, error = function(e){
            cat("load_qtl error:", conditionMessage(e), "\n")
            return(NULL)
        })
        if (is.null(qtl_df) || nrow(qtl_df) == 0) {
            cat("No QTL data after load_qtl:", case_molQTL, chr, "\n")
            next
        }

        for (snp in cojo_snps){
            cat('COJO SNP:', snp, '\n')
            tryCatch({
                #### GWAS information
                snp_range <- gwas_cojo_df[gwas_cojo_df$SNP == snp, ][1, ]
                gwas_df <- gwas_data %>% 
                    filter(
                        CHR == snp_range$Chr,
                        POS >= snp_range$bp - 1000000,
                        POS <= snp_range$bp + 1000000
                    )
                if (nrow(gwas_df) == 0) {
                    cat("No GWAS variants around:", snp, "\n")
                    next
                }
                df <- gwas_df %>% 
                    inner_join(qtl_df, by = c('variant_id' = 'variant_id'))
                if (nrow(df) > 0){
                    prefix <- paste0(case_molQTL, "_", stage)
                    coloc_mid <- qtl_coloc(
                        df = df,
                        gwas_sampleSize = gwas_sampleSize,
                        qtl_sampleSize = qtl_sampleSize,
                        prefix = prefix,
                        SNP_cojo = snp,
                        case_is_ieQTL = case_is_ieQTL
                    )
                    coloc_mid$molQTL <- case_molQTL
                    coloc_mid$stage <- stage
                    coloc_mid$chr <- chr
                    coloc_result <- rbind(coloc_result, coloc_mid)
                    
                } else {
                    cat('Warning: no shared GWAS-QTL variants:', case_molQTL, '-', snp, '\n')
                }
                rm(gwas_df)
                rm(df)
                gc()
                
            }, error = function(e){
                cat('Error:', case_molQTL, chr, snp, '\n')
                cat('Message:', conditionMessage(e), '\n')
            })
        }
        rm(qtl_df)
        gc()
    }
}

#### SAVE
write.csv(
    coloc_result,
    file = paste0(output_dir, '/', trait, '_multiQTL_coloc.csv'),
    row.names = FALSE,
    quote = FALSE)




