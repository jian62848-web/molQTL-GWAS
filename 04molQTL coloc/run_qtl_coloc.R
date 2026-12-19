library(dplyr)
library(data.table)
library(stringr)
library(coloc)


qtl_coloc <- function(df, ctrl_sampleSize, case_sampleSize, prefix, case_is_ieQTL = 'FALSE'){
    coloc_res <- data.frame()
    for (phenotype1 in unique(df$pheno_id.x)){
        mid_df <- df[df$pheno_id.x == phenotype1, ] %>% distinct() %>% as.data.frame()
        for (phenotype2 in unique(mid_df$pheno_id.y)){
            cat(phenotype1, 'VS', phenotype2, '\n')
            mid <- mid_df[mid_df$pheno_id.y == phenotype2, ]

            ctrl_coloc <- list(beta=mid$beta_g1.x, pvalues=mid$pval_g1.x, varbeta = mid$beta_se_g1.x^2, 
                            snp=mid$variant_id, type="quant", N=rep(ctrl_sampleSize, nrow(mid)),
                            MAF=as.numeric(ifelse(mid$af.x <= 0.5, mid$af.x, 1-mid$af.x)))

            if (case_is_ieQTL == 'FALSE'){
                case_coloc <- list(beta=mid$beta_g1.y, pvalues=mid$pval_g1.y, varbeta = mid$beta_se_g1.y^2, 
                                snp=mid$variant_id, type="quant", N=rep(case_sampleSize, nrow(mid)),
                                MAF=as.numeric(ifelse(mid$af.y <= 0.5, mid$af.y, 1-mid$af.y)))
            }else{
                case_coloc <- list(beta=mid$beta_g2, pvalues=mid$pval_g2, varbeta = mid$beta_se_g2^2, 
                                snp=mid$variant_id, type="quant", N=rep(case_sampleSize, nrow(mid)),
                                MAF=as.numeric(ifelse(mid$af.y <= 0.5, mid$af.y, 1-mid$af.y)))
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
            if (case_is_ieQTL == 'FALSE'){
                results$ctrl_pval_g2 <- mid$pval_g1.x[mid$variant_id == variant_coloc]
                results$ctrl_pval_g2_threshold <- unique(mid$pval_g1_threshold.x)
                results$case_pval_g2 <- mid$pval_g1.y[mid$variant_id == variant_coloc]
                results$case_pval_g2_threshold <- unique(mid$pval_g1_threshold.y)
            }else{
                results$ctrl_pval_g2 <- mid$pval_g1.x[mid$variant_id == variant_coloc]    
                results$ctrl_pval_g2_threshold <- unique(mid$pval_g1_threshold)         
                results$case_pval_g2 <- mid$pval_g2[mid$variant_id == variant_coloc]
                results$case_pval_g2_threshold <- unique(mid$pval_g2_threshold)
            }   
            results$ctrl <- phenotype1
            results$case <- phenotype2     
            results$type <- prefix

            #### save
            coloc_res <- rbind(coloc_res, results)
        }
    }
    #### save
    coloc_res <- coloc_res %>% distinct()
    return(coloc_res)
}



load_qtl <- function(pair_qtl_file, leading_qtl_file, group_qtl_file){
    #### qtl pairs
    pair_qtl_df <- na.omit(fread(pair_qtl_file))
    #### leading qtl 
    if (grepl('/eQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(qval_g1 < 0.05 & pval_g1 < pval_g1_threshold) %>% mutate(group_id = pheno_id)
        df <- pair_qtl_df %>% inner_join(leading_qtl_df[, c('pheno_id', 'pval_g1_threshold', 'qval_g1', 'group_id')],  by = c("pheno_id")) %>% filter(qval_g1 < 0.05)

    }else if (grepl('/asQTL|/sQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(qval_g1 < 0.05 & pval_g1 < pval_g1_threshold) 
        group_qtl_df <- fread(group_qtl_file, header = F, sep = '\t') %>% rename(pheno_id = V1, group_id = V2)
        qtl_all <- pair_qtl_df %>% inner_join(group_qtl_df, by = 'pheno_id') %>% inner_join(leading_qtl_df[, c('group_id', 'pval_g1_threshold', 'qval_g1')],  by = c("group_id"))
        target <- qtl_all %>% filter(pval_g1 < pval_g1_threshold & qval_g1 < 0.05) %>% distinct()
        df <- qtl_all %>% filter(pheno_id %in% target$pheno_id)

    }else if(grepl('/isoQTL|/irQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(group_size >= 2 & qval_g1 < 0.05 & pval_g1 < pval_g1_threshold)
        group_qtl_df <- fread(group_qtl_file, header = F, sep = '\t') %>% rename(pheno_id = V1, group_id = V2)
        qtl_all <- pair_qtl_df %>% inner_join(group_qtl_df, by = 'pheno_id') %>% inner_join(leading_qtl_df[, c('group_id', 'pval_g1_threshold', 'qval_g1')],  by = c("group_id"))
        target <- qtl_all %>% filter(pval_g1 < pval_g1_threshold & qval_g1 < 0.05) %>% distinct()
        df <- qtl_all %>% filter(pheno_id %in% target$pheno_id)

    }else if(grepl('/ieQTL', leading_qtl_file) & grepl('ceQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(qval_g2 < 0.05 & pval_g2 < pval_g2_threshold) %>% mutate(group_id = pheno_id)
        df <- pair_qtl_df %>% inner_join(leading_qtl_df[, c('pheno_id', 'pval_g2_threshold', 'qval_g2', 'group_id')],  by = c("pheno_id"))
        
    }else if(grepl('/iisoQTL', leading_qtl_file) & grepl('ceQTL', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(group_size >= 2 & qval_g2 < 0.05 & pval_g2 < pval_g2_threshold)
        group_qtl_df <- fread(group_qtl_file, header = F, sep = '\t') %>% rename(pheno_id = V1, group_id = V2)
        qtl_all <- pair_qtl_df %>% inner_join(group_qtl_df, by = 'pheno_id') %>% inner_join(leading_qtl_df[, c('group_id', 'pval_g2_threshold', 'qval_g2')],  by = c("group_id"))
        target <- qtl_all %>% filter(pval_g2 < pval_g2_threshold & qval_g2 < 0.05) %>% distinct()
        df <- qtl_all %>% filter(pheno_id %in% target$pheno_id)

    }else if(grepl('/ieQTL', leading_qtl_file) & grepl('metabolite', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(qval_g2 < 0.05 & pval_g2_acat < 0.05) %>% mutate(group_id = pheno_id)
        df <- pair_qtl_df %>% inner_join(leading_qtl_df[, c('pheno_id', 'pval_g2_acat', 'qval_g2', 'group_id')],  by = c("pheno_id")) %>% rename(pval_g2_threshold = pval_g2_acat) 

    }else if(grepl('/iisoQTL', leading_qtl_file) & grepl('metabolite', leading_qtl_file)){
        leading_qtl_df <- fread(leading_qtl_file) %>% filter(group_size >= 2 & pval_g2_acat < 0.05 & qval_g2 < 0.05)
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


coloc_plot <- function(df, coloc_result, pos_info, genome_file, output_dir){
    coloc_result <- coloc_result %>%
        arrange(desc(PP.H4.abf)) %>%
        slice(1:10) %>%
        bind_rows(coloc_result %>% arrange(PP.H4.abf) %>% slice(1:10))

    for (i in 1:nrow(coloc_result)){      
        tryCatch({
            chr <- coloc_result$variant[i]
            ctrl_molQTL <- coloc_result$ctrl[i]
            case_molQTL <- coloc_result$case[i]
            gene <- coloc_result$gene[i]
            PP.H4 <- round(coloc_result$PP.H4.abf[i], 2) 

            ctrl_fn <- df[df$pheno_id.x == ctrl_molQTL, c('variant_id', 'pval_g1.x')] %>% rename(rsid=variant_id, pval=pval_g1.x) %>% distinct()
            case_fn <- df[df$pheno_id.y == case_molQTL, c('variant_id', 'pval_g1.y')] %>% rename(rsid=variant_id, pval=pval_g1.y) %>% distinct()
            
            ctrl_leadign_snp <- ctrl_fn[which.min(ctrl_fn$pval), ]$rsid
            case_leading_snp <- case_fn[which.min(case_fn$pval), ]$rsid

            #### target SNP
            target_snp <- ifelse(ctrl_leadign_snp == case_leading_snp, ctrl_leadign_snp, 'diff')

            ctrl_threshold <- unique(-log10(df$pval_g1_threshold.x[df$variant_id == ctrl_leadign_snp & df$pheno_id.x == ctrl_molQTL]))
            case_threshold <- unique(-log10(df$pval_g1_threshold.y[df$variant_id == case_leading_snp & df$pheno_id.y == case_molQTL]))

            #### lousezoom
            if (target_snp != 'diff'){
                #### calculate LD
                system(paste0('cd ', output_dir, '; ', 'plink --bfile ', genome_file, ' --ld-snp ', target_snp, ' --allow-extra-chr --r2 --ld-window 99999 --ld-window-kb 1000 --ld-window-r2 0 --cow --out snp_ld'))
                system(paste0('cd ', output_dir, '; ', 'rm  *.nosex *.log'))
                ld_info <- fread(paste0(output_dir, '/snp_ld.ld'), header=T)[, c('SNP_A', 'SNP_B', 'R2')]
                #### plot
                source('//QTLmapping/script/qtl_coloc/locuscompare_pleiotropic.R')
                p <- locuscompare_pleiotropic(in_fn1 = ctrl_fn, in_fn2 = case_fn, title1 = '', title2 = '', pos_info=pos_info, ld_info=ld_info, snp=target_snp, ctrl_threshold = ctrl_threshold, case_threshold = case_threshold) # title1 = ctrl_molQTL, title2 = case_molQTL, 
                prefix <- paste0(output_dir, '/same-', PP.H4, '-', ctrl_molQTL, '-', case_molQTL)
                ggsave(paste0(prefix, '.pdf'), p, width=3, height=4)

            }else{
                if ((ctrl_leadign_snp %in% unique(ctrl_fn$rsid)) & (case_leading_snp %in% unique(case_fn$rsid)) & target_snp == 'diff'){
                    #### calculate LD
                    system(paste0('cd ', output_dir, '; ', 'plink --bfile ', genome_file, ' --ld-snp ', ctrl_leadign_snp, ' --allow-extra-chr --r2 --ld-window 99999 --ld-window-kb 1000 --ld-window-r2 0 --cow --make-bed --out ld_ctrl'))
                    system(paste0('cd ', output_dir, '; ', 'plink --bfile ', genome_file, ' --ld-snp ', case_leading_snp, ' --allow-extra-chr --r2 --ld-window 99999 --ld-window-kb 1000 --ld-window-r2 0 --cow --make-bed --out ld_case'))
                    system(paste0('cd ', output_dir, '; ', 'rm *.fam *.bim *.bed *.nosex *.log'))
                    ld_info_ctrl <- fread(paste0(output_dir, '/ld_ctrl.ld'), header=T)[, c('SNP_A', 'SNP_B', 'R2')]
                    ld_info_case <- fread(paste0(output_dir, '/ld_case.ld'), header=T)[, c('SNP_A', 'SNP_B', 'R2')]
                    #### plot
                    source('/QTLmapping/script/qtl_coloc/locuscompare_different.R')
                    p <- locuscompare_different(in_fn1 = ctrl_fn, in_fn2 = case_fn, title1 = '', title2 = '', ld_fn1 = ld_info_ctrl, ld_fn2 = ld_info_case, pos_info=pos_info, ctrl_threshold = ctrl_threshold, case_threshold = case_threshold) # title1 = ctrl_molQTL, title2 = case_molQTL, 
                    prefix <- paste0(output_dir, '/diff-', PP.H4, '-', ctrl_molQTL, '-', case_molQTL)
                    ggsave(paste0(prefix, '.pdf'), p, width=3, height=4)
                    # system(paste0('cd ', output_dir, '; ', 'plink --bfile ', genome_file, ' --ld ', ctrl_leadign_snp, ' ', case_leading_snp, ' --allow-extra-chr --cow'))
                }
            }
        }, error=function(e){
            cat('Error: ', i, '----\n')
        })
    }
}



library(optparse)
option_list <- list(
    make_option(c("--stage"), type = "character", default = 'All', help = "Stage"),
    make_option(c("--ctrl_molQTL"), type = "character", default = 'eQTL', help = "Ctrl molQTL type"),
    make_option(c("--case_molQTL"), type = "character", default = FALSE, help = "Case molQTL type"),
    make_option(c("-o", "--output_dir"), type = "character", default = FALSE, help = "Output path"),
    make_option(c("--prefix"), type = "character", default = FALSE, help = "QTL summary file"),
    make_option(c("--case_is_ieQTL"), type = "character", default = FALSE, help = "Whether case molQTL is ieQTL")
)
opt <- parse_args(OptionParser(option_list = option_list))
stage <- opt$stage
ctrl_molQTL <- opt$ctrl_molQTL
case_molQTL <- opt$case_molQTL
output_dir <- opt$output_dir
prefix <- opt$prefix
case_is_ieQTL <- opt$case_is_ieQTL


dir.create(output_dir)
setwd(output_dir)

chr_list_file <- '/public/home/99017/02users/sj/SV_GTEx/07molQTL_coloc/Small_SV/chr.list'
file_path <- '/public/home/99017/02users/sj/SV_GTEx/07molQTL_coloc/Small_SV/file_path.txt'
chr_list <- read.table(chr_list_file, header=F)
file_paths <- read.table(file_path, header=T)
coloc_plot_dir <- paste0(output_dir, '/coloc_plot/', case_molQTL)
dir.create(coloc_plot_dir, recursive = TRUE)

#### SNP position
genome_file <- '/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/wgs_all.renamed'
pos_info <- fread('/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/wgs_all.renamed.bim')
pos_info <- pos_info[, c(2,1,4)]
names(pos_info) <- c('rsid', 'chr', 'position')

coloc_result <- data.frame()
for (chr in chr_list$V1){
    cat('=====', chr, '====\n')
    #### ctrl information
    ctrl_pair_qtl_path <- list.files(path = file_paths$qtl_pair_path[file_paths$molQTL == ctrl_molQTL & file_paths$period == stage], pattern = "\\.cis_qtl_pairs", full.names = TRUE)
    ctrl_pair_qtl_file <- ctrl_pair_qtl_path[grepl(chr, ctrl_pair_qtl_path) & grepl(paste0("(?=.*", strsplit(ctrl_molQTL, '_')[[1]], ")", collapse = ""), ctrl_pair_qtl_path, perl = TRUE)]
    ctrl_leading_qtl_file <- file_paths$qtl_leading_file[file_paths$molQTL == ctrl_molQTL & file_paths$period == stage] 
    ctrl_sampleSize <-  file_paths$sample_size[file_paths$molQTL == ctrl_molQTL & file_paths$period == stage] 
    ctrl_group_qtl_file <- file_paths$group_file[file_paths$molQTL == ctrl_molQTL & file_paths$period == stage]
    #### case information
    case_pair_qtl_path <- list.files(path = file_paths$qtl_pair_path[file_paths$molQTL == case_molQTL & file_paths$period == stage], pattern = "\\.cis_qtl_pairs", full.names = TRUE)
    case_pair_qtl_file <- case_pair_qtl_path[grepl(chr, case_pair_qtl_path)& grepl(paste0("(?=.*", strsplit(case_molQTL, '_')[[1]], ")", collapse = ""), case_pair_qtl_path, perl = TRUE)]
    case_leading_qtl_file <- file_paths$qtl_leading_file[file_paths$molQTL == case_molQTL & file_paths$period == stage]
    case_sampleSize <-  file_paths$sample_size[file_paths$molQTL == case_molQTL & file_paths$period == stage] 
    case_group_qtl_file <- file_paths$group_file[file_paths$molQTL == case_molQTL & file_paths$period == stage]

    ctrl_df <- load_qtl(ctrl_pair_qtl_file, ctrl_leading_qtl_file, ctrl_group_qtl_file)
    nrow(ctrl_df)
    case_df <- load_qtl(case_pair_qtl_file, case_leading_qtl_file, case_group_qtl_file)
    nrow(case_df)

    df <- ctrl_df %>% inner_join(case_df, by = c('group_id', 'variant_id'))

    coloc_mid <- qtl_coloc(df, ctrl_sampleSize, case_sampleSize, prefix, case_is_ieQTL)
    #### merge
    coloc_result <- rbind(coloc_result, coloc_mid)
    #### plot
    gc()
}
write.csv(coloc_result, file = paste0(output_dir, '/', prefix, '_coloc.csv'), row.names=F, quote=F)

