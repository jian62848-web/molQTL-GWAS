#!/bin/bash
#SBATCH -p Cnode3
#SBATCH -c 15
#SBATCH --mem=120GB
#SBATCH -J GWAS


threads=15
work_dir=/public/home/99017/02users/sj/SV_GTEx/08GWAS/
pheno_list=${work_dir}/pheno.list
geno_all=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/wgs_all.renamed.chr1_30
qcovar=${work_dir}/inds.eigenvec
grm_sparse=${work_dir}/SNP_sparse
output_all=${work_dir}/GWAS_result/all_variants

mkdir -p "${output_all}" "${output_sv}"
pheno=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${pheno_list}")
trait=$(basename "${pheno}" .txt)

############################################################
# 1.GWAS
############################################################
all_prefix=${output_all}/${trait}
    gcta64 \
        --bfile "${geno_all}" \
        --autosome-num 30 \
        --autosome \
        --qcovar "${qcovar}" \
        --grm-sparse "${grm_sparse}" \
        --fastGWA-mlm \
        --pheno "${pheno}" \
        --thread-num "${threads}" \
        --out "${all_prefix}"
