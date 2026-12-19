#!/bin/bash
#SBATCH -p Gnode4090
#SBATCH -c 15

geno_SNP=/public/home/99017/02users/sj/SV_GTEx/00genotype-total/wgs_all.imputed.qc.snp.chr1_30
threads=15

gcta64 \
  --bfile ${geno_SNP} \
  --autosome-num 29 \
  --autosome \
  --make-grm \
  --sparse-cutoff 0.05 \
  --thread-num 15 \
  --out SNP_sparse


gcta64 --grm ./SNP_sparse --pca 5 --thread-num 15 --out inds