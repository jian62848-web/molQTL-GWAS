#!/bin/bash
#SBATCH -p Cnode3

gwas_file=/public/home/99017/02users/sj/SV_GTEx/08GWAS/Fast/**.fastGWA
cojo_file=/public/home/99017/02users/sj/SV_GTEx/08GWAS/cojo/**.jma.cojo
output_dir='/public/home/99017/02users/sj/SV_GTEx/10GWAS_coloc/**'

sbatch -p Cnode3 --mem=100gb -c 20  \
        --wrap="Rscript run_coloc_gtex.R --gwas ${gwas_file} --gwas_cojo ${cojo_file} --stage ${stage} --outdir ${output_dir}"


