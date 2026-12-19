#!/bin/bash
#SBATCH --exclude cnode2041


nthreads=20
count_file=~/03lrRNA/04quantity/enhanced_srRNA_gene_count.csv
tpm_file=~/03lrRNA/04quantity/enhanced_srRNA_gene_TPM.csv
annotation_gtf=~/03lrRNA/ars_ucd2.0_enhanced.gtf
group_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/sample_info.txt
genome_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/wgs_all.renamed
chr_list=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/chr.list
output_dir=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/eQTL
workspace=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/eQTL
covar_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/eQTL/All/All.period.covar
cd ${workspace}

for period in All;do
    sbatch -p Gnode4090 --mem=200gb -n ${nthreads} -J SJ_eQTL --output ${output_dir}/${period}.log run_eQTL.sh \
        -g ${group_file} \
        -v ${genome_file} \
        -l ${chr_list} \
        -n ${nthreads} \
        -o ${output_dir}/${period} \
        -w ${workspace} \
        -p ${period} \
        -q ${covar_file}
done





