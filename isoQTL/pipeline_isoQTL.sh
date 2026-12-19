#!/bin/bash

#conda activate QTLmapping


#### QTLmapping
nthreads=15
#count_file=~/03lrRNA/04quantity/enhanced_lrRNA_isoform_count.csv
#tpm_file=~/03lrRNA/04quantity/enhanced_lrRNA_isoform_TPM.csv
#annotation_gtf=~/03lrRNA/ars_ucd2.0_enhanced.gtf
group_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/sample_info.txt
genome_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/wgs_all.renamed
chr_list=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/chr.list
output_dir=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/isoQTL
workspace=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/isoQTL
match_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/gene_isoform_match.txt
covar_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/isoQTL/All/All.period.covar
cd ${workspace}

for period in All;do
    sbatch -p Gnode4090 --mem=200gb -n ${nthreads} -J SJ_isoQTL --output ${output_dir}/${period}.log run_isoQTL.sh \
        -g ${group_file} \
        -v ${genome_file} \
        -l ${chr_list} \
        -n ${nthreads} \
        -o ${output_dir}/${period} \
        -w ${workspace} \
        -p ${period} \
        -m ${match_file} \
        -q ${covar_file}
done


