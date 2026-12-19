#!/bin/bash 
#SBATCH -p Cnode_all

period=$1
nthreads=10
output_dir=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/asQTL_Merge/${period}
annotation_gtf='~/03lrRNA/ars_ucd2.0_enhanced.gtf'
vcf_chr_list='/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/chr.list'
group_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/sample_info.txt
workspace=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/asQTL_Merge
suppa_soft=~/04analysis/QTLmapping/script/asQTL/SUPPA
count_file=~/03lrRNA/04quantity/enhanced_lrRNA_isoform_count.csv
tpm_file=~/03lrRNA/04quantity/enhanced_lrRNA_isoform_TPM.csv
genome_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/wgs_all.renamed
covar_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/asQTL_Merge/All/All.period.covar
mkdir -p ${output_dir}
cd ${workspace}


    sbatch -p Gnode4090 --mem=100gb -J SJ_asQTL -n ${nthreads} --output=${output_dir}/${period}.log  run_asQTL.sh \
        -i ${output_dir}/${period}_splice.psi.omiga.sorted.bed.gz \
        -g ${output_dir}/${period}_splice.group.omiga.sorted.txt \
        -v ${genome_file} \
        -n ${nthreads} \
        -o ${output_dir} \
        -w ${workspace} \
        -p ${period} \
        -q ${covar_file}



