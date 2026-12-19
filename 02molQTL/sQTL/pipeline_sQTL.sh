#!/bin/bash

#@title: sQTL mapping pipeline


#conda activate QTLmapping
workspace=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping
soft_dir=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/sQTL
leafcutter_dir=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/sQTL/leafcutter
sample_tab=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/sQTL/sample.list
chr_list=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/chr.list
exon_bed=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/exon.bed
gene_bed=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/gene.bed
genome_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/wgs_all.renamed
match_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/analysis/sample_info.txt
covar_file=/public/home/99017/02users/sj/SV_GTEx/02molQTL_mapping/sQTL/All/All.period.covar

mkdir -p ${workspace}/sQTL
cd ${workspace}/sQTL


#### ==================================================================
#### 4. QTLmapping
#### ==================================================================
echo -e " *** 4. Start sQTL mapping ..."
nthreads=15
output_dir=$PWD
for period in All;do
  #### 4.2 sQTL mapping
  sbatch -p Gnode4090 --mem=200gb -n ${nthreads} -J SJ_sQTL --output ${output_dir}/${period}.log ${soft_dir}/run_sQTL.sh \
      -i ${output_dir}/${period}/${period}.leafcutter.sorted.rename.bed.gz \
      -g ${output_dir}/${period}/${period}.leafcutter.phenotype_sort.groups.txt \
      -v ${genome_file} \
      -n ${nthreads} \
      -o ${output_dir}/${period} \
      -w ${soft_dir} \
      -p ${period} \
      -q ${covar_file}
done
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   