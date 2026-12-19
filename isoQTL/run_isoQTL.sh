#!/bin/bash


#### Setting Parameters
while getopts c:t:a:g:v:l:n:o:w:p:m:q: opt; do
    case "${opt}" in
    g) group_file=${OPTARG} ;;
    v) genome_file=${OPTARG} ;;
    l) chr_list=${OPTARG} ;;
    n) nthreads=${OPTARG} ;;
    o) output_dir=${OPTARG} ;;
    w) workspace=${OPTARG} ;;
    p) period=${OPTARG} ;;
    m) match_file=${OPTARG} ;; # transcript_id gene_id
    q) covar_file=${OPTARG} ;; 
    ?)
        echo "error"
        exit 1
        ;;
    esac
done


cd ${workspace}
mkdir -p ${output_dir}



omiga --mode cis \
    --qtl-map-model a+A \
    --genotype ${genome_file}  \
    --maf-threshold 0 \
    --phenotype ${output_dir}/${period}.expression.sort.bed.gz \
    --prefix ${period} \
    --output-dir ${output_dir}/result \
    --dprop-pc-covar 0.001 \
    --rm-collinear-covar 0.95 \
    --permutations 1000 \
    --multiple-testing clipper \
    --threads ${nthreads} \
    --pheno-group ${output_dir}/${period}.phenotype_sort.groups.txt \
    --covariates ${covar_file}



omiga --mode her_est \
    --genotype ${genome_file}  \
    --maf-threshold 0 \
    --phenotype ${output_dir}/${period}.expression.sort.bed.gz  \
    --output-dir ${output_dir}/cis_her \
    --h2-model Ac \
    --prefix ${period} \
    --covariates ${output_dir}/result/${period}.auto_covar \
    --phen-pc-covar 0 \
    --geno-pc-covar 0 \
    --threads ${nthreads} \
    --pheno-group ${output_dir}/${period}.phenotype_sort.groups.txt



omiga --mode cis_independent \
    --qtl-map-model a+A \
    --genotype ${genome_file}  \
    --maf-threshold 0 \
    --phenotype ${output_dir}/${period}.expression.sort.bed.gz  \
    --prefix ${period} \
    --output-dir ${output_dir}/result_independent \
    --covariates ${output_dir}/result/${period}.auto_covar \
    --cis-file ${output_dir}/result/${period}.cis_qtl.txt.gz \
    --threads ${nthreads} \
    --pheno-group ${output_dir}/${period}.phenotype_sort.groups.txt


