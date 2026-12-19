#!/bin/bash

#### Setting Parameters
while getopts i:g:v:n:o:w:p:q: opt; do
    case "${opt}" in
    i) phenotype=${OPTARG} ;;
    g) group_file=${OPTARG} ;;
    v) genome_file=${OPTARG} ;;
    n) nthreads=${OPTARG} ;;
    o) output_dir=${OPTARG} ;;
    w) workspace=${OPTARG} ;;
    p) period=${OPTARG} ;;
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
    --phenotype ${phenotype} \
    --prefix ${period} \
    --output-dir ${output_dir}/result \
    --dprop-pc-covar 0.001 \
    --rm-collinear-covar 0.95 \
    --permutations 1000 \
    --multiple-testing clipper \
    --threads ${nthreads} \
    --pheno-group ${group_file} \
    --covariates ${covar_file}


omiga --mode her_est \
    --genotype ${genome_file}  \
    --maf-threshold 0 \
    --phenotype ${phenotype}  \
    --output-dir ${output_dir}/cis_her \
    --h2-model Ac \
    --prefix ${period} \
    --covariates ${output_dir}/result/${period}.auto_covar \
    --phen-pc-covar 0 \
    --geno-pc-covar 0 \
    --threads ${nthreads} \
    --pheno-group ${group_file}


omiga --mode cis_independent \
    --qtl-map-model a+A \
    --genotype ${genome_file}  \
    --maf-threshold 0 \
    --phenotype ${phenotype}  \
    --prefix ${period} \
    --output-dir ${output_dir}/result_independent \
    --debug \
    --covariates ${output_dir}/result/${period}.auto_covar \
    --cis-file ${output_dir}/result/${period}.cis_qtl.txt.gz \
    --threads ${nthreads} \
    --pheno-group ${group_file}