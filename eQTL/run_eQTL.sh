#!/bin/bash


#### Setting Parameters
while getopts g:v:l:n:o:w:p:q: opt; do
    case "${opt}" in
    g) group_file=${OPTARG} ;;
    v) genome_file=${OPTARG} ;;
    l) chr_list=${OPTARG} ;;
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


#### ==========================================
#### 1. Generate normalized expression
#### ==========================================
echo "*** Step1: Generate normalized expression ..."
python3 run_eqtl_prepare_expression.py \
    ${tpm_file} ${count_file} ${annotation_gtf} \
    ${output_dir}/${period}_match.id chr.list ${output_dir}/${period} \
    --tpm_threshold 0.1 \
    --count_threshold 6 \
    --sample_frac_threshold 0.2 \
    --sample_id_list ${output_dir}/${period}.id \
    --normalization_method tmm


#### ================================================================
#### 2. Run QTLmapping
#### ================================================================

omiga --mode cis \
    --qtl-map-model a+A \
    --genotype ${genome_file}  \
    --maf-threshold 0 \
    --phenotype ${output_dir}/${period}.expression.bed.gz \
    --prefix ${period} \
    --output-dir ${output_dir}/result \
    --dprop-pc-covar 0.001 \
    --rm-collinear-covar 0.95 \
    --permutations 1000 \
    --multiple-testing clipper \
    --threads ${nthreads} \
    --covariates ${covar_file}



omiga --mode her_est \
    --genotype ${genome_file}  \
    --maf-threshold 0 \
    --phenotype ${output_dir}/${period}.expression.bed.gz  \
    --output-dir ${output_dir}/cis_her \
    --h2-model Ac \
    --prefix ${period} \
    --covariates ${output_dir}/result/${period}.auto_covar \
    --phen-pc-covar 0 \
    --geno-pc-covar 0 \
    --threads ${nthreads} 



omiga --mode cis_independent \
    --qtl-map-model a+A \
    --genotype ${genome_file}  \
    --maf-threshold 0 \
    --phenotype ${output_dir}/${period}.expression.bed.gz  \
    --prefix ${period} \
    --output-dir ${output_dir}/result_independent \
    --covariates ${output_dir}/result/${period}.auto_covar \
    --cis-file ${output_dir}/result/${period}.cis_qtl.txt.gz \
    --threads ${nthreads} 
