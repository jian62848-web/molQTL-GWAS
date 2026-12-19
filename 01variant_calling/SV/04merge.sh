#!/bin/bash
#SBATCH -p Cnode3
#SBATCH --mem=50gb
#SBATCH -c 6
#SBATCH -J merge

i=$1
threads=6

path=/public/home/99017/02users/sj/SV_GTEx/01SV_call/SVLearn
cd $path

#### merge
python ./04.align_feature/Para_2bam_feature/integrate_paragraph_results.py \
    --ref_paragraph_vcf $path/out/${i}/ref_paragraph_out/genotypes.vcf.gz \
    --alt_paragraph_vcf $path/out/${i}/alt_paragraph_out/genotypes_sort.vcf.gz \
    --ref_sample_id ${i} \
    --alt_sample_id ${i} \
    -o $path/out/${i}/para_feature.tsv

