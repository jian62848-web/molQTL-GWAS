#!/bin/bash
#SBATCH -p Cnode3
#SBATCH -c 20
#SBATCH --mem=50GB

cd $PWD
threads=20

#### ======================================================
#### SNPs
#### ======================================================
for chr in chr{1..29} chrX; do
    bcftools index -f SNPs/qc/$chr.imputed.qc.vcf.gz
    echo SNPs/qc/$chr.imputed.qc.vcf.gz >> SNPs/file.list
done

bcftools concat -f SNPs/file.list --threads $threads -Oz -o SNPs/all.seq.imputed.qc.vcf.gz

#### ======================================================
#### Indels
#### ======================================================
for chr in chr{1..29} chrX; do
    bcftools index -f Indels/qc/$chr.imputed.qc.vcf.gz
    echo Indels/qc/$chr.imputed.qc.vcf.gz >>Indels/file.list
done

bcftools concat -f Indels/file.list --threads $threads -Oz -o Indels/all.seq.imputed.qc.vcf.gz
