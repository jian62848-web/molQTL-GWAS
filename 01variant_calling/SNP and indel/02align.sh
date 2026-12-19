#!/bin/bash
#SBATCH -p Cnode3
#SBATCH -c 20
#SBATCH --mem=85G

export RHWL_LICENSE_SERVER=10.10.10.70:4444

samples=$1
data_path=./clean_data
ref=./ARS_UCD2.0/ars_ucd2.0.fna

cd ./01WGS
mkdir -p 01align
mkdir -p 01align/bam
mkdir -p 01align/vcf.gz

cat $samples | while read sample; do
   time ./software/gtx wgs \
      -t 60 \
      -o 01align/vcf.gz/${sample}.vcf.gz \
      -b 01align/bam/${sample}.bam \
      -R "@RG\tID:${sample}\tSM:${sample}" \ 
      ${ref} \
      ${data_path}/${sample}/${sample}_1.fq.gz \
      ${data_path}/${sample}/${sample}_2.fq.gz \
      --tmp-dir ./tmp -g
done

