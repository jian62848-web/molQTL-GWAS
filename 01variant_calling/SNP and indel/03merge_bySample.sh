#!/bin/bash
#SBATCH -p Cnode3
#SBATCH -n 30
#SBATCH --mem=300gb

sampleList=$1
workspace=$2
ref=./ARS_UCD2.0/ars_ucd2.0.fna

cd $workspace

time ./software/gtx joint \
  -t 30 \
  -r $ref \
  --sample-name-map $sampleList \
  -o all.vcf.gz \
  --tmp-dir ../tmp/
