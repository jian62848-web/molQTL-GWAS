#!/bin/bash
#SBATCH -p Cnode3
#SBATCH --mem=50GB
#SBATCH -c 10

mkdir -p ./ARS_UCD2.0
cd  ./ARS_UCD2.0

#### ============================
#### 1. download
#### ============================
cow reference: https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/002/263/795/GCF_002263795.3_ARS-UCD2.0/
wget https://ftp.ncbi.nih.gov/snp/organisms/archive/cow_9913/VCF/00-All.vcf.gz
wget https://ftp.ncbi.nih.gov/snp/organisms/archive/cow_9913/VCF/00-All.vcf.gz.tbi

#### ============================
#### 2. reference index
#### ============================

sed -e 's/.*chromosome />chr/' -e 's/, ARS-UCD2.0, whole genome shotgun sequence/ /' ../GCF_002263795.3/GCF_002263795.3_ARS-UCD2.0_genomic.fna >ars_ucd2.0.fna

./software/gtx index ars_ucd2.0.fna


#### ============================
#### 3. sample list
#### ============================
ls ./clean_data/ | awk '/^d/ {print $NF}' > sample.list
