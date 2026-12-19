#!/bin/bash
#SBATCH -p Cnode3
#SBATCH -c 20
#SBATCH --mem=100GB

chr=$1
workspace=$2
ref=./ARS_UCD2.0/ars_ucd2.0.fna
threads=20

cd $workspace
mkdir -p split_chr

#### ======================================================
#### 1. build ref
#### ======================================================
bwa index -a bwtsw $ref
samtools faidx $ref
java -jar ./software/picard.jar CreateSequenceDictionary R=ars_ucd2.0.fna


#### ======================================================
#### 2. split chr
#### ======================================================
vcftools --gzvcf all.vcf.gz --chr $chr --recode --recode-INFO-all --stdout | bcftools view -Oz --threads $threads -o split_chr/$chr.vcf.gz
./software/tabix-0.2.6/tabix -p vcf split_chr/$chr.vcf.gz


#### ======================================================
#### 3. get SNPs and indels
#### ======================================================
mkdir -p SNPs
gatk --java-options "-Xmx100G -Djava.io.tmpdir=./tmp" SelectVariants \
    -R $ref \
    --select-type-to-include SNP \
    -V split_chr/$chr.vcf.gz \
    -O SNPs/$chr.vcf.gz

gatk --java-options "-Xmx100G -Djava.io.tmpdir=./tmp" VariantFiltration \
    -V SNPs/$chr.vcf.gz \
    --cluster-window-size 10 \
    --cluster-size 3 \
    --filter-expression "QD < 2.0 || MQ < 40.0 || FS > 60.0 || SOR > 3.0 || MQRankSum < -12.5 || ReadPosRankSum < - 8.0" \
    --filter-name "Filter" \
    -O SNPs/$chr.filtered.vcf.gz


mkdir -p Indels
gatk --java-options "-Xmx100G -Djava.io.tmpdir=./tmp" SelectVariants \
    -R $ref \
    --select-type-to-include INDEL \
    -V 02merge/split_chr/$chr.vcf.gz \
    -O Indels/$chr.vcf.gz

gatk --java-options "-Xmx100G -Djava.io.tmpdir=./tmp" VariantFiltration \
    -V Indels/$chr.vcf.gz \
    --cluster-window-size 10 \
    --cluster-size 3 \
    --filter-expression "QD < 2.0 || FS > 200.0 || SOR > 10.0 || MQRankSum < -12.5 || ReadPosRankSum < - 8.0" \
    --filter-name "Filter" \
    -O Indels/$chr.filtered.vcf.gz



#### ======================================================
#### 5. imputed & qc
#### ======================================================

function imputed() {
    local chr="$1"
    local file="$2"
    local path="$3"
    local threads="$4"

    #### save pass and diploid
    vcftools --gzvcf $path/$file --recode --recode-INFO-all --remove-filtered-all \
        --min-alleles 2 --max-alleles 2 --stdout | bcftools view -Oz --threads $threads -o > $path/$chr.vcf.gz

    #### imputed
    java -Xmx400g -jar ./software/beagle.22Jul22.46e.jar \
        gt=$path/$chr.qc.vcf.gz \
        nthreads=$threads \
        gp=true \
        out=$path/$chr.imputed

    #### qc
    vcftools --gzvcf $path/$chr.imputed.vcf.gz --recode --maf 0.01 --hwe 1e-6 --max-missing 0.9 \
        --stdout | bcftools view -Oz --threads $threads -o $path/$chr.imputed.qc.vcf.gz
    rm $path/$chr.vcf.gz $path/$chr.qc.vcf.gz $path/*.nosex
}

imputed $chr $chr.filtered.vcf.gz ./SNPs $threads
imputed $chr $chr.filtered.vcf.gz ./Indels $threads


