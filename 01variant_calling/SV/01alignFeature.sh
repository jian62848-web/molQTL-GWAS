#!/bin/bash
#SBATCH -p Cnode_all
#SBATCH --mem=70gb
#SBATCH -c 8
#SBATCH -J alignFeature

i=$1
threads=8

path=/public/home/99017/02users/sj/SV_GTEx/01SV_call/SVLearn
cd $path

####  BP_RD_2Bam_feature
svlearn alignFeature \
	--ref_fasta ./03.mapping/01.RefGenome/index/Cattle_ARS-UCD2.0_GCF_002263795.3_rename.fa \
	--alt_fasta ./01.SV_set/all_sv_ALT/alt.fasta \
	--ref_sv_vcf ./01.SV_set/all_sv_ALT/ref_sorted_format.vcf \
	--alt_sv_bed ./01.SV_set/all_sv_ALT/alt.bed \
	--ref_bam ./out/ref_align/$i.bam \
	--alt_bam ./out/alt_align/$i.sorted.bam \
	--threads ${threads} --out ./out/${i}
