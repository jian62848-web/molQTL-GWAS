#!/bin/bash
#SBATCH -p Cnode_all
#SBATCH --mem=100gb
#SBATCH -c 25
#SBATCH -J ref
#SBATCH --exclude=cnode2041


i=$1
threads=25

path=/public/home/99017/02users/sj/SV_GTEx/01SV_call/SVLearn
cd $path

## ref
./04.align_feature/Para_2bam_feature/1.paragraph.sh \
	./out/ref_align/$i.bam \
	./03.mapping/01.RefGenome/index/Cattle_ARS-UCD2.0_GCF_002263795.3_rename.fa \
	./out/${i}/ref_paragraph_out ${threads} \
	./01.SV_set/all_sv_ALT/ref_sorted_format.vcf ${i}

tabix -p vcf ./out/${i}/ref_paragraph_out/genotypes.vcf.gz
