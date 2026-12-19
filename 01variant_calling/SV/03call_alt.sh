#!/bin/bash
#SBATCH -p Cnode3
#SBATCH --mem=60gb
#SBATCH -n 5
#SBATCH -J alt
#SBATCH --time=5-00:00:00



i=$1
threads=5

path=/public/home/99017/02users/sj/SV_GTEx/01SV_call/SVLearn
cd $path

## alt
./04.align_feature/Para_2bam_feature/1.paragraph.sh \
	./out/alt_align/$i.sorted.bam \
	./01.SV_set/all_sv_ALT/alt.fasta \
	./out/${i}/alt_paragraph_out ${threads} \
	./01.SV_set/all_sv_ALT/alt_sorted_format.vcf ${i}


bcftools sort ./out/${i}/alt_paragraph_out/genotypes.vcf.gz -o ./out/${i}/alt_paragraph_out/genotypes_sort.vcf.gz
tabix -p vcf ./out/${i}/alt_paragraph_out/genotypes_sort.vcf.gz

