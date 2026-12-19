#!/bin/bash
#SBATCH -p Cnode3
#SBATCH --mem=30gb
#SBATCH -c 5
#SBATCH -J genotype

i=$1
threads=5


path=/public/home/99017/02users/sj/SV_GTEx/01SV_call/SVLearn
cd $path

#### genotype
svlearn genotype \
	-v ./01.SV_set/all_sv_ALT/ref_sorted_format.vcf \
	--model ./05.genotype/RandomForest.paragraph.model/Cattle_24feature_RandomForest_model.joblib \
	-s ./02.SV_feature/sv_feature.tsv \
	-a ./out/${i}/BreakPoint_ReadDepth_2Bam_feature.tsv \
	-p ./out/${i}/para_feature.tsv -n ${i} -o ./out/${i}/${i}_SV_genotype.vcf