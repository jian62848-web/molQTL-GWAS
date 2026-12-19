#!/bin/bash
#SBATCH -p Cnode3
#SBATCH --mem=50GB
#SBATCH -c 10


cd ./01WGS


#### reference index
bash 01ref_index.sh

#### align
cat sample.list | while read sample; do
	sbatch -J $sample -t 3-00:00:00 --output=./log/$sample.log 02align.sh $sample
done



#### 2. merge
mkdir -p 02merge
ls 01align/vcf.gz/*.vcf.gz | sed 's#.*/\([0-9]*\)\.vcf.gz#\1 \t&#' > 02merge/gzvcf.list
sbatch -J merge --output=./log/merge.log 03merge_bySample.sh gzvcf.list $PWD/02merge/



#### 3.call SNPs && imputed && qc && merge
for chr in chr{1..29} chrX; do
	sbatch -J $chr --output=./log/$chr.log 04callsnp.sh $chr $PWD/02merge/
done

#### 4.merge all
sbatch -J merge --output=./log/merge_all.log 05merge_all.sh


