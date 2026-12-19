#!/bin/bash

#conda activate R4.2.0
cd /public/home/99017/02users/sj/SV_GTEx/07molQTL_coloc/Small_SV


#### ------------------------------------------------------------------------
#### ieQTL 与 xQTL 共定位
#### ------------------------------------------------------------------------
period='All'
case_is_ieQTL='FALSE'

output_dir=${PWD}

ctrl_molQTL=sQTL  
case_molQTL=asQTL
prefix=${case_molQTL}-${ctrl_molQTL}
sbatch -p Cnode3 --mem=80gb -n 10 -J ${case_molQTL} --output=${output_dir}/log/${prefix}.coloc.log \
    --wrap="Rscript run_qtl_coloc.R \
        --stage ${period} \
        --ctrl_molQTL ${ctrl_molQTL} \
        --case_molQTL ${case_molQTL} \
        --output_dir ${output_dir} \
        --prefix ${prefix} \
        --case_is_ieQTL ${case_is_ieQTL}"








