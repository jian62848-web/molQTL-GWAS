#!/usr/bin/env python3
# Author: weijie zheng

import numpy as np
import pandas as pd
import argparse
import os

def change_id_to_vcf(pheno, output_dir, prefix, group):
    df = pd.read_csv(pheno, compression='gzip', sep='\t')
    group = pd.read_csv(group, sep='\t', dtype=str)
    # group_target = group[group['transcript_id'].isin(df[df.columns[3]])]
    dd = pd.merge(group, df, left_on=group['transcript_id'], right_on=df.columns[3], how='inner')
    print('*** drop {} transcript ***'.format(df[~df['gene_id'].isin(dd['transcript_id'])].shape[0]))

    dd_sort = dd.sort_values(by=["#chr", "start", "gene_id_x"])
    # dd_sort = dd.groupby('gene_id_x', sort=False, group_keys=False).apply(lambda x: x.sort_values(by=['#chr','start']))
    dd_sort.iloc[:,3::].to_csv(os.path.join(output_dir, prefix + '.expression.sort.bed.gz'), sep='\t', header=True, index=False, compression='gzip')
    dd_sort.iloc[:,[1,2]].to_csv(os.path.join(output_dir, prefix + '.phenotype_sort.groups.txt'), sep='\t', header=False, index=False)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description='Change sample IDs to vcf IDs ')
    parser.add_argument('pheno', help='file with expression in normalized units, e.g., TPM or FPKM')
    parser.add_argument('prefix', help='Prefix for output file names')
    parser.add_argument('group', help='Grouping file names')
    parser.add_argument('-o', '--output_dir', default='.', help='Output directory')
    args = parser.parse_args()

    change_id_to_vcf(args.pheno, args.output_dir, args.prefix, args.group)



