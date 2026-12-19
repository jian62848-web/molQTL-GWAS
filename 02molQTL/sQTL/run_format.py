#!/usr/bin/env python3
# Author: weijie zheng

import numpy as np
import pandas as pd
import argparse
import os

def change_id_to_vcf(pheno, sample_participants, output_dir, prefix, group):
    df = pd.read_csv(pheno, compression='gzip', sep='\t')
    # change sample IDs to participant IDs
    sample_participant_lookup_s = pd.read_csv(sample_participants, sep='\t', dtype=str, index_col='srRNA_id', usecols=['srRNA_id', 'dna_id'])
    sample_participant_lookup_s = pd.Series(sample_participant_lookup_s.iloc[:, 0], name='participants')
    df.rename(columns=sample_participant_lookup_s.to_dict(), inplace=True)
    df.columns.values[0] = '#chr'

    group = pd.read_csv(group, sep='\t', dtype=str)

    #### sort phenotype id by group id
    df['ID'] = pd.Categorical(df['ID'], categories=group[group.columns[0]], ordered=True)
    # df_sorted = df.sort_values(by='ID')
    df_sorted = df.sort_values(by=["#chr", "start", "ID"])

    sort_order = df_sorted.iloc[:,3].tolist() 
    group_sorted = group.set_index('Unnamed: 0').loc[sort_order].reset_index()

    # save
    df_sorted.to_csv(os.path.join(output_dir, prefix + '.leafcutter.sorted.rename.bed.gz'), sep='\t', header=True, index=False, compression='gzip')
    group_sorted.to_csv(os.path.join(output_dir, prefix + '.leafcutter.phenotype_sort.groups.txt'), sep='\t', header=False, index=False)



if __name__=='__main__':
    parser = argparse.ArgumentParser(description='Change sample IDs to vcf IDs ')
    parser.add_argument('pheno', help='file with expression in normalized units, e.g., TPM or FPKM')
    parser.add_argument('sample_participants', help='Lookup table linking samples to participants')
    parser.add_argument('prefix', help='Prefix for output file names')
    parser.add_argument('group', help='Grouping file names')
    parser.add_argument('-o', '--output_dir', default='.', help='Output directory')
    args = parser.parse_args()

    change_id_to_vcf(args.pheno, args.sample_participants, args.output_dir, args.prefix, args.group)
