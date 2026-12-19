#!/usr/bin/env python3
# Author: Francois Aguet

import numpy as np
import pandas as pd
import argparse
import os
from qtl import norm
import qtl.io
from collections import defaultdict
import qnorm
from sklearn.impute import KNNImputer
from scipy.stats import norm, rankdata
import matplotlib.pyplot as plt

def prepare_bed(df, bed_template_df, chr_subset=None):
    df['gene'] = df.index.str.split(';').str[0]
    bed_df = pd.merge(bed_template_df, df, left_index=True, right_on='gene')
    # sort by start position
    bed_df = bed_df.sort_values(by=["chr", "start", "gene_id"])
    # bed_df = bed_df.groupby('gene_id', sort=False, group_keys=False).apply(lambda x: x.sort_values(by=['chr','start']))
    bed_df['gene_id'] = bed_df.index
    if chr_subset is not None:
        # subset chrs from VCF
        bed_df = bed_df[bed_df.chr.isin(chr_subset)]
    group = bed_df['gene']
    bed_df = bed_df.drop(columns=['gene'])
    return bed_df, group



def prepare_expression(psi_df, vcf_lookup_s, output_dir, prefix, sample_frac_threshold=0.2):
    """
    Genes are thresholded based on the following alternative splice rules:
      psi >= psi_threshold in >= sample_frac_thresholimport numpy as npd*samples
     
    vcf_lookup: lookup table mapping sample IDs to VCF IDs
    """
    ix = np.intersect1d(psi_df.columns, vcf_lookup_s.index)
    psi_df = psi_df[ix]
    ns = psi_df.shape[1]
    # 将 'nan' 字符串替换为 np.nan
    psi_df.replace('NaN', np.nan, inplace=True)
    #<= 50%个体PSI为nan值
    mask = (
        (psi_df.isna().sum(axis=1) <= sample_frac_threshold * ns)
    ).values
    psi_df = psi_df[mask]
    # imputed by KNN
    print('* excute imputed nan ...')
    imputer = KNNImputer()
    psi_imputed = imputer.fit_transform(psi_df)
    psi_imputed = pd.DataFrame(psi_imputed, columns = psi_df.columns)
    # apply normalization
    print('* Normalizing data ...')
    qn_df = qtl.norm.normalize_quantiles(psi_imputed)
    norm_df = qtl.norm.inverse_normal_transform(qn_df)
    # 计算每行的标准差
    row_sd = norm_df.std(axis=1)  # axis=1 表示按行计算
    # 统计并打印被移除的特征数
    num_removed = (row_sd == 0).sum()
    print(f" * removing {num_removed} features with 0 SD")
    # 过滤标准差为0的行
    pheno = norm_df[row_sd > 0]
    pheno.index = psi_df.index[row_sd > 0]
    plt.hist(pheno.iloc[:,0], bins=30, edgecolor='black', alpha=0.7)
    plt.savefig(output_dir + '/' + prefix + "_histogram.png")
    return pheno



def gtf_to_tss_bed(annotation_gtf, feature='gene', exclude_chrs=[], phenotype_id='gene_id'):
    """Parse genes and TSSs from GTF and return DataFrame for BED output"""
    chrom = []
    start = []
    end = []
    gene_id = []
    gene_name = []
    with open(annotation_gtf, 'r') as gtf:
        for row in gtf:
            row = row.strip().split('\t')
            if row[0][0]=='#' or row[2]!=feature: continue # skip header
            chrom.append(row[0])
            # TSS: gene start (0-based coordinates for BED)
            if row[6]=='+':
                start.append(np.int64(row[3])-1)
                end.append(np.int64(row[3]))
            elif row[6]=='-':
                start.append(np.int64(row[4])-1)  # last base of gene
                end.append(np.int64(row[4]))
            else:
                raise ValueError('Strand not specified.')
            attributes = defaultdict()
            for a in row[8].replace('"', '').split(';')[:-1]:
                kv = a.strip().split(' ')
                if kv[0]!='tag':
                    if len(kv) == 2:
                        attributes[kv[0]] = kv[1]
                    else:
                        # print(a)
                        attributes[kv[0]] = 1
                else:
                    attributes.setdefault('tags', []).append(kv[1])
            gene_id.append(attributes[phenotype_id])
            gene_name.append(attributes[phenotype_id])
    if phenotype_id=='gene_id':
        bed_df = pd.DataFrame(data={'chr':chrom, 'start':start, 'end':end, 'gene_id':gene_id}, columns=['chr', 'start', 'end', 'gene_id'], index=gene_id)
    elif phenotype_id=='gene_name':
        bed_df = pd.DataFrame(data={'chr':chrom, 'start':start, 'end':end, 'gene_id':gene_name}, columns=['chr', 'start', 'end', 'gene_id'], index=gene_name)
    # drop rows corresponding to excluded chromosomes
    mask = np.ones(len(chrom), dtype=bool)
    for k in exclude_chrs:
        mask = mask & (bed_df['chr']!=k)
    bed_df = bed_df[mask]
    # sort by start position
    bed_df = bed_df.groupby('chr', sort=False, group_keys=False).apply(lambda x: x.sort_values('start'))
    return bed_df


if __name__=='__main__':
    parser = argparse.ArgumentParser(description='Generate normalized PSI BED files for seQTL analyses')
    parser.add_argument('--psi_file', help='PSI file for alternative splicing')
    parser.add_argument('--annotation_gtf', help='GTF annotation')
    parser.add_argument('--sample_participants', help='Lookup table linking samples to participants')
    parser.add_argument('--vcf_chr_list', help='List of chromosomes in VCF')
    parser.add_argument('--prefix', help='Prefix for output file names')
    parser.add_argument('-o', '--output_dir', default='.', help='Output directory')
    parser.add_argument('--sample_id_list', default=None, help='File listing sample IDs to include')
    parser.add_argument('--sample_frac_threshold', type=np.double, default=0.2, help='Minimum fraction of samples that must satisfy thresholds')
    args = parser.parse_args()

    # prefix='All'
    # psi_file='/public/home/99017/02users/zwj/04analysis/QTLmapping/seQTL/01Local_events.psi'
    # annotation_gtf='/public/home/99017/02users/zwj/03lrRNA/ars_ucd2.0_enhanced.gtf'
    # vcf_chr_list='/public/home/99017/02users/zwj/04analysis/QTLmapping/script/chr.list'
    # output_dir='/public/home/99017/02users/zwj/04analysis/QTLmapping/seQTL'
    # sample_id_list='/public/home/99017/02users/zwj/04analysis/QTLmapping/seQTL/All.id'
    # sample_participants='/public/home/99017/02users/zwj/04analysis/QTLmapping/seQTL/All_match.id'
    # sample_frac_threshold=0.2

    print('Loading expression data', flush=True)
    sample_ids = None
    if args.sample_id_list is not None:
        with open(args.sample_id_list) as f:
            sample_ids = f.read().strip().split('\n')
            print('  * Loading {} samples'.format(len(sample_ids)), flush=True)
    # Input data
    psi = pd.read_csv(args.psi_file, index_col=0, sep="\t")
    # target samples
    psi = psi.loc[:, psi.columns.isin(sample_ids)]

    sample_participant_lookup_s = pd.read_csv(args.sample_participants, sep='\t', header = None,index_col=0, dtype=str)
    # check inputs
    if not np.all(psi.columns.isin(sample_participant_lookup_s.index)):
        raise ValueError('Sample IDs in expression files and participant lookup table must match.')
    
    # change sample IDs to participant IDs
    sample_participant_lookup_s = pd.Series(sample_participant_lookup_s.iloc[:, 0], name='participants')

    psi['type'] = psi.index.str.split(';|:').str[1]
    print(psi.value_counts(psi['type']))
    for type in set(psi['type']):
        print('**** ' + type + ' ****')
        psi_target = psi[psi['type'] == type]
        psi_target = psi_target.drop(columns=['type'])

        norm_df = prepare_expression(psi_target, sample_participant_lookup_s, args.output_dir, args.prefix, sample_frac_threshold=args.sample_frac_threshold)
        print('  * {} asPhenotypes in input tables.'.format(psi_target.shape[0]), flush=True)
        print('  * {} asPhenotypes remain after thresholding.'.format(norm_df.shape[0]), flush=True)
        # change sample IDs to participant IDs
        norm_df.rename(columns=sample_participant_lookup_s.to_dict(), inplace=True)

        bed_template_df = gtf_to_tss_bed(args.annotation_gtf)
        with open(args.vcf_chr_list) as f:
            chr_list = f.read().strip().split('\n')

        norm_bed_df, group = prepare_bed(norm_df, bed_template_df, chr_subset=chr_list)
        print(norm_bed_df.shape)
        print(group.shape)
        print('  * {} asPhenotypes and {} sample remain after removing contigs absent from VCF.'.format(norm_bed_df.shape[0], norm_bed_df.shape[1]-4), flush=True)
        print('Writing BED file', flush=True)
        # qtl.io.write_bed(norm_bed_df.round(4), os.path.join(args.output_dir, args.prefix + '_' + type + '.psi.bed.gz'))
        norm_bed_df.to_csv(os.path.join(args.output_dir, args.prefix + '_' + type + '.psi.sort.bed.gz'), sep='\t', header=True, index=False, compression='gzip')
        group.to_csv(os.path.join(args.output_dir, args.prefix + '_' + type + '.group.sort.txt'), sep='\t', header=None)



