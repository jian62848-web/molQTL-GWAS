#!/usr/bin/env python3
# Author: Francois Aguet && weijie zheng

import numpy as np
import pandas as pd
import gzip
import subprocess
import argparse
import os
from qtl import norm
import qtl.io
from sklearn.impute import KNNImputer
from scipy.stats import norm, rankdata
from collections import defaultdict
import matplotlib.pyplot as plt

def prepare_bed(df, bed_template_df, chr_subset=None):
    print('* Merge phenotype and gff')
    bed_df = pd.merge(bed_template_df, df, left_index=True, right_index=True)
    # sort by start position
    bed_df = bed_df.sort_values(by=[ "chr", "start", "gene_id_y"])
    # bed_df = bed_df.groupby('gene_id_y', sort=False, group_keys=False).apply(lambda x: x.sort_values(by=['chr','start']))
    if chr_subset is not None:
        # subset chrs from VCF
        bed_df = bed_df[bed_df.chr.isin(chr_subset)]
    # get infomation
    expr_final = bed_df.iloc[:, list(range(0, 4)) + list(range(5, bed_df.shape[1]))]
    group_final = bed_df.iloc[:, [3,4]]
    return expr_final, group_final


def prepare_expression(counts_df, tpm_df, vcf_lookup_s, group_df, output_dir, sample_frac_threshold=0.2, count_threshold=6, tpm_threshold=0.1, mode='tmm'):
    """
    Genes are thresholded based on the following expression rules:
      TPM >= tpm_threshold in >= sample_frac_thresholimport numpy as npd*samples
      read counts >= count_threshold in sample_frac_threshold*samples
    
    vcf_lookup: lookup table mapping sample IDs to VCF IDs
    
    Between-sample normalization modes:
      tmm: TMM from edgeR
      qn:  quantile normalization
    """
    ix = np.intersect1d(counts_df.columns, vcf_lookup_s.index)
    tpm_df = tpm_df[ix]
    counts_df = counts_df[ix]
    ns = tpm_df.shape[1]
    # expression thresholds
    mask = (
        (np.sum(tpm_df>=tpm_threshold,axis=1)>=sample_frac_threshold*ns) &
        (np.sum(counts_df>=count_threshold,axis=1)>=sample_frac_threshold*ns)
    ).values
    df = pd.merge(group_df, tpm_df[mask], left_on=group_df.index, right_on=tpm_df[mask].index, how='inner')
    # 计算每个 gene 组内的总表达量（每一样本）
    grouped_sum = df.groupby('gene_id')[df.columns[2::]].transform('sum')
    # 计算每个 isoform 在对应 gene 内的表达比例
    proportions = df[df.columns[2::]] / grouped_sum

    # imputed by KNN
    print('* excute imputed nan ...')
    imputer = KNNImputer()
    pro_imputed = imputer.fit_transform(proportions)
    pro_imputed = pd.DataFrame(pro_imputed, columns = proportions.columns)

    # apply normalization
    print('* Normalizing data ...')
    qn_df = qtl.norm.normalize_quantiles(pro_imputed)
    norm_df = qtl.norm.inverse_normal_transform(qn_df)

    # 计算每行的标准差
    row_sd = norm_df.std(axis=1)  # axis=1 表示按行计算
    # 统计并打印被移除的特征数
    num_removed = (row_sd == 0).sum()
    print(f" * removing {num_removed} features with 0 SD")
    # 过滤标准差为0的行
    pheno = norm_df[row_sd > 0]

    # 将比例结果合并回原表
    res = df[df.columns[0:2]].copy()[row_sd > 0]
    res = pd.concat([res, pheno], axis=1)
    res.index = res.iloc[:,0]
    res = res.drop(columns = ['key_0'])

    plt.hist(pheno.iloc[:,0], bins=30, edgecolor='black', alpha=0.7)
    plt.savefig(output_dir + '/' + "histogram.png")
    return res


def gtf_to_tss_bed(annotation_gtf, feature='gene', exclude_chrs=[], phenotype_id='gene_id', isoQTL=False):
    # isoQTL=True
    # phenotype_id='gene_id'
    # exclude_chrs=[]
    # feature='gene'
    # annotation_gtf='/public/home/99017/02users/zwj/03lrRNA/ars_ucd2.0_enhanced.gtf'

    print('* Parse genes and TSSs from GTF and return DataFrame for BED output')
    """Parse genes and TSSs from GTF and return DataFrame for BED output"""
    chrom = []
    start = []
    end = []
    gene_id = []
    gene_name = []
    #### get gene start-end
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
                        attributes[kv[0]] = 1
                else:
                    attributes.setdefault('tags', []).append(kv[1])
            gene_id.append(attributes[phenotype_id])
            gene_name.append(attributes[phenotype_id])

    if isoQTL:
        gene_group={}
        #### get transcript_gene match infomarion
        with open(annotation_gtf, 'r') as gtf:
            for row in gtf:
                row = row.strip().split('\t')
                if row[0][0]=='#' or row[2]!='transcript': continue # skip header
                attributes = defaultdict()
                for a in row[8].replace('"', '').split(';')[:-1]:
                    kv = a.strip().split(' ')
                    if kv[0]!='tag':
                        if len(kv) == 2:
                            attributes[kv[0]] = kv[1]
                        else:
                            attributes[kv[0]] = 1
                    else:
                        attributes.setdefault('tags', []).append(kv[1])
                if attributes['transcript_id'] not in gene_group.keys():
                    gene_group[attributes['transcript_id']] = attributes[phenotype_id]
                else:
                    print('{} match more than one gene!'.format(attributes['transcript_id']))
        #### get transcript-gene position
        chrom_isoform = []
        start_isoform = []
        end_isoform = []
        gene_id_isoform = []
        isoform_list=[]
        for isoform in gene_group.keys():
            match_gene = gene_group[isoform]
            gene_index = gene_id.index(match_gene)
            chrom_isoform.append(chrom[gene_index])
            start_isoform.append(start[gene_index])
            end_isoform.append(end[gene_index])
            gene_id_isoform.append(match_gene)
            isoform_list.append(isoform)

    if (isoQTL == False) & (phenotype_id=='gene_id' or phenotype_id=='transcript_id'):
        bed_df = pd.DataFrame(data={'chr':chrom, 'start':start, 'end':end, 'gene_id':gene_id}, columns=['chr', 'start', 'end', 'gene_id'], index=gene_id)
    elif (isoQTL == False) & (phenotype_id=='gene_name'):
        bed_df = pd.DataFrame(data={'chr':chrom, 'start':start, 'end':end, 'gene_id':gene_name}, columns=['chr', 'start', 'end', 'gene_id'], index=gene_name)
    elif isoQTL:
        bed_df = pd.DataFrame(data={'chr':chrom_isoform, 'start':start_isoform, 'end':end_isoform, 'gene_id':isoform_list}, columns=['chr', 'start', 'end', 'gene_id'], index=isoform_list)

    # drop rows corresponding to excluded chromosomes
    if isoQTL:
        mask = np.ones(len(chrom_isoform), dtype=bool)
        for k in exclude_chrs:
            mask = mask & (bed_df['chr']!=k)
    else:
        mask = np.ones(len(chrom), dtype=bool)
        for k in exclude_chrs:
            mask = mask & (bed_df['chr']!=k)
    bed_df = bed_df[mask]
    # sort by start position
    bed_df = bed_df.groupby('chr', sort=False, group_keys=False).apply(lambda x: x.sort_values('start'))
    return bed_df


if __name__=='__main__':
    parser = argparse.ArgumentParser(description='Generate normalized expression BED files for eQTL analyses')
    parser.add_argument('tpm_df', help='file with expression in normalized units, e.g., TPM or FPKM')
    parser.add_argument('counts_df', help='file with read counts')
    parser.add_argument('annotation_gtf', help='GTF annotation')
    parser.add_argument('sample_participants', help='Lookup table linking samples to participants')
    parser.add_argument('vcf_chr_list', help='List of chromosomes in VCF')
    parser.add_argument('prefix', help='Prefix for output file names')
    parser.add_argument('-o', '--output_dir', default='.', help='Output directory')
    parser.add_argument('--group', default=None, help='Gene and transcript match file')
    parser.add_argument('--sample_id_list', default=None, help='File listing sample IDs to include')
    parser.add_argument('--convert_tpm', action='store_true', help='Convert to TPM (in case input is in RPKM/FPKM)')
    parser.add_argument('--legacy_mode', action='store_true', help='Run in legacy mode (generates separate output for PEER factor calculation)')
    parser.add_argument('--tpm_threshold', type=np.double, default=0.1, help='Selects genes with > expression_threshold expression in at least sample_frac_threshold')
    parser.add_argument('--count_threshold', type=np.int32, default=6, help='Selects genes with >= count_threshold reads in at least sample_frac_threshold samples')
    parser.add_argument('--sample_frac_threshold', type=np.double, default=0.2, help='Minimum fraction of samples that must satisfy thresholds')
    parser.add_argument('--normalization_method', default='tmm', help='Normalization method: TMM or quantile normalization (qn)')
    parser.add_argument('--isoQTL', default='False', help='Is it preparation for isoQTL')
    args = parser.parse_args()

    print('Loading expression data', flush=True)
    sample_ids = None
    if args.sample_id_list is not None:
        with open(args.sample_id_list) as f:
            sample_ids = f.read().strip().split('\n')
            print('  * Loading {} samples'.format(len(sample_ids)), flush=True)
    # Input data
    counts_df = pd.read_csv(args.counts_df, index_col=0, sep=",")
    tpm_df = pd.read_csv(args.tpm_df, index_col=0, sep=",")
    # target samples
    counts_df = counts_df.loc[:, counts_df.columns.isin(sample_ids)]
    tpm_df = tpm_df.loc[:, tpm_df.columns.isin(sample_ids)]
    sample_participant_lookup_s = pd.read_csv(args.sample_participants, sep='\t', header = None,index_col=0, dtype=str)
    group_df = pd.read_csv(args.group, sep='\t', index_col=0, dtype=str)
    # check inputs
    if not np.all(sorted(counts_df.columns) == sorted(tpm_df.columns)):
        raise ValueError('Sample IDs in the TPM and read counts files must match.')
    if not np.all(counts_df.columns.isin(sample_participant_lookup_s.index)):
        raise ValueError('Sample IDs in expression files and participant lookup table must match.')

    #### qc, imputed and normalization
    norm_df = prepare_expression(counts_df, tpm_df, sample_participant_lookup_s, group_df, output_dir = args.output_dir, sample_frac_threshold=args.sample_frac_threshold,
        count_threshold=args.count_threshold, tpm_threshold=args.tpm_threshold, mode=args.normalization_method)
    print('  * {} isoforms in input tables.'.format(counts_df.shape[0]), flush=True)
    print('  * {} isoforms remain after thresholding.'.format(norm_df.shape[0]), flush=True)
    # change sample IDs to participant IDs
    sample_participant_lookup_s = pd.Series(sample_participant_lookup_s.iloc[:, 0], name='participants')
    norm_df.rename(columns=sample_participant_lookup_s.to_dict(), inplace=True)

    bed_template_df = gtf_to_tss_bed(args.annotation_gtf, isoQTL=args.isoQTL)
    with open(args.vcf_chr_list) as f:
        chr_list = f.read().strip().split('\n')
    norm_bed_df, group_final = prepare_bed(norm_df, bed_template_df, chr_subset=chr_list)
    print('  * {} isoforms and {} sample remain after removing contigs absent from VCF.'.format(norm_bed_df.shape[0], norm_bed_df.shape[1]-4), flush=True)
    print('Writing BED file', flush=True)
    norm_bed_df.to_csv(os.path.join(args.output_dir, args.prefix +'.expression.sort.bed.gz'), sep='\t', header=True, index=False, compression='gzip')
    group_final.to_csv(os.path.join(args.output_dir, args.prefix + '.phenotype_sort.groups.txt'), sep='\t', header=False, index=False)


