#!/bin/env python
import numpy as np
import pandas as pd
import sys
from functools import reduce
import argparse

parser = argparse.ArgumentParser()
parser.add_argument("--input", "-i", help="Input file name (with suffix)")
parser.add_argument("--output", "-o", help="Desired output name (without suffix)")
args = parser.parse_args()

# Adjusted for PLINK 2.0 standard .ped format (which separates alleles into two columns per SNP)
header_text = ["FID", "IID", "PAT", "MAT", "SEX", "PHENO", "rs429358_A1", "rs429358_A2", "rs7412_A1", "rs7412_A2"]
input_ped_df = pd.read_csv(args.input, sep=r'\s+', header=None, names=header_text)

# Combine the separated alleles into single strings (e.g., 'C' and 'T' becomes 'CT')
input_ped_df['rs429358'] = input_ped_df['rs429358_A1'].astype(str) + input_ped_df['rs429358_A2'].astype(str)
input_ped_df['rs7412'] = input_ped_df['rs7412_A1'].astype(str) + input_ped_df['rs7412_A2'].astype(str)

input_ped_df['rs429358_rs7412'] = input_ped_df['rs429358'] + '_' + input_ped_df['rs7412']

apoe_genotypes_dict = {
    'CC_TT' : 'e1/e1', 'CT_TT' : 'e1/e2', 'TC_TT' : 'e1/e2',
    'CC_CT' : 'e1/e4', 'CC_TC' : 'e1/e4', 'TT_TT' : 'e2/e2',
    'TT_TC' : 'e2/e3', 'TT_CT' : 'e2/e3', 'TC_TC' : 'e2/e4 or e1/e3',
    'CT_CT' : 'e2/e4 or e1/e3', 'TC_CT' : 'e2/e4 or e1/e3', 'CT_TC' : 'e2/e4 or e1/e3',
    'TT_CC' : 'e3/e3', 'TC_CC' : 'e3/e4', 'CT_CC' : 'e3/e4', 'CC_CC' : 'e4/e4'
}

input_ped_df['APOE_GENOTYPE'] = input_ped_df['rs429358_rs7412'].map(apoe_genotypes_dict)
input_ped_df.replace(np.nan, 'unknown', regex=True, inplace=True)

subset_geno_df = input_ped_df.drop(columns=['PAT', 'MAT', 'rs429358_A1', 'rs429358_A2', 'rs7412_A1', 'rs7412_A2', 'rs429358', 'rs7412'])

counts_df = pd.DataFrame(subset_geno_df['APOE_GENOTYPE'].value_counts().reset_index())
counts_df.columns = ['APOE_GENOTYPE', 'TOTAL_COUNT']
counts_df['TOTAL_PERCENT'] = counts_df['TOTAL_COUNT'] / subset_geno_df.shape[0] * 100

missing_pheno_df = subset_geno_df[subset_geno_df['PHENO'] == -9]
controls_df = subset_geno_df[subset_geno_df['PHENO'] == 1]
cases_df = subset_geno_df[subset_geno_df['PHENO'] == 2]

missing_pheno_counts_df = pd.DataFrame(missing_pheno_df['APOE_GENOTYPE'].value_counts().reset_index())
if not missing_pheno_counts_df.empty:
    missing_pheno_counts_df.columns = ['APOE_GENOTYPE', 'MISSING_PHENO_COUNT']
    missing_pheno_counts_df['MISSING_PHENO_PERCENT'] = missing_pheno_counts_df['MISSING_PHENO_COUNT'] / missing_pheno_df.shape[0] * 100
else:
    missing_pheno_counts_df = pd.DataFrame(columns=['APOE_GENOTYPE', 'MISSING_PHENO_COUNT', 'MISSING_PHENO_PERCENT'])

controls_counts_df = pd.DataFrame(controls_df['APOE_GENOTYPE'].value_counts().reset_index())
if not controls_counts_df.empty:
    controls_counts_df.columns = ['APOE_GENOTYPE', 'CONTROLS_COUNT']
    controls_counts_df['CONTROLS_PERCENT'] = controls_counts_df['CONTROLS_COUNT'] / controls_df.shape[0] * 100
else:
    controls_counts_df = pd.DataFrame(columns=['APOE_GENOTYPE', 'CONTROLS_COUNT', 'CONTROLS_PERCENT'])

cases_counts_df = pd.DataFrame(cases_df['APOE_GENOTYPE'].value_counts().reset_index())
if not cases_counts_df.empty:
    cases_counts_df.columns = ['APOE_GENOTYPE', 'CASES_COUNT']
    cases_counts_df['CASES_PERCENT'] = cases_counts_df['CASES_COUNT'] / cases_df.shape[0] * 100
else:
    cases_counts_df = pd.DataFrame(columns=['APOE_GENOTYPE', 'CASES_COUNT', 'CASES_PERCENT'])

dataframes_tomerge = [counts_df, missing_pheno_counts_df, controls_counts_df, cases_counts_df]
# Only merge dataframes that are not empty to avoid merge errors
non_empty_dfs = [df for df in dataframes_tomerge if not df.empty]
if non_empty_dfs:
    merged_summary_df = reduce(lambda left,right: pd.merge(left,right,on='APOE_GENOTYPE', how='outer'), non_empty_dfs)
    merged_summary_df.fillna(0, inplace=True)
else:
    merged_summary_df = counts_df

complete_df_output = args.output + ".APOE_GENOTYPES.csv"
counts_df_output = args.output + ".APOE_SUMMARY.csv"

print(f"Your complete genotype file has been saved here: {complete_df_output}")
subset_geno_df.to_csv(complete_df_output, index=False)

print(f"The summary counts have been saved here: {counts_df_output}")
merged_summary_df.to_csv(counts_df_output, index=False)

print("Thanks!")