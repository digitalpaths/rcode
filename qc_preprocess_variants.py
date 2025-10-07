#!/usr/bin/env python3
"""
QC & preprocessing for two variant sheets (CRH, CRL).
Saves standardized CSVs, SNP-only and indel-like CSVs, duplicates reports,
REF>ALT counts before/after SNP filtering, and a small summary CSV.

Usage:
  python3 qc_preprocess_variants.py --crh CRH.xlsx --crl CRL.xlsx --outdir cr_qc_outputs
"""
import argparse, os, pandas as pd, numpy as np

def detect_cols(df):
    cols = list(df.columns)
    def find(names):
        for n in names:
            for c in cols:
                if isinstance(c,str) and n.lower()==c.lower():
                    return c
        for n in names:
            for c in cols:
                if isinstance(c,str) and n.lower() in c.lower():
                    return c
        return None
    return {
        'locus': find(['locus','position','pos','chr_pos']),
        'mutation_type': find(['type','mutation type','func','variant type','func.refgene']),
        'gene': find(['gene','gene name','gene_name','genename','geneid']),
        'chrom': find(['chrom','chromosome','chr','chromosome_id','chrom_id']),
        'ref': find(['ref','ref_base','reference','refallele','reference_base']),
        'alt': find(['alt','alt_base','alternate','altallele','alternate_base']),
        'qual': find(['qual','phred','quality','Q']),
        'depth': find(['depth','dp','read_depth','DP','coverage'])
    }

def load_standardize(path):
    df = pd.read_excel(path, sheet_name=0)
    cols = detect_cols(df)
    std = pd.DataFrame()
    std['orig_row_index'] = list(range(1, len(df)+1))
    std['locus'] = df[cols['locus']] if cols['locus'] in df.columns else np.nan
    std['mutation_type'] = df[cols['mutation_type']] if cols['mutation_type'] in df.columns else np.nan
    std['gene'] = df[cols['gene']] if cols['gene'] in df.columns else np.nan
    std['chrom'] = df[cols['chrom']] if cols['chrom'] in df.columns else np.nan
    std['REF_raw'] = df[cols['ref']] if cols['ref'] in df.columns else np.nan
    std['ALT_raw'] = df[cols['alt']] if cols['alt'] in df.columns else np.nan
    # normalize allele: take first comma-separated, uppercase, strip
    def norm_allele(x):
        if pd.isna(x): return np.nan
        return str(x).split(',')[0].strip().upper()
    std['REF'] = std['REF_raw'].apply(norm_allele)
    std['ALT'] = std['ALT_raw'].apply(norm_allele)
    std['QUAL'] = df[cols['qual']] if cols['qual'] in df.columns else np.nan
    std['DP'] = df[cols['depth']] if cols['depth'] in df.columns else np.nan
    std['source_file'] = os.path.basename(path)
    return std, cols

def mark_duplicates(df):
    key = df['locus'].astype(str) + "||" + df['REF'].astype(str) + "||" + df['ALT'].astype(str)
    df = df.copy()
    df['dup_key'] = key
    df['dup_within'] = key.duplicated(keep=False)
    df['dup_within_first'] = key.duplicated(keep='first')
    return df

def is_snp_row(ref, alt):
    valid = set(['A','C','G','T'])
    return (isinstance(ref,str) and isinstance(alt,str) and len(ref)==1 and len(alt)==1 and ref in valid and alt in valid)

def refalt_counts_table(df, label):
    before_mask = df['REF'].notna() & df['ALT'].notna()
    before = df[before_mask].copy()
    before['mut'] = before['REF'].astype(str) + ">" + before['ALT'].astype(str)
    before_counts = before['mut'].value_counts().rename_axis('mut').reset_index(name='count_before')
    after = df[df['is_snp']].copy()
    after['mut'] = after['REF'].astype(str) + ">" + after['ALT'].astype(str)
    after_counts = after['mut'].value_counts().rename_axis('mut').reset_index(name='count_after')
    merged = pd.merge(before_counts, after_counts, on='mut', how='outer').fillna(0).astype({'count_before':int,'count_after':int})
    merged['group'] = label
    return merged.sort_values('count_before', ascending=False)

def mutation_type_counts(df, label):
    if df['mutation_type'].notna().any():
        before = df['mutation_type'].fillna('NA').value_counts().rename_axis('mutation_type').reset_index(name='count_before')
        after = df[df['is_snp']]['mutation_type'].fillna('NA').value_counts().rename_axis('mutation_type').reset_index(name='count_after')
        merged = pd.merge(before, after, on='mutation_type', how='outer').fillna(0).astype({'count_before':int,'count_after':int})
        merged['group'] = label
        return merged.sort_values('count_before', ascending=False)
    else:
        return None

def qual_dp_summary(df):
    rows = {}
    if df['QUAL'].notna().any():
        qual = pd.to_numeric(df['QUAL'], errors='coerce')
        rows['QUAL_n_nonNA'] = int(qual.notna().sum())
        rows['QUAL_mean'] = float(np.nanmean(qual))
        rows['QUAL_median'] = float(np.nanmedian(qual))
    else:
        rows['QUAL_present'] = False
    if df['DP'].notna().any():
        dp = pd.to_numeric(df['DP'], errors='coerce')
        rows['DP_n_nonNA'] = int(dp.notna().sum())
        rows['DP_mean'] = float(np.nanmean(dp))
        rows['DP_median'] = float(np.nanmedian(dp))
    else:
        rows['DP_present'] = False
    return rows

def main(args):
    crh_path = args.crh
    crl_path = args.crl
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)

    crh_df, crh_cols = load_standardize(crh_path)
    crl_df, crl_cols = load_standardize(crl_path)
    crh_df['_group'] = 'CRH'
    crl_df['_group'] = 'CRL'
    # mark duplicates within
    crh_df = mark_duplicates(crh_df)
    crl_df = mark_duplicates(crl_df)
    # across duplicates
    keys_crh = set(crh_df['dup_key'].dropna().unique().tolist())
    keys_crl = set(crl_df['dup_key'].dropna().unique().tolist())
    common_keys = keys_crh.intersection(keys_crl)
    crh_df['dup_across'] = crh_df['dup_key'].isin(common_keys)
    crl_df['dup_across'] = crl_df['dup_key'].isin(common_keys)
    # SNP filter
    crh_df['is_snp'] = crh_df.apply(lambda r: is_snp_row(r['REF'], r['ALT']), axis=1)
    crl_df['is_snp'] = crl_df.apply(lambda r: is_snp_row(r['REF'], r['ALT']), axis=1)
    crh_df['is_indel_like'] = ~crh_df['is_snp']
    crl_df['is_indel_like'] = ~crl_df['is_snp']
    # build summary
    summary = {
        'CRH_rows_read': len(crh_df),
        'CRL_rows_read': len(crl_df),
        'CRH_dup_within': int(crh_df['dup_within'].sum()),
        'CRL_dup_within': int(crl_df['dup_within'].sum()),
        'CRH_dup_across': int(crh_df['dup_across'].sum()),
        'CRL_dup_across': int(crl_df['dup_across'].sum()),
        'CRH_snp_rows': int(crh_df['is_snp'].sum()),
        'CRL_snp_rows': int(crl_df['is_snp'].sum()),
        'CRH_indel_like_rows': int(crh_df['is_indel_like'].sum()),
        'CRL_indel_like_rows': int(crl_df['is_indel_like'].sum())
    }
    # mutation-type counts before/after
    crh_muttype = mutation_type_counts(crh_df, 'CRH')
    crl_muttype = mutation_type_counts(crl_df, 'CRL')
    # REF>ALT tables
    crh_refalt = refalt_counts_table(crh_df, 'CRH')
    crl_refalt = refalt_counts_table(crl_df, 'CRL')
    # qual/dp summary
    crh_qd = qual_dp_summary(crh_df)
    crl_qd = qual_dp_summary(crl_df)

    # Save outputs
    crh_df.to_csv(os.path.join(outdir,"CRH_standardized.csv"), index=False)
    crl_df.to_csv(os.path.join(outdir,"CRL_standardized.csv"), index=False)
    crh_df[crh_df['is_snp']].to_csv(os.path.join(outdir,"CRH_SNPs.csv"), index=False)
    crl_df[crl_df['is_snp']].to_csv(os.path.join(outdir,"CRL_SNPs.csv"), index=False)
    crh_df[crh_df['is_indel_like']].to_csv(os.path.join(outdir,"CRH_indel_like.csv"), index=False)
    crl_df[crl_df['is_indel_like']].to_csv(os.path.join(outdir,"CRL_indel_like.csv"), index=False)
    crh_df[crh_df['dup_within']].to_csv(os.path.join(outdir,"CRH_within_duplicates.csv"), index=False)
    crl_df[crl_df['dup_within']].to_csv(os.path.join(outdir,"CRL_within_duplicates.csv"), index=False)
    pd.concat([crh_df[crh_df['dup_across']], crl_df[crl_df['dup_across']]], ignore_index=True).to_csv(os.path.join(outdir,"across_group_duplicates.csv"), index=False)

    crh_refalt.to_csv(os.path.join(outdir,"CRH_refalt_counts_before_after.csv"), index=False)
    crl_refalt.to_csv(os.path.join(outdir,"CRL_refalt_counts_before_after.csv"), index=False)
    if crh_muttype is not None:
        crh_muttype.to_csv(os.path.join(outdir,"CRH_mutation_type_counts_before_after.csv"), index=False)
    if crl_muttype is not None:
        crl_muttype.to_csv(os.path.join(outdir,"CRL_mutation_type_counts_before_after.csv"), index=False)

    # Save summary CSV
    pd.DataFrame([summary]).to_csv(os.path.join(outdir,"qc_summary.csv"), index=False)
    # Save QUAL/DP JSON-like
    qd_df = pd.DataFrame([
        {'group':'CRH', **crh_qd},
        {'group':'CRL', **crl_qd}
    ])
    qd_df.to_csv(os.path.join(outdir,"QUAL_DP_summary.csv"), index=False)

    # Print short summary to stdout
    print("QC completed. Summary:")
    for k,v in summary.items():
        print(f"  {k}: {v}")
    print("Files saved in:", outdir)
    print("Key outputs:")
    print("  CRH_standardized.csv, CRL_standardized.csv")
    print("  CRH_SNPs.csv, CRL_SNPs.csv, CRH_indel_like.csv, CRL_indel_like.csv")
    print("  CRH_refalt_counts_before_after.csv, CRL_refalt_counts_before_after.csv")
    print("  QC summary: qc_summary.csv and QUAL_DP_summary.csv")
    if crh_muttype is not None or crl_muttype is not None:
        print("  mutation_type counts (before/after) files exist if column detected.")

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="QC & preprocess variant tables")
    parser.add_argument('--crh', required=True, help='CRH Excel file (first sheet used)')
    parser.add_argument('--crl', required=True, help='CRL Excel file (first sheet used)')
    parser.add_argument('--outdir', default='cr_qc_outputs', help='output directory')
    args = parser.parse_args()
    main(args)

