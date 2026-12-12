"""Build S3 inputs (isoform_counts.csv + depth_table.csv) from the manually-merged
all_read_isoform_exon_mapping.tsv — xiaoxiong's exact spec (2026-08-27):
  ① isoform_counts: gene_id,isoform_id,count — one-read-one-vote, exclude uncategorized/novel
  ② depth_table:    gene_id,n_reads         — n_g incl uncategorized (depth is depth)
Both start from drop_duplicates(['Read','geneID']).
"""
import pandas as pd, sys
TSV = sys.argv[1]; BASE = sys.argv[2]
print("reading (usecols Read/Isoform/geneID)...", flush=True)
df = pd.read_csv(TSV, sep='\t', usecols=['Read','Isoform','geneID'])
print(f"  {len(df):,} rows; dedup (Read,geneID)...", flush=True)
df = df.drop_duplicates(['Read','geneID'])
print(f"  {len(df):,} unique (read,gene) votes", flush=True)
# ② depth (incl uncategorized)
dep = (df.groupby('geneID').size().reset_index(name='n_reads')
         .rename(columns={'geneID':'gene_id'}))
dep.to_csv(f"{BASE}/depth_table.csv", index=False)
print(f"  depth_table.csv: {len(dep):,} genes", flush=True)
# ① isoform_counts (exclude uncategorized/novel)
iso_df = df[~df['Isoform'].str.contains('uncategorized|novel', case=False, na=True)]
iso = (iso_df.groupby(['geneID','Isoform']).size().reset_index(name='count')
             .rename(columns={'geneID':'gene_id','Isoform':'isoform_id'}))
iso.to_csv(f"{BASE}/isoform_counts.csv", index=False)
print(f"  isoform_counts.csv: {len(iso):,} rows, {iso['gene_id'].nunique():,} genes", flush=True)
