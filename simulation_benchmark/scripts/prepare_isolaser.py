"""Prepare sorted isoLASER annotation and read assignments from generated inputs."""
import argparse
import gzip
import re
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser()
p.add_argument('--gtf', required=True)
p.add_argument('--mapping', required=True)
p.add_argument('--out', required=True)
a=p.parse_args(); out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
rows=[]
opener=gzip.open if a.gtf.endswith('.gz') else open
with opener(a.gtf,'rt') as src:
    for line in src:
        if line.startswith('#') or not line.strip(): continue
        fields=line.rstrip('\n').split('\t')
        fields[8]=re.sub(r'(gene_name ")([^"]+)(")', lambda m: m[1]+m[2].replace('/','_')+m[3],fields[8])
        rows.append(fields)
rows.sort(key=lambda f:(f[0],int(f[3]),int(f[4])))
with open(out/'genes.gtf','w') as dst:
    for fields in rows: dst.write('\t'.join(fields)+'\n')
m=pd.read_csv(a.mapping,sep='\t')
m.loc[m.Keep==1,['Read','Isoform']].to_csv(out/'read_isoform_mapping.tsv',sep='\t',index=False,header=False)
