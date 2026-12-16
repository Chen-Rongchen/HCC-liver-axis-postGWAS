"""Optional external audit of the 503-person European GRCh37 PLINK panel."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from hashlib import file_digest
import csv, sys
import numpy as np
import openpyxl

prefix, out = map(Path,sys.argv[1:])
out.mkdir(exist_ok=True,parents=True)
def write(name,fields,records):
    with (out/(name+'.tsv')).open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(records)

wb=openpyxl.load_workbook('frozen.xlsx',read_only=True)
def table(n):
    rows=wb['S'+str(n)].values
    fields=next(rows)
    return [dict(zip(fields,r)) for r in rows]
genes={r['gene_symbol'] for r in table(10) if r['B']==4}
by_gene=defaultdict(set)
for r in table(16):
    if r['gene_symbol'] in genes and r['allele_verified']:
        by_gene[r['gene_symbol']].add(r['variant_key'])
pairs={p for variants in by_gene.values() for p in combinations(sorted(variants),2)}
wanted=set.union(*by_gene.values())
positions={tuple(k.split(':')[1:3]) for k in wanted}
matches=defaultdict(list)
with prefix.with_suffix('.bim').open() as f:
    for i,s in enumerate(f):
        c,rs,_,pos,a,b=s.split()
        if (c,pos) in positions:
            matches[':'.join(['GRCh37',c,pos]+sorted((a,b)))].append((i,rs,b))
n=len(prefix.with_suffix('.fam').read_text().splitlines())
assert n==503 and len(wanted)==20 and len(pairs)==23
dosages={}
stats=[]
width=(n+3)//4
with prefix.with_suffix('.bed').open('rb') as f:
    assert f.read(3)==bytes([108,27,1])
    for k in sorted(wanted):
        (i,rs,a2),=matches[k]
        f.seek(3+width*i)
        codes=(np.frombuffer(f.read(width),dtype=np.uint8)[:,None] >> np.array([0,2,4,6]) & 3).flatten()[:n]
        assert 1 not in codes
        x=np.array([0,-1,1,2],dtype=np.int64)[codes]
        dosages[k]=x
        stats.append((k,rs,a2,n,x.sum(),x@x))
write('reference_variants','key rsid counted_allele n dosage_sum sum_squares',stats)
write('reference_products','key_a key_b sum_products',[(a,b,dosages[a]@dosages[b]) for a,b in sorted(pairs)])
hashes=[]
for ext in ['.bed','.bim','.fam']:
    p=prefix.with_suffix(ext)
    with p.open('rb') as f:
        hashes.append((p.name,file_digest(f,'sha256').hexdigest()))
write('reference_hashes','file sha256',hashes)
