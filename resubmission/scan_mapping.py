"""External audit of all 22 Broadaway chromosome files. Run from the bundle root."""
from pathlib import Path
from hashlib import sha256
from collections import Counter
import csv, sys
from array import array
import numpy as np
src=Path(sys.argv[1])
out=Path(sys.argv[2])
out.mkdir(exist_ok=True,parents=True)
def write(name,fields,rows):
    with (out/name).open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)
summary=[]
duplicates=[]
genes=Counter()
pergene={}
for chrom in range(1,23):
    p=src/f'Liver_eQTL_Meta_Analysis_20240305_CHR{chrom}.tsv'
    digest=sha256()
    keys={}
    n=0
    packed=array("Q")
    with p.open('rb') as f:
        header=next(f)
        digest.update(header)
        assert header.split()[12]==b'GeneSymbol'
        for line in f:
            digest.update(line)
            row=line.split(b'\t')
            pos,ref,alt,g=row[3],row[4],row[5],row[12]
            variant=keys.setdefault(pos,(ref,alt))
            if variant!=(ref,alt):
                assert variant==(alt,ref)
            gene=pergene.setdefault(g,len(pergene))
            packed.append((gene<<32)+int(pos))
            n+=1
    indices=np.frombuffer(packed,dtype=np.uint64)
    indices.sort()
    repeated=indices[1:][indices[1:]==indices[:-1]]
    names=list(pergene)
    counts=np.bincount((indices>>32).astype(np.int32))
    for j,v in enumerate(counts):
        if v: genes[names[j]]+=int(v)
    for key,extra in sorted(Counter(map(int,repeated)).items()):
        pos=key & 0xffffffff
        a,b=keys[str(pos).encode()]
        duplicates.append((chrom,names[key>>32].decode(),pos,a.decode(),b.decode(),extra+1,extra))
    summary.append((chrom,p.name,digest.hexdigest(),n,len(keys),n-len(repeated),len(repeated)))
    print(chrom,n,len(repeated),flush=True)
write('mapping_chromosomes.tsv','chromosome source sha256 records distinct_positions unique_gene_variant_pairs duplicate_records',summary)
write('duplicate_keys.tsv','chromosome gene_symbol position_grch37 nea ea records extra_records',duplicates)
extra=Counter()
for r in duplicates:extra[r[1]]+=r[-1]
write('mapping_totals.tsv','genes records distinct_pairs duplicates genes_with_duplicates',
      [(len(genes),sum(genes.values()),sum(genes.values())-sum(extra.values()),sum(extra.values()),len(extra))])
write('affected_genes.tsv','gene_symbol records distinct_pairs duplicate_records',
      [(g,genes[g.encode()],genes[g.encode()]-c,c) for g,c in sorted(extra.items())])
