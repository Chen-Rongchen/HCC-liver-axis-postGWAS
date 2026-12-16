"""External audit. Arguments: selected mapping directory, seed coordinate file, public derived directory, output directory."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,sys,gzip,hashlib
import openpyxl
src,seeds,public,out=map(Path,sys.argv[1:])
out.mkdir(exist_ok=True,parents=True)
used=[]
def rows(p):
    used.append((p.name,hashlib.sha256(p.read_bytes()).hexdigest()))
    with (gzip.open(p,'rt') if p.suffix=='.gz' else p.open()) as f:
        return list(csv.DictReader(f,delimiter='\t'))
def write(name,fields,items):
    with (out/(name+'.tsv')).open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(items)
wb=openpyxl.load_workbook('frozen.xlsx',read_only=True)
def sheet(n):
    fields,*data=wb['S'+str(n)].values
    return [dict(zip(fields,row)) for row in data]
ref=defaultdict(list)
for r in rows(seeds):
    ref[int(r['chr'])].append((int(float(r['gtf_start'])),int(float(r['gtf_end'])),r['gene_symbol'],r['seed_role']))
write('reference_bodies','chromosome start_grch37 end_grch37 gene_symbol role',[(c,*v) for c in sorted(ref) for v in sorted(ref[c])])
dic={int(r['variant_index']):r for r in rows(src/'variant_dictionary.tsv.gz')}
def locus(k):
    r=dic[k]
    return int(r['chromosome']),int(r['position_grch37'])
hits={k:{g for a,b,g,_ in ref[c] if a<=v<=b} for k in dic for c,v in [locus(k)]}
mapped=defaultdict(list)
count=Counter()
p=src/'frozen_candidate_mapping_edges.tsv.gz'
used.append((p.name,hashlib.sha256(p.read_bytes()).hexdigest()))
with gzip.open(p,'rt') as f:
    next(f)
    for line in f:
        gene,k=line.split()
        mapped[gene].append(int(k))
        count[gene]+=1
profile=[]
for r in sheet(18):
    g=r['gene_symbol']
    c,={locus(k)[0] for k in mapped[g]}
    assert len(mapped[g])==len(set(mapped[g]))
    pos=[locus(k)[1] for k in mapped[g]]
    touched=set().union(*(hits[k] for k in mapped[g]))
    assert bool(touched)==r['input_in_R']
    profile.append((g,c,count[g],len(pos),min(pos),max(pos),';'.join(sorted(touched)),r['retained_by_rule_A']))
write('selected_mapping','gene_symbol chromosome records unique_keys first_position last_position reference_bodies_hit retained',profile)
mins=defaultdict(set)
for r in sheet(16):
    k=r['variant_index']
    assert r['variant_key']==dic[k]['variant_key']
    if r['allele_verified']:mins[r['event_id']].add(k)
events={r['event_id']:r for r in sheet(10)}
membership=[]
patterns=[]
for t in sorted({r['trait'] for r in events.values()}):
    data=rows(src/f'inputs_{t}.tsv.gz')
    actual={int(r['variant_index']) for r in data}
    checked={int(r['variant_index']) for r in data if r['allele_verified']=='True'}
    sub={e:r for e,r in events.items() if r['trait']==t}
    scores={int(r['variant_index']):float(r['p']) for r in data}
    incidence=defaultdict(list)
    for e,r in sub.items():
        if r['minimum_P']<=1e-300:
            continue
        candidates=[k for k in mapped[r['gene_symbol']] if k in actual]
        best=min(candidates,key=scores.get)
        assert mins[e]=={best} and abs(scores[best]/r['minimum_P']-1)<1e-14
        assert sum(scores[k]==scores[best] for k in candidates)==1
        for k in candidates:
            incidence[k].append(e)
    groups=Counter((tuple(es),k in checked) for k,es in incidence.items())
    patterns.extend((t,';'.join(es),v,n) for (es,v),n in groups.items())
    union=set().union(*(mins[e] for e in sub))
    for e,r in sorted(sub.items()):
        g=r['gene_symbol']
        available=set(mapped[g])&actual
        assert len(available)==r['n_actual_variants'] and len(available&checked)==r['n_allele_verified_variants']
        assert mins[e]<=available&checked
        membership.append((e,len(available),';'.join(map(str,sorted(union&available)))))
write('input_membership','event_id actual_input_count observed_same_trait_minima_in_input',membership)
mask={r['gene_symbol']:r['excluded']=='True' for r in rows(public/'S26_whole_universe_mask.tsv')}
samples=[]
for a in ['EUR','EAS']:
    model=rows(public/f'boundary_{a}_common_model_sample.tsv')
    samples.extend((a,r['gene_symbol'],r['chr'],r['high'],r[a+'_ld_block'],not mask[r['gene_symbol']]) for r in model)
write('model_membership','ancestry gene_symbol chromosome high block retained',samples)
universe=rows(public/'boundary_analysis_source.tsv')
write('top1_eur','gene_symbol chromosome supported',[(r['gene_symbol'],r['chr'],r['liver_nomination_flag']) for r in universe if r['seed_gene']=='False' and r['EUR_fraction'] and float(r['EUR_fraction'])<=0.01])
write('priority_groups','trait event_ids verified variants',patterns)
write('rank_selection','gene_symbol B EUR_fraction EAS_fraction',
      [(r['gene_symbol'],r['B'],r['EUR_fraction'],r['EAS_fraction']) for r in universe
       if r['seed_gene']=='False' and int(r['B'])>=4])
write('input_hashes','filename sha256',sorted(used))
