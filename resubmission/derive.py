"""Generate resubmission supplementary tables (S19-S24) and figure source data from the frozen workbook. Run from this directory."""
from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations
from hashlib import sha256
from statistics import median
from math import isclose
from zipfile import ZipFile, ZIP_DEFLATED
from io import BytesIO
from datetime import datetime
import csv
import openpyxl as xl
from openpyxl.comments import Comment
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter

src = Path('frozen.xlsx')
assert sha256(src.read_bytes()).hexdigest() == '1e532f0159d4b0fb5b0b7218093937777b6ca3b416244d02f68ca1c8bd25a540'
out = Path('resubmission_derived')
out.mkdir(exist_ok=True)
wb = xl.load_workbook(src)
def table(i):
    data = wb[f'S{i}'].values
    fields = next(data)
    return [dict(zip(fields, r)) for r in data]
def index(rows, field):
    d = {r[field]:r for r in rows}
    assert len(rows)==len(d)
    return d
def save(name, rows):
    with (out/(name+'.tsv')).open('w', newline='') as f:
        w=csv.DictWriter(f, list(rows[0]), delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    if name.startswith('S'):
        sh=wb.create_sheet(name.split('_')[0])
        sh.append(list(rows[0]))
        for row in rows: sh.append(list(row.values()))

reference_map={6:8,7:9,8:10,9:11,10:12,11:13,12:14}
corrected={}
for i,r in enumerate(table(1),2):
    old=r['main_reference_number']
    if old in reference_map:
        cell=wb['S1'].cell(i,list(r).index('main_reference_number')+1)
        cell.value=reference_map[old]
        corrected[cell.coordinate]=(old,cell.value)
assert len(corrected)==10

events=index(table(10),'event_id')
genes=index(table(18),'gene_symbol')
pairs=table(11)
variants=table(16)
assert (len(events),len(genes),len(pairs),len(variants))==(1465,283,3224,2693)
by_gene=defaultdict(dict)
floor=set()
for e,r in events.items():
    by_gene[r['gene_symbol']][r['trait']]=e
    if r['minimum_P']<=1e-300: floor.add(e)
assert set(by_gene)==set(genes) and sum(map(len,by_gene.values()))==1465
verified=defaultdict(set)
coords=defaultdict(set)
allkeys=defaultdict(set)
for r in variants:
    e,k=r['event_id'],r['variant_key']
    assert by_gene[r['gene_symbol']][r['trait']]==e and k not in allkeys[e]
    assert ':'.join(k.split(':')[1:3])==r['coordinate_key'] and r['p']==events[e]['minimum_P']
    allkeys[e].add(k)
    coords[e].add(r['coordinate_key'])
    if r['allele_verified']: verified[e].add(k)
for e,r in events.items():
    for pool,key,num in [(verified,'minimum_verified_variant_keys','n_verified_minimum_P_variants'),(allkeys,'minimum_variant_keys','n_minimum_P_variants')]:
        assert pool[e]==set(r[key].split(';')) and len(pool[e])==r[num]
assert len(floor)==27
shared=Counter()
seen=set()
part=Counter()
for r in pairs:
    g,a,b=r['gene_symbol'],r['event_a'],r['event_b']
    assert (by_gene[g][r['trait_a']],by_gene[g][r['trait_b']])==(a,b)
    flag=bool(verified[a]&verified[b])
    assert flag==r['shared_verified_minimum_variant']==bool(coords[a]&coords[b])
    seen.add(tuple(sorted((a,b))))
    shared[g]+=flag
    part[bool({a,b}&floor),flag]+=1
assert seen=={tuple(sorted(p)) for t in by_gene.values() for p in combinations(t.values(),2)}
assert len(seen)==3224 and sum(shared.values())==544
assert round(median(r['actual_map_Jaccard'] for r in pairs),6)==0.860678
for r in table(12):
    f=r['either_event_at_floor']
    assert (part[f,True],part[f,True]+part[f,False])==(r['n_pairs_shared_minimum'],r['n_pairs'])==((80,108) if f else (464,3116))
assert all(shared[r['gene_symbol']]==r['n_shared_minimum_pairs'] for r in table(13))
assert sum(r['shared_minimum_pairs'] for r in table(15))==544
assert {r['gene_symbol'] for r in table(9)}==set(genes)
s19=[]
four={}
for g,t in sorted(by_gene.items()):
    b=len(t)
    assert genes[g]['n_events']==b and all(events[e]['B']==b for e in t.values())
    n=b*(b-1)//2
    if b==4:
        assert all(len(allkeys[e])==len(verified[e])==1 and e not in floor for e in t.values())
        four[g]=len(set.union(*(verified[e] for e in t.values())))
    s19.append(dict(gene_symbol=g,B=b,pairs=n,shared_pairs=shared[g],sharing='all' if shared[g]==n else 'some' if shared[g] else 'none',distinct_verified_B4=four.get(g)))
assert Counter(r['B'] for r in s19)=={4:94,5:95,6:44,7:50}
assert Counter(four.values())=={1:4,2:12,3:62,4:16}
assert Counter(r['sharing'] for r in s19)=={'all':4,'some':180,'none':99}
assert {r['gene_symbol'] for r in s19 if r['sharing']=='all'}=={g for g in four if four[g]==1}=={'CLMN','DICER1','DICER1-AS1','IFI30'}
save('S19_gene_variant_composition',s19)
traits=['CIRR','LIVER_FAT','NAFLD','ALT']
chosen=sorted((g for g in four if set(by_gene[g])==set(traits)),key=lambda g:(four[g],g))
codes=dict(zip(['19:19283268:C:T','19:19294392:A:T','19:19273337:C:T','19:19260760:C:G','19:19277779:A:G','19:19261851:C:T','1:220970028:A:G','1:220973563:C:T'],'ABCDEFGH'))
s20=[]
for g in chosen:
    r=genes[g]
    assert not (r['any_min_in_R'] or r['tss_in_R'] or r['audit_tss_in_R'])
    assert r['retained_by_rule_A']==(g=='DUSP10')== (not r['input_in_R'])
    for t in traits:
        e=by_gene[g][t]
        k,=verified[e]
        s20.append(dict(gene_symbol=g,trait=t,event_id=e,variant_key=k,display_id=codes[k.removeprefix('GRCh37:')],distinct_variants=four[g],any_min_in_R=r['any_min_in_R'],input_in_R=r['input_in_R'],tss_in_R=r['tss_in_R'],retained_by_rule_A=r['retained_by_rule_A'],highlight=g in ('IFI30','MPV17L2','PIK3R2'),selection='post hoc exact four-trait set'))
assert Counter(four[g] for g in chosen)=={1:1,2:12,4:1}
for g,ids in [('IFI30','AAAA'),('MPV17L2','ABAA'),('PIK3R2','CDEF')]:
    assert ''.join(r['display_id'] for r in s20 if r['gene_symbol']==g)==ids
pos=[int(r['variant_key'].split(':')[2]) for r in s20 if r['highlight']]
assert (max(pos)-min(pos),19379549-max(pos),19379549-min(pos))==(33632,85157,118789)
save('S20_exact_trait_set',s20)

def reuse(ids):
    idx=defaultdict(set)
    for e in ids:
        for k in verified[e]: idx[events[e]['trait'],k].add(events[e]['gene_symbol'])
    return {e:any(len(idx[events[e]['trait'],k])>1 for k in verified[e]) for e in ids}
raw=reuse(events)
# Rebuild the sharing index from scratch after removing floor events instead of filtering full-set flags.
again=reuse(events.keys()-floor)
assert (sum(raw.values()),sum(raw[e] for e in floor),len(again),sum(again.values()))==(1436,27,1438,1409)
assert all(raw[e]==v for e,v in again.items())
s21=[dict(event_id=e,gene_symbol=r['gene_symbol'],trait=r['trait'],at_floor=e in floor,shared_full=raw[e],shared_rebuilt=again.get(e)) for e,r in events.items()]
save('S21_cross_gene_sharing',s21)
save('Fig2_counts',[dict(unit=u,numerator=a,denominator=b) for u,a,b in [
    ('genes_any_pair',sum(x>0 for x in shared.values()),len(genes)),('pairs',sum(shared.values()),len(pairs)),('events',sum(raw.values()),len(raw)),('floor',sum(raw[e] for e in floor),len(floor)),('nonfloor_original',sum(raw[e] for e in again),len(again)),('nonfloor_rebuilt',sum(again.values()),len(again))]])
s22=[]
for r in variants:
    if not r['allele_verified']: continue
    c,p=r['coordinate_key'].split(':')
    if r['variant_key']=='GRCh37:19:19379549:C:T': region='rs58542926'
    elif c=='6' and 25684587<=int(p)<=26791233: region='chr6'
    else: continue
    a=genes[r['gene_symbol']]
    assert a['any_min_in_R']==(region=='rs58542926') and a['retained_by_rule_A']==(region=='chr6')
    s22.append(dict(region=region,event_id=r['event_id'],gene_symbol=r['gene_symbol'],trait=r['trait'],variant_key=r['variant_key'],any_min_in_R=a['any_min_in_R'],retained_by_rule_A=a['retained_by_rule_A']))
for reg,counts in [('rs58542926',(50,154,1,6)),('chr6',(62,194,10,4))]:
    sub=[r for r in s22 if r['region']==reg]
    assert tuple(len({r[k] for r in sub}) for k in ['gene_symbol','event_id','variant_key','trait'])==counts
    assert len(sub)==counts[1]
assert {r['variant_key'] for r in s22}<={r['variant_key'] for r in table(14)}
save('S22_region_membership',s22)
over={g for g,r in genes.items() if r['any_min_in_R']}
ret={g for g,r in genes.items() if r['retained_by_rule_A']}
assert not ret&over and (len(over),sum(r['n_min_events'] for r in genes.values()),len(ret))==(157,607,111)
unplaced={g for g in ret if not genes[g]['audit_final_EUR_block']}
assert len(unplaced)==3 and all(any(k.startswith('GRCh37:6:') and 23936619<=int(k.split(':')[2])<=29737971 for e in by_gene[g].values() for k in allkeys[e]) for g in unplaced)
assert {g for g in ret-unplaced if not genes[g]['audit_final_EUR_block'].startswith('EUR:chr6:')}=={'DUSP10'}
# Fig. 3b counts distinct events; Fig. 3c counts Rule A retained genes. The S18 overlap flag is gene-level.
rs_events={r['event_id'] for r in s22 if r['region']=='rs58542926'}
chr6_genes={r['gene_symbol'] for r in s22 if r['region']=='chr6'}
overlap_events=sum(r['n_min_events'] for r in genes.values())
assert chr6_genes <= ret
save('Fig3_overlap',[
    dict(unit='genes',count=len(over),total=len(genes)),
    dict(unit='events',count=overlap_events,total=len(events)),
    dict(unit='rs58542926_in_overlapping_events',count=len(rs_events),total=overlap_events),
    dict(unit='chr6_in_retained_genes',count=len(chr6_genes),total=len(ret))])
# S23 stratifies by gene TSS block; cross-gene sharing partners are always searched across all 283 selected genes.
blocks={r['gene_symbol']:r['audit_final_EUR_block'] for r in table(9)}
assert blocks=={g:t['audit_final_EUR_block'] for g,t in genes.items()}
assigned={g for g,b in blocks.items() if b}
chr6={g for g in assigned if blocks[g].startswith('EUR:chr6:')}
regions={'chr6':chr6,'other_assigned':assigned-chr6,'unassigned':set(genes)-assigned}
block_names=set(blocks.values())-{None}
assert (len(assigned),len(block_names),len({b.split(':')[1] for b in block_names}))==(277,22,7)
assert len({v['EUR_block'] for v in variants if v['EUR_block']})==12

def region_counts(level,region,members):
    rows=[r for r in s19 if r['gene_symbol'] in members]
    ids=[e for e,t in events.items() if t['gene_symbol'] in members]
    ng=sum(t['shared_pairs']>0 for t in rows)
    np=sum(t['pairs'] for t in rows)
    sp=sum(t['shared_pairs'] for t in rows)
    ne=sum(raw[e] for e in ids)
    return dict(level=level,tss_group=region,genes=len(rows),genes_any_pair=ng,gene_fraction=round(ng/len(rows),6),
                trait_pairs=np,shared_pairs=sp,pair_fraction=round(sp/np,6),
                events=len(ids),shared_events=ne,event_fraction=round(ne/len(ids),6),
                retained_by_rule_A=len(members&ret),excluded_by_rule_A=len(members-ret),
                support_profiles=len({tuple(sorted(by_gene[g])) for g in members}))
s23=[region_counts('total','all',set(genes))]
s23.extend(region_counts('stratum',k,v) for k,v in regions.items())
def block_order(block):
    _,chrom,span=block.split(':')
    return int(chrom[3:]),int(span.split('-')[0])
for block in sorted(block_names,key=block_order):
    s23.append(region_counts('block',block,{g for g in assigned if blocks[g]==block}))
for field in ['genes','genes_any_pair','trait_pairs','shared_pairs','events','shared_events']:
    assert s23[0][field]==sum(t[field] for t in s23[1:4])==sum(t[field] for t in s23[3:])
save('S23_tss_block_sharing',s23)

# S24 separates pair-level actual input overlap (S11) from trait-combination median overlap (S15).
s24=[]
def pair_summary(source,criterion,group,rows):
    k=sum(r['shared_verified_minimum_variant'] for r in rows)
    s24.append(dict(source=source,criterion=criterion,tss_group=group,
        trait_combinations=len({(r['trait_a'],r['trait_b']) for r in rows}),
        genes=len({r['gene_symbol'] for r in rows}),trait_pairs=len(rows),
        shared_pairs=k,distinct_pairs=len(rows)-k,pair_fraction=round(k/len(rows),6),
        floor_pairs=sum(r['event_a'] in floor or r['event_b'] in floor for r in rows)))
pair_summary('S11','all','all',pairs)
for group,members in [('all',set(genes)),*regions.items()]:
    subset=[t for t in pairs if t['gene_symbol'] in members]
    for high,op in [(True,'>=0.90'),(False,'<0.90')]:
        pair_summary('S11','actual_map_Jaccard '+op,group,[t for t in subset if (t['actual_map_Jaccard']>=.9)==high])
for key in ['identical_actual_sets','identical_verified_sets']:
    same=[t for t in pairs if t[key]]
    pair_summary('S11',key,'all',same)
    for chrom,traits in [('chr2',('GGT','ALP')),('chr19',('ALT','ALP'))]:
        part_rows=[t for t in same if blocks[t['gene_symbol']].startswith('EUR:'+chrom+':')]
        assert {(r['trait_a'],r['trait_b']) for r in part_rows}=={traits}
        pair_summary('S11',key,chrom+' / '+'-'.join(traits),part_rows)
combo_median={(t['trait_a'],t['trait_b']):t['median_input_Jaccard'] for t in table(15)}
for high,op in [(True,'>=0.90'),(False,'<0.90')]:
    rows=[t for t in pairs if (combo_median[t['trait_a'],t['trait_b']]>=.9)==high]
    pair_summary('S15','median_input_Jaccard '+op,'all',rows)
save('S24_input_overlap',s24)
for name in ['S23','S24']:
    sh=wb[name]
    for col in sh.columns:
        if col[0].value.endswith('_fraction'):
            for cell in col[1:]: cell.number_format='0.0%'
    sh.sheet_view.zoomScale=85
    sh.sheet_properties.pageSetUpPr.fitToPage=True
    sh.page_setup.orientation='landscape'
    sh.page_setup.fitToWidth=1
    sh.page_setup.fitToHeight=1

for sheet,cell,note in [
    ('S23','A1','Use either the three stratum rows or the 22 block rows plus the unassigned row. Do not add overlapping summaries.'),
    ('S23','B1','Groups refer to the gene TSS assignment in EUR. They do not identify the block of a minimum-P variant.'),
    ('S23','J1','For each event in this group, the search for another gene with a verified minimum in the same trait covered all 283 selected genes, including genes outside the group.'),
    ('S23','K1','Shared events divided by events in this group. Partners may occur anywhere among the 283 selected genes.'),
    ('S23','N1','Number of distinct complete sets of supporting traits in the row. Counts of distinct sets are not additive.'),
    ('S24','D1','Distinct trait combinations contributing to this stratum. The eight pairs common to both assigned groups are listed in common_pairs.tsv.'),
    ('S24','B1','Post hoc comparisons. S11 groups individual within-gene pairs. S15 groups trait combinations by median overlap. Identical actual and verified sets are separate criteria on input sets.'),
    ('S24','H1','Pairs without a common verified minimum. In these data their minimum coordinates are disjoint.')]:
    field=wb[sheet][cell]
    field.comment=Comment(note,'Study authors')
    field.comment.width=330
    field.comment.height=108

# A variant can recur across traits; deduplicate jointly by (trait, verified variant key).
def key_summary(label,ids):
    index=defaultdict(set)
    for e in ids:
        for key in verified[e]:
            index[events[e]['trait'],key].add(events[e]['gene_symbol'])
    sizes=list(map(len,index.values()))
    return dict(subset=label,events=len(ids),tied_events=sum(len(allkeys[e])>1 for e in ids),
                unverified_records=sum(len(allkeys[e]-verified[e]) for e in ids),
                verified_combinations=len(index),verified_variants=len({k for t,k in index}),
                min_genes=min(sizes),median_genes=median(sizes),max_genes=max(sizes))
key_rows=[key_summary('all',events),key_summary('nonfloor',set(events)-floor),key_summary('floor',floor)]
for trait in ['ALP','ALT']:
    key_rows.append(key_summary('floor_'+trait,{e for e in floor if events[e]['trait']==trait}))
assert len({(v['trait'],v['variant_key']) for v in variants})==279
assert [r['verified_combinations'] for r in key_rows]==[278,109,169,164,5]
assert [r['verified_variants'] for r in key_rows]==[249,83,169,164,5]
assert all(len(allkeys[e])==len(verified[e])==1 for e in set(events)-floor)
save('trait_variant_counts',key_rows)


models=[r for r in table(17) if r['version']=='collision_repaired']
assert len(models)==4
for r,expected in zip(models,[(2.63,.692,-.004,1.388),(1.55,.003,-.743,.748),(2.05,.256,-.187,.698),(1.74,.155,-.244,.554)]):
    a,b,c,d=[r[k] for k in ('nominee_top5','nominee_total','background_top5','background_total')]
    assert isclose(a*(d-c)/((b-a)*c),r['OR'])
    assert (round(r['OR'],2),*(round(r[k],3) for k in ('estimate','ci_low','ci_high')))==expected
    assert (r['n'],r['high_n'],r['low_n'])==((1652,443,1209) if r['part']=='original' else (1259,214,1045))
    if r['part']=='original':
        m,=[q for q in table(6) if q['branch']=='boundary' and q['scope']=='support' and q['model']=='M2' and q['ancestry']==r['ancestry']]
        assert all(isclose(r[k],m[k]) for k in ('estimate','ci_low','ci_high'))
        if r['ancestry']=='EUR': assert (round(m['bootstrap_ci_low'],3),round(m['bootstrap_ci_high'],3))==(.063,1.404)
save('FigS1_and_Table1',models)
def audited(name):
    with Path('audit',name+'.tsv').open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
mapping=index(audited('selected_mapping'),'gene_symbol')
assert set(mapping)==set(genes)
refs=audited('reference_bodies')
assert len(refs)==56
for g,row in mapping.items():
    assert (row['retained']=='True')==(g in ret)
    assert bool(row['reference_bodies_hit'])==genes[g]['input_in_R']
    assert int(row['records'])==int(row['unique_keys'])==events[next(iter(by_gene[g].values()))]['n_fixed_variants']
wide={v['gene_symbol'] for v in variants if v['allele_verified'] and v['variant_key'].startswith('GRCh37:6:')}
assert wide=={g for g,t in mapping.items() if t['chromosome']=='6'}==chr6|unplaced
assert wide<=ret and len(wide)==110
composition=[]
for label,d in [('Before Rule A',set(genes)),('After Rule A',ret)]:
    composition.append(dict(stage=label,genes=len(d),chr6_minimum=len(d&wide),other=len(d-wide),
                            interval_minimum=len(d&chr6_genes),chr6_tss=len(d&chr6),unassigned_tss=len(d-assigned)))
save('Fig3_composition',composition)
boundary=min(int(r['start_grch37']) for r in refs if r['chromosome']=='6')
left=min(int(mapping[g]['first_position']) for g in wide)
right=max(int(mapping[g]['last_position']) for g in wide)
save('chr6_coverage',[dict(genes=len(wide),records=sum(int(mapping[g]['records']) for g in wide),start=left,end=right,
                            first_reference_start=boundary,distance_bp=boundary-right)])
assert right<boundary
design=audited('model_membership')
model_counts=[]
for anc in ['EUR','EAS']:
    for part in ['original','retained']:
        rows=[r for r in design if r['ancestry']==anc and (part=='original' or r['retained']=='True')]
        report,=[r for r in models if r['part']==part and r['ancestry']==anc]
        assert len(rows)==report['n'] and len({r['block'] for r in rows})==report['blocks']
        model_counts.append(dict(ancestry=anc,stage=part,genes=len(rows),chromosomes=len({r['chromosome'] for r in rows}),
                                 chr6=sum(r['chromosome']=='6' for r in rows),high=sum(r['high']=='1' for r in rows)))
save('regression_composition',model_counts)
per_event=index(audited('input_membership'),'event_id')
assert per_event.keys()==events.keys()
vmin=defaultdict(set)
for v in variants:
    if v['allele_verified']:vmin[v['event_id']].add(str(v['variant_index']))
counts=Counter((events[e]['trait'],k) for e,r in per_event.items() for k in r['observed_same_trait_minima_in_input'].split(';'))
opportunity=[]
for e,r in sorted(per_event.items()):
    assert int(r['actual_input_count'])==events[e]['n_actual_variants']
    assert vmin[e]<=set(r['observed_same_trait_minima_in_input'].split(';'))
    present=any(counts[events[e]['trait'],k]>1 for k in vmin[e])
    assert present or not raw[e]
    opportunity.append(dict(event_id=e,observed_minimum_in_another_input=present,also_minimum_elsewhere=raw[e]))
assert sum(x['observed_minimum_in_another_input'] for x in opportunity)==1464
save('minimum_input_overlap',opportunity)
combinations_by_group=[]
for group,members in regions.items():
    f=Counter(tuple(sorted(by_gene[g])) for g in members)
    combinations_by_group.extend(dict(tss_group=group,traits=';'.join(k),genes=n) for k,n in sorted(f.items()))
save('support_profiles',combinations_by_group)
def combo_counts(members):
    result=defaultdict(list)
    for p in pairs:
        if p['gene_symbol'] in members:
            result[tuple(sorted((p['trait_a'],p['trait_b'])))].append(int(p['shared_verified_minimum_variant']))
    return result
a6,other=map(combo_counts,[chr6,assigned-chr6])
common=sorted(a6.keys()&other.keys())
save('common_pairs',[dict(trait_a=k[0],trait_b=k[1],chr6_shared=sum(a6[k]),chr6_total=len(a6[k]),
                           other_shared=sum(other[k]),other_total=len(other[k])) for k in common])
assert (len(a6),len(other),len(common))==(23,24,8)
totals,=audited('mapping_totals')
affected={r['gene_symbol'] for r in audited('affected_genes')}
assert not affected.intersection(genes) and not affected.intersection(r['gene_symbol'] for r in design)
assert sum(int(r['extra_records']) for r in audited('duplicate_keys'))==int(totals['duplicates'])
assert sum(int(r['records']) for r in audited('mapping_chromosomes'))==int(totals['records'])

# Apply uniform presentation formatting and thematic tab colors across S1-S24 without altering cell values.
tab_colors = {
    **{f'S{i}': '6C7A86' for i in (1, 2, 3, 4)},
    **{f'S{i}': '366A93' for i in (5, 6, 7, 8, 17)},
    **{f'S{i}': '197B73' for i in (9, 10, 11, 12, 13, 14, 15, 16, 19, 21)},
    **{f'S{i}': 'BA5037' for i in (18, 20, 22)},
    **{f'S{i}': '63537C' for i in (23, 24)},
}
assert set(tab_colors) == set(wb.sheetnames)
header_font = Font(name='Arial', size=10, bold=True, color='18242D')
body_font = Font(name='Arial', size=9.5, color='18242D')
header_fill = PatternFill('solid', fgColor='F2F5F7')
header_border = Border(bottom=Side(style='thin', color='C5D0D8'))
header_align = Alignment(vertical='center')

for name in wb.sheetnames:
    sh = wb[name]
    sh.sheet_properties.tabColor = tab_colors[name]
    sh.freeze_panes = 'A2'
    sh.auto_filter.ref = sh.dimensions
    sh.row_dimensions[1].height = 21
    for col_idx, col in enumerate(sh.columns, 1):
        max_len = 0
        for row_idx, cell in enumerate(col, 1):
            if row_idx == 1:
                cell.font = header_font
                cell.fill = header_fill
                cell.border = header_border
                cell.alignment = header_align
            else:
                cell.font = body_font
            val = cell.value
            if val is not None:
                sval = f'{val:.1%}' if cell.number_format == '0.0%' and isinstance(val, (int, float)) else str(val)
                if len(sval) > max_len:
                    max_len = len(sval)
        sh.column_dimensions[get_column_letter(col_idx)].width = min(42, max(10, max_len + 3))

# Fix internal ZIP timestamps so workbook SHA-256 hashes remain deterministic across runs.
import re
buf=BytesIO()
wb.save(buf)
dest=Path('Additional file 2.xlsx')
with ZipFile(buf) as z, ZipFile(dest,'w',ZIP_DEFLATED) as target:
    for item in z.infolist():
        data=z.read(item)
        if item.filename=='docProps/core.xml':
            data=re.sub(rb'(<dcterms:modified[^>]*>).*?(</dcterms:modified>)',rb'\g<1>2026-12-14T00:00:00Z\2',data)
        item.date_time=(2026,12,14,0,0,0)
        target.writestr(item,data)
a,b=map(lambda p:xl.load_workbook(p,read_only=True),(src,dest))
assert b.sheetnames==[f'S{i}' for i in range(1,25)]
audit=[]
for n in a.sheetnames:
    x,y=list(a[n].values),list(b[n].values)
    assert len(x)==len(y) and all(len(r)==len(t) for r,t in zip(x,y))
    diffs={xl.utils.get_column_letter(j)+str(i):(v,w) for i,(r,t) in enumerate(zip(x,y),1)
           for j,(v,w) in enumerate(zip(r,t),1) if v!=w}
    assert diffs==(corrected if n=='S1' else {}),n
    audit.append(dict(sheet=n,rows=len(x),columns=len(x[0]),metadata_edits=len(diffs),analysis_cells_unchanged=True))
save('original_cells',audit)
print('S1-S18 identical except 10 S1 bibliography cells. S19-S24 row counts:', *[len(t) for t in (s19,s20,s21,s22,s23,s24)])

# Post hoc analyses use compact, aggregate inputs and leave the workbook unchanged.
import numpy as np

ref_stats=index(audited('reference_variants'),'key')
products={(r['key_a'],r['key_b']):int(r['sum_products']) for r in audited('reference_products')}
four_keys={g:sorted(set.union(*(verified[e] for e in by_gene[g].values()))) for g in four}
assert set(ref_stats)==set().union(*four_keys.values()) and len(ref_stats)==20
pair_genes=defaultdict(list)
for g,keys in four_keys.items():
    for p in combinations(keys,2):
        pair_genes[p].append(g)
assert products.keys()==pair_genes.keys() and len(products)==23
labels={r['variant_key']:r['display_id'] for r in s20}
ld={}
ld_pairs=[]
for (a,b),xy in sorted(products.items()):
    x,y=ref_stats[a],ref_stats[b]
    n=int(x['n'])
    assert n==int(y['n'])==503
    sx,sy=int(x['dosage_sum']),int(y['dosage_sum'])
    vx=n*int(x['sum_squares'])-sx**2
    vy=n*int(y['sum_squares'])-sy**2
    r2=(n*xy-sx*sy)**2/(vx*vy)
    ld[a,b]=r2
    gs=sorted(pair_genes[a,b])
    ld_pairs.append(dict(key_a=a,key_b=b,rsid_a=x['rsid'],rsid_b=y['rsid'],
                         fig2b_a=labels.get(a,''),fig2b_b=labels.get(b,''),n=n,r2=round(r2,9),
                         genes=len(gs),symbols=';'.join(gs)))
save('ld_pairs',ld_pairs)
ld_genes=[]
for g,keys in sorted(four_keys.items()):
    values=[ld[p] for p in combinations(keys,2)]
    pos=[int(k.split(':')[2]) for k in keys]
    ld_genes.append(dict(gene_symbol=g,fig2b=g in chosen,variants=len(keys),span_bp=max(pos)-min(pos),
                         pairs=len(values),max_r2=round(max(values),9) if values else '',
                         min_r2=round(min(values),9) if values else '',
                         any_ge_080=any(v>=.8 for v in values) if values else '',
                         all_ge_080=all(v>=.8 for v in values) if values else ''))
save('ld_genes',ld_genes)
assert (sum(v>=.8 for v in ld.values()),sum(v<.2 for v in ld.values()))==(6,8)
assert sum(r['any_ge_080'] for r in ld_genes if r['pairs'])==64

# Preserve each observed input set and verification status. Within a trait,
# variants with the same membership and status compete as a single group:
# the minimum of m independent Exp(1) priorities has distribution Exp(m).
def priority_reference():
    groups=defaultdict(list)
    for row in audited('priority_groups'):
        groups[row['trait']].append(row)
    rng=np.random.default_rng(3499)
    total=np.zeros(5000,dtype=int)
    summaries=[]
    for t,rows in sorted(groups.items()):
        ids=[e for e,r in events.items() if r['trait']==t and e not in floor]
        members={e:[] for e in ids}
        for j,row in enumerate(rows):
            for e in row['event_ids'].split(';'):
                members[e].append(j)
        sizes=np.array([int(row['variants']) for row in rows])
        valid=np.array([row['verified']=='True' for row in rows])
        draws=rng.exponential(size=(len(rows),len(total)))/sizes[:,None]
        winners=[]
        for e,ii in members.items():
            assert sizes[ii].sum()==events[e]['n_actual_variants']
            assert sizes[ii][valid[ii]].sum()==events[e]['n_allele_verified_variants']
            winners.append(np.array(ii)[draws[ii].argmin(axis=0)])
        ordered=np.sort(np.stack(winners,axis=1),axis=1)
        same=ordered[:,1:]==ordered[:,:-1]
        hits=np.pad(same,((0,0),(1,0)))|np.pad(same,((0,0),(0,1)))
        counts=(hits&valid[ordered]).sum(axis=1)
        total+=counts
        summaries.append((t,len(ids),sum(again[e] for e in ids),counts))
    summaries.append(('all',len(again),sum(again.values()),total))
    save('priority_draws',[dict(draw=i+1,shared_events=int(c)) for i,c in enumerate(total)])
    save('priority_summary',[dict(trait=t,events=n,observed_shared=o,observed_fraction=o/n,
          simulated_mean_fraction=float(c.mean()/n),q025=float(np.quantile(c,.025)/n),
          median=float(np.median(c)/n),q975=float(np.quantile(c,.975)/n),
          draws_le_observed=int((c<=o).sum()),draws=len(c)) for t,n,o,c in summaries])
    assert int(total.sum())==7105201 and (total<=1409).sum()==342
priority_reference()

# Nested shortlists require new cross-gene partners for every cutoff.
ranking=index(audited('rank_selection'),'gene_symbol')
def selected(ancestry,q,b):
    col=ancestry+'_fraction'
    return {g for g,r in ranking.items() if int(r['B'])>=b and r[col] and float(r[col])<=q}
common_ranks={g for g,r in ranking.items() if r['EUR_fraction'] and r['EAS_fraction']}
eur5,eas5=[selected(a,.05,4) for a in ('EUR','EAS')]
assert eur5==set(genes) and eur5<=common_ranks
assert (len(ranking),len(common_ranks),len(eas5),len(eas5&eur5))==(647,609,101,20)
save('rank_comparison',[dict(B_ge_4=len(ranking),EUR_evaluable=sum(bool(r['EUR_fraction']) for r in ranking.values()),
   both_evaluable=len(common_ranks),EUR_top5=len(eur5&common_ranks),EAS_top5=len(eas5&common_ranks),
   both_top5=len(eur5&eas5),neither_top5=len(common_ranks-eur5-eas5))])
sensitivity=[]
for q,b in [(.05,4),(.025,4),(.01,4),(.05,5),(.05,6)]:
    subset=selected('EUR',q,b)
    matches=reuse([e for e,r in events.items() if r['gene_symbol'] in subset])
    records=[r for r in s19 if r['gene_symbol'] in subset]
    sensitivity.append(dict(eur_limit=q,min_B=b,genes=len(subset),shared_events=sum(matches.values()),
        events=len(matches),fraction=sum(matches.values())/len(matches),
        any_shared_pair_genes=sum(r['shared_pairs']>0 for r in records),
        shared_pairs=sum(r['shared_pairs'] for r in records),pairs=sum(r['pairs'] for r in records)))
save('thresholds',sensitivity)
loo=[]
for group in ('chr6','other_assigned'):
    gs=regions[group]
    for block in sorted({blocks[g] for g in gs},key=block_order):
        keep=[g for g in gs if blocks[g]!=block]
        n=sum(shared[g]>0 for g in keep)
        loo.append(dict(tss_group=group,omitted_block=block,genes=len(keep),any_shared=n,fraction=n/len(keep)))
save('block_omissions',loo)
print('Verified 23 reference LD pairs, 5000 priority draws, 5 shortlist definitions and 22 block omissions.')
