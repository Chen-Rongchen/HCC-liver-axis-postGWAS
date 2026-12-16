"""Render the three main figures and Supplementary Figure S1 from derived records. Canvas coordinates are in millimetres."""
from pathlib import Path
import csv, os
from collections import Counter, defaultdict
os.environ['SOURCE_DATE_EPOCH']='1797206400'
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, patches as p, font_manager as fm
for f in (Path.home()/'.fonts').glob('Arial*.ttf'):
    fm.fontManager.addfont(str(f))
font='Arial' if any(f.name=='Arial' for f in fm.fontManager.ttflist) else 'DejaVu Sans'
mpl.rcParams.update({'font.family':font,'pdf.fonttype':42,'svg.fonttype':'path','svg.hashsalt':'hcc-r3','axes.unicode_minus':False})
base=Path('resubmission_derived')
dest=Path('Figures')
dest.mkdir(exist_ok=True)
def read(name):
    with next(base.glob(name+'*.tsv')).open() as f: return list(csv.DictReader(f,delimiter='\t'))
# Shared palette (blue, teal, vermilion, and neutrals); variants also use letter labels so colour is not the sole cue.
ink='#18242D'
sub='#475968'
grey='#B9C6CD'
faint='#E6EBEE'
blue='#366A93'
teal='#197B73'
red='#BA5037'
light='#D5DFE5'
palette=[red,blue,teal,'#63537C']
def start(h):
    global fig,ax,ht
    ht=h
    fig=plt.figure(figsize=(170/25.4,h/25.4))
    ax=fig.add_axes([0,0,1,1],xlim=(0,170),ylim=(h,0))
    ax.axis('off')
def end(n):
    fig.canvas.draw()
    for t in ax.texts:
        r=t.get_window_extent(fig.canvas.get_renderer())
        if r.x0<0 or r.y0<0 or r.x1>fig.bbox.width or r.y1>fig.bbox.height:
            raise ValueError((t.get_text(),r))
    for ext in ['png','svg','pdf']:
        fig.savefig(dest/f'Figure {n}.{ext}',dpi=600,facecolor='white')
    plt.close(fig)
def label(x,y,s,sz=8.6,align='center',c=ink,bold=False,italic=False):
    ax.text(x,y,s,size=sz,ha=align,va='center',color=c,weight='bold' if bold else 'normal',style='italic' if italic else 'normal',linespacing=1.22)
def line(x,y,x2,y2,c=sub,lw=.72):
    ax.plot([x,x2],[y,y2],lw=lw,c=c,solid_capstyle='butt',zorder=1)
def arrow(x,y,x2,y2,c=sub,lw=.72):
    ax.add_patch(p.FancyArrowPatch((x,y),(x2,y2),arrowstyle='-|>',mutation_scale=7.5,shrinkA=0,shrinkB=0,fc=c,ec=c,lw=lw))
def dot(x,y,r,c):
    ax.add_patch(p.Circle((x,y),r,fc=c,ec='none',zorder=2))
def variant(x,y,k):
    dot(x,y,2.35,palette[k-1])
    label(x,y,'v'+str(k),7.2,c='white',bold=True)
def gene(x,y,w,name,exons):
    line(x,y,x+w,y,ink,.8)
    for l,r in exons:
        ax.add_patch(p.Rectangle((x+l,y-1.18),r-l,2.36,fc=ink,lw=0))
    label(x+w/2,y-4.5,name,8.5,italic=True)

def panel(x,y,k):
    label(x,y,k,13,'left',bold=True)
def rect(x,y,w,h,c):
    ax.add_patch(p.Rectangle((x,y),w,h,lw=0,fc=c))
genes=read('S19_')
events=read('S21_')
models=read('FigS1_and_Table1')
eur,eas=[int(m['nominee_total'])+int(m['background_total']) for m in models if m['part']=='original']
n,retained=[int(m['n']) for m in models if m['ancestry']=='EUR']
assert (eur,eas,len(genes),len(events),n,retained)==(18253,18207,283,1465,1652,1259)
start(122)
# Panel a: compare variant identities across mapped cis-records and minimum-P records in one schematic.
panel(1,4,'a')
label(11,4,'Genomic position',9.2,'left')
arrow(38,4,95,4)
gene(19,15,16,'Gene X',[(0,2),(4,5),(8,11),(14,16)])
gene(43,15,21,'Reference gene',[(0,1.8),(5,8),(10,12),(17,21)])
gene(77,15,17,'Gene Y',[(0,3),(6,8),(10,11),(13,17)])
label(138,4,'Exclusion by gene name',9.2)
label(115,13,'Gene X',8.4,italic=True)
label(138,13,'Reference gene',8.4,italic=True)
line(126,13,150,13,red,1.25)
label(161,13,'Gene Y',8.4,italic=True)
sites=[21,27,33,40,49,57,63,70,79,86,93]
marks={49:1,70:2,79:3,93:4}
line(49,16.2,49,18.6,palette[0],.65)
line(49,23.1,49,46,palette[0],.8)
for x in sites:
    if x!=49: line(x,25,x,46,faint,.6)
    if x in marks: label(x,21,'v'+str(marks[x]),8.2,c=palette[marks[x]-1],bold=True)
label(1,23,'Mapped variants',8.2,'left')
label(124.5,23,'Minimum-P variant',8.7)
for j,x in enumerate([108,119,130,141]):
    label(x,29,'Trait '+str(j+1),7.5)
label(159,27,'Distinct\nvariants',8)
for i,(g,sites_in,ids) in enumerate([('Gene X',sites[:7],[1,1,1,1]),('Gene Y',sites[4:],[1,2,3,4])]):
    y=36+i*10
    label(1,y,g,8.5,'left',italic=True)
    line(sites_in[0],y,sites_in[-1],y,grey)
    for x in sites_in:
        if x in marks:variant(x,y,marks[x])
        else:dot(x,y,1.22,grey)
    arrow(96,y,102,y)
    for j,k in enumerate(ids):variant(108+j*11,y,k)
    label(159,y,len(set(ids)),9.4,bold=True)
# Panel b: input glyphs, support matrix, and rank bars are schematic; branch counts come from the derived tables.
panel(1,56,'b')
label(10,56,'Schematic inputs',8.4,'left',bold=True)
for x,title,colour in [(42,'Liver trait, top 5%',teal),(75,'HCC, top 5%',blue),(101,'Other ranks',light)]:
    rect(x,54.65,2.7,2.7,colour)
    label(x+4,56,title,8.4,'left')
def gwas_icon(x,y,colour):
    # Schematic glyphs only; no real genomic coordinates or P-value axes.
    for j in range(32):
        h=([2,3,6,2,4,7,12,9,6,4,3,2,3,4,2,3,3,6,4,3,3,2,4,8,5,4,2,6,4,3,3,1] if colour==teal else [3,5,3,2,1,4,5,3,7,9,7,2,3,2,4,6,4,2,3,1,3,4,6,12,7,5,2,2,3,6,3,1])[j]
        for k in range(h):
            dot(x+j*.78, y-(k+.5)*1.15-((j*7+k*3)%5)*.11,.32,colour if k>=6 else (sub if (j//4)%2 else '#A6B2BC'))
    line(x-1,y,x+25,y)
for j,(title,col) in enumerate([('11 liver-trait GWAS',teal),('HCC GWAS',blue)]):
    y=85+29*j
    label(20,y-18,title,8.8)
    gwas_icon(8,y,col)
    arrow(36,y-6,44,y-6)
label(66,65,'Support by trait',8.8)
ax.text(48.1,78,'Genes',rotation=90,size=8.2,va='center',ha='center')
for j,pattern in enumerate(['11110000000','11110000000','00001000100','00000000000']):
    y=71+3.8*j
    for i,flag in enumerate(pattern):
        rect(51.5+2.65*i,y,2.28,3.12,teal if flag=='1' else light)
    label(85,y+1.56,pattern.count('1'),8)
label(85,65,'B',8.8,italic=True)
label(66,96,'HCC gene ranks',8.8)
for j,ancestry in enumerate(('EUR','EAS')):
    y=101+6.4*j
    label(54,y+2,ancestry,8,'right')
    for k in range(20):
        rect(56+k*1.43,y,1.15,4,blue if k==0 else light)
line(90,78,93,78);line(88,106,93,106);line(93,78,93,106)
line(98,72,98,112)
for i,(title,criteria,info) in enumerate([
    ('HCC top 5% enrichment','B ≥ 1 vs. B = 0',f'{eur:,} EUR  /  {eas:,} EAS genes'),
    ('Minimum-P variant tracing',f"B ≥ 4 ({read('rank_comparison')[0]['B_ge_4']}) → EUR HCC top 5%",f'{len(genes)} genes  /  {len(events):,} events'),
    ('Adjusted HCC rank difference','B ≥ 4 vs. B = 1–3',f'{n:,} genes  /  {retained:,} after Rule A')]):
    y=72+20*i
    primary=i==1
    if primary:arrow(93,y,104,y,blue,1.55)
    else:arrow(98,y,104,y)
    label(106,y-5.1,title,10.2 if primary else 9,'left',blue if primary else ink,bold=primary)
    label(106,y,criteria,8.5,'left')
    label(106,y+5.1,info,8.5,'left')
end('1')

# Figure 2: gene-level summaries on the left, full 14-gene four-trait matrix on the right.
start(155)
panel(1,4,'a')
freq=Counter(int(r['distinct_verified_B4']) for r in genes if r['B']=='4')
label(36,5,'Four supporting traits (n = 94)',9)
def gene_axis(x,y,h,maximum,ticks):
    line(x,y,x,y-h,ink)
    for v in ticks:
        yy=y-v/maximum*h
        line(x-1.2,yy,x,yy,ink)
        label(x-2.3,yy,v,8,'right')
    ax.text(x-10.8,y-h/2,'Genes',fontsize=8.5,ha='center',va='center',rotation=90)
gene_axis(16,48,36,70,[0,20,40,60])
line(16,48,65,48,ink)
for i in range(1,5):
    x=23+11.8*(i-1)
    h=freq[i]/70*36
    rect(x-3.7,48-h,7.4,h,blue)
    label(x,48-h-2.7,freq[i],8.6)
    label(x,51.4,i,8.5)
label(40,57,'Distinct minimum-P variants',8.6)
panel(71,4,'b')
data=defaultdict(dict)
keys={}
for r in read('S20_'):
    data[r['gene_symbol']][r['trait']]=r
    keys[r['display_id']]=r['variant_key'].split(':')[1:]
cols=['CIRR','LIVER_FAT','NAFLD','ALT']
codecolour=dict(zip('ABCDEFGH',palette+['#935337','#374F63','#92CDC1','#F0C39F']))
def letter(x,y,k):
    dot(x,y,2.37,codecolour[k])
    label(x,y,k,7.6,c=ink if k in 'GH' else 'white',bold=True)
def check(x,y):
    ax.plot([x-1.4,x-.4,x+1.55],[y,y+1.2,y-1.35],color=teal,lw=1.3)
def cross(x,y):
    for i in [-1,1]:line(x-1.15,y-i*1.15,x+1.15,y+i*1.15,sub,1)
for j,s in enumerate(['CIRR','Liver fat','NAFLD','ALT']):
    label(101+11.7*j,39,s,8.1)
label(90,39,'Gene',8.1)
label(150,39,'Variants',8.1)
label(163,39,'Rule A',8.1)
for j,(g,row) in enumerate(data.items()):
    y=45+5.5*j
    r=row['ALT']
    label(93.3,y,g,8.2,'right',bold=r['highlight']=='True',italic=True)
    for k,t in enumerate(cols):letter(101+11.7*k,y,row[t]['display_id'])
    label(150,y,r['distinct_variants'],8.6)
    if r['retained_by_rule_A']=='True':check(163,y)
    else:cross(163,y)
cross(123,4);label(126,4,'Excluded',8.1,'left')
check(146,4);label(149,4,'Retained',8.1,'left')
label(78,4,'Variants (GRCh37)',8.7,'left')
for j,k in enumerate(sorted(keys)):
    x=80+46*(j//4);y=11+5.95*(j%4)
    letter(x,y,k)
    c,v,a,b=keys[k]
    label(x+3.8,y,f'{c}:{int(v):,}  {a}/{b}',8.1,'left')
panel(1,68,'c')
label(36,68,'Sharing across supporting traits by gene',8.6)
gene_share=read('Fig2_counts')[0]
a,b=int(gene_share['numerator']),int(gene_share['denominator'])
label(36,74.5,f'≥1 shared pair in {a}/{b} genes ({a/b:.1%})',8.6,bold=True)
# Plot one dot per gene; ordering reflects the three sharing categories only.
freq=Counter(r['sharing'] for r in genes)
i=0
for k,c in [('all',red),('some',blue),('none','#C3CCD3')]:
    for _ in range(freq[k]):
        dot(8+(i%24)*2.36,87+(i//24)*2.36,1.01,c)
        i+=1
assert i==283
for x,k,c in [(8,'all',red),(25,'some',blue),(49,'none','#C3CCD3')]:
    dot(x,81,1.45,c)
    label(x+2.7,81,f'{k.title()} ({freq[k]})',8.15,'left')
# Panel d: use two rows from the real matrix to contrast trait pairs vs. gene-trait events; denominators cover all 283 genes.
panel(1,126,'d')
for j,(title,r) in enumerate(zip(['Within genes (trait pairs)','Across genes (gene–trait events)'],read('Fig2_counts')[1:3])):
    x=8+83*j
    label(x,126,title,8.8,'left',bold=True)
    for row,g in enumerate(['IFI30','MPV17L2']):
        y=139+8*row
        label(x+13.8,y,g,8.1,'right',italic=True)
        for k,t in enumerate(cols):
            xx=x+18.4+10*k
            if row==0:label(xx,133,['CIRR','Liver fat','NAFLD','ALT'][k],7.15)
            key=data[g][t]['display_id']
            focus=(row==0 and k<=1) if not j else k==0
            if focus:letter(xx,y,key)
            else:dot(xx,y,1.05,grey)
    if not j:line(x+18.4,139,x+28.4,139,red,1.4)
    else:
        line(x+18.4,139,x+18.4,147,red,.85)
        ax.add_patch(p.Circle((x+18.4,139),3.07,fc='none',ec=ink,lw=.78,zorder=3))
    a,b=int(r['numerator']),int(r['denominator'])
    label(x+70,126,f'{a/b:.1%}',10.2,'right',bold=True)
    label(x+70,131.5,f'{a:,}/{b:,}',8.1,'right')
end('2')

# Figure 3: reference-gene-body overlap proportions and two post hoc regional examples.
s22=read('S22_')
start(183)
panel(1,4,'a')
label(34,5,'Reference gene overlap',9)
line(16,44,16,13,ink)
line(16,44,61,44,ink)
for tick in (0,25,50,75,100):
    y=44-tick*.31
    line(14.8,y,16,y,ink)
    label(14,y,tick,8,'right')
ax.text(4,28,'Overlap (%)',rotation=90,ha='center',va='center',size=8.5)
overlap={r['unit']:r for r in read('Fig3_overlap')}
for j,unit in enumerate(['genes','events']):
    r=overlap[unit]
    x=27+22*j
    a,b=int(r['count']),int(r['total'])
    h=31*a/b
    rect(x-6.8,44-h,13.6,h,red)
    label(x,41-h,f'{a/b:.1%}',8.7)
    label(x,50,['Genes','Events'][j]+f'\n{a}/{b:,}',8.5)
panel(68,4,'b')
label(119,4.5,'TM6SF2 E167K (rs58542926)    chr19:19,379,549 C/T',8.8)
def fraction(key,unit):
    r=overlap[key]
    a,b=int(r['count']),int(r['total'])
    return f'{a}/{b} {unit} ({a/b:.1%})'
label(119,10.5,fraction('rs58542926_in_overlapping_events','overlap events'),8.7,bold=True)
t19=['LIVER_FAT','ALT','BILI','ALP','CIRR','NAFLD']
profiles=defaultdict(set)
for r in s22:
    if r['region']=='rs58542926':profiles[r['gene_symbol']].add(r['trait'])
patterns=Counter(tuple(t in row for t in t19) for row in profiles.values())
assert sorted(patterns.values())==[1,1,48]
for i,s in enumerate(['Liver fat','ALT','Bilirubin','ALP','CIRR','NAFLD','Events']):
    label(91+i*12,24,s,8)
for j,(pat,n) in enumerate(sorted(patterns.items(),key=lambda z:sum(z[0]))):
    y=31+8.6*j
    name='48 genes' if n==48 else next(g for g,row in profiles.items() if tuple(t in row for t in t19)==pat)
    label(83,y,name,8.4,'right',italic=n==1)
    for i,flag in enumerate(pat):
        x=91+12*i
        if flag:dot(x,y,2.35,red)
        else:ax.add_patch(p.Circle((x,y),1.67,fc='white',ec='#939FA8',lw=.72))
    label(163,y,n*sum(pat),8.8)
for x,filled,s in [(90,True,'At minimum P'),(120,False,'Other minimum or no support')]:
    ax.add_patch(p.Circle((x,17),1.55,fc=red if filled else 'white',ec=red if filled else '#939FA8',lw=.72))
    label(x+3,17,s,8.3,'left')
# Panel c: physical GRCh37 scale on the left linked to evenly spaced rows on the right; leader lines align positions only.
panel(1,58.5,'c')
label(8,58.5,'GRCh37 chr6:25,684,587–26,791,233',9,'left')
label(8,65,fraction('chr6_in_retained_genes','Rule A retained genes'),8.7,'left',bold=True)
label(111,64,'Genes',8.3,'right')
for x,size in [(117,1),(130,10),(148,50)]:
    dot(x,64,3.2*(size/54)**.5,blue);label(x+4,64,size,8.2,'left')
label(14,72,'Mb',8.2)
label(46,72,'Position',8.2)
label(70,72,'Alleles',8.2)
for i,t in enumerate(['CIRR','Bilirubin','PSC','AIH']):
    label(96+i*21,72,t,8.4)
count=Counter((r['variant_key'],r['trait']) for r in s22 if r['region']=='chr6')
def yscale(v):return 78+67*(v-25684587)/(26791233-25684587)
line(16,78,16,145,ink,1.05)
for v in range(25700000,26800000,200000):
    yy=yscale(v)
    line(14.5,yy,16,yy,ink)
    label(13,yy,f'{v/1e6:.1f}',8,'right')
for j,k in enumerate(sorted(set(k for k,t in count))):
    _,_,v,a,b=k.split(':')
    y=78+j*67/9
    yy=yscale(int(v))
    line(16,yy,19,yy,blue,.6)
    line(19,yy,33,y,'#75889B',.58)
    line(33,y,35,y,'#75889B',.58)
    label(46,y,f'{int(v):,}',8.4)
    if v=='25685878': label(46,y+3.45,'rs71544650',7.5)
    label(70,y,a+'/'+b,8.4)
    line(87,y,167,y,faint,.48)
    for i,t in enumerate(['CIRR','BILI','PSC','AIH']):
        n=count[k,t]
        if n:
            x=94+i*21
            dot(x,y,3.2*(n/54)**.5,blue)
            label(x+4.1,y,n,8.3,'left')
panel(1,155,'d')
label(8,155,'Genes by minimum-P variant location',9,'left')
for x,col,key in [(87,blue,'Chr6'),(107,light,'Other chromosomes')]:
    rect(x,153.4,3.2,3.2,col)
    label(x+4.8,155,key,8.3,'left')
for i,r in enumerate(read('Fig3_composition')):
    y=165+10*i
    n,k,q=[int(r[field]) for field in ['genes','chr6_minimum','other']]
    assert n==k+q
    label(33,y,r['stage'],8.6,'right')
    w=90*k/n
    rect(37,y-3.15,w,6.3,blue)
    rect(37+w,y-3.15,90-w,6.3,light)
    label(37+w/2,y,k,8.5,c='white',bold=True)
    if q>1:
        label(37+(90+w)/2,y,q,8.5,bold=True)
    else:
        line(126.55,y,128.8,y,sub,.6)
        label(130.6,y,q,8.5)
    label(151,y,f'{k}/{n} ({k/n:.1%})',8.5,bold=True)
end('3')

# Supplementary Figure S1: Rule A retention proportions and ancestry-paired M2 regression intervals.
start(96)
panel(1,4,'a')
label(8,4,'Trait support',8.8,'left')
label(86,4,'Rule A retention (%)',8.8)
label(151,4,'Retained / total',8.4)
for i,(field,title) in enumerate([('high_n','≥4 traits'),('low_n','1–3 traits')]):
    a,b=[int(r[field]) for r in models[:2]]
    y=11.5+i*8.4
    label(8,y,title,8.7,'left')
    x=41+90*b/a
    line(41,y,x,y,teal,1.3)
    dot(x,y,1.6,teal)
    label(x+3,y,f'{b/a:.1%}',8.4,'left')
    label(151,y,f'{b:,}/{a:,}',8.5)
line(41,26,131,26,ink)
for j in range(5):
    x=41+j*22.5
    line(x,26,x,27.2,ink)
    label(x,30,25*j,8)
panel(1,41,'b')
label(8,41,'HCC ranks',8.8,'left')
rect(37,39.6,2.8,2.8,blue)
label(42,41,'Original',8.5,'left')
dot(63,41,1.6,teal)
label(67,41,'Rule A retained',8.5,'left')
label(147,41,'Estimate (95% CI)',8.5)
def scale(v):return 29+(v+1)*37
ax.plot([scale(0)]*2,[45,83],color=sub,linestyle=(0,(3,2)),lw=.72,zorder=0)
line(29,83,121.5,83,ink)
for x in [-1,-.5,0,.5,1,1.5]:
    line(scale(x),83,scale(x),84.2,ink)
    label(scale(x),87.4,f'{x:g}'.replace('-','−'),8.2)
for i,r in enumerate(models):
    y=50+(i//2)*19+(i%2)*8
    colour=[blue,teal][i%2]
    if not i%2:label(8,y+4,r['ancestry'],8.7,'left',bold=True)
    e,l,h=[float(r[k]) for k in ('estimate','ci_low','ci_high')]
    line(scale(l),y,scale(h),y,colour,1.22)
    for v in (l,h):line(scale(v),y-1.1,scale(v),y+1.1,colour,.85)
    if i%2:dot(scale(e),y,1.64,colour)
    else:rect(scale(e)-1.39,y-1.39,2.78,2.78,colour)
    label(147,y,f'{e:.3f} ({l:.3f}, {h:.3f})'.replace('-','−'),8.35)
label(75,92,'Adjusted difference in inverse-normal rank scores (≥4 vs. 1–3 traits)',8.6)
end('S1')
