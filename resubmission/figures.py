"""Draw the three main figures and Figure S1 from the audit tables. Positions are in millimetres."""
from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations
import argparse
import csv
import os

os.environ['SOURCE_DATE_EPOCH'] = '1797206400'
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, patches as patch, font_manager as fm

source=Path(__file__).resolve().parent
out=source/'Figures'
out.mkdir(exist_ok=True)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--fallback-font', action='store_true', help='Use DejaVu Sans even if Arial is available.')
args = parser.parse_args()
for f in (Path.home()/'.fonts').glob('Arial*.ttf'):
    fm.fontManager.addfont(str(f))
use_arial = not args.fallback_font and any(f.name == 'Arial' for f in fm.fontManager.ttflist)
font = 'Arial' if use_arial else 'DejaVu Sans'
mpl.rcParams.update({'font.family':font,'pdf.fonttype':42,'svg.fonttype':'path','svg.hashsalt':'hcc-preview1','axes.unicode_minus':False})
mm=25.4
pt=mm/72
ink='#162936'
sub='#445B6B'
guide='#B2C4CE'
pale='#DFE7EB'
blue='#31678F'
teal='#117B72'
red='#BC4A31'
light='#D3DFE6'
purple='#695281'
colours=dict(zip('ABCDEFGH',[red,blue,teal,purple,'#945530','#394D61','#8CCDBD','#F2C090']))
alt=['CIRR','Liver fat','NAFLD','ALT']
traits=['CIRR','LIVER_FAT','NAFLD','ALT']
def read(key):
    with next((source/'resubmission_derived').glob(key+'*.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
genes=read('S19_')
events=read('S21_')
models=read('FigS1_and_Table1')
eur,eas=[int(r['nominee_total'])+int(r['background_total']) for r in models if r['part']=='original']
n,retained=[int(r['n']) for r in models if r['ancestry']=='EUR']
n4=int(read('rank_comparison')[0]['B_ge_4'])
nref=len(list(csv.DictReader((source/'audit/reference_bodies.tsv').read_text().splitlines(),delimiter='\t')))
assert (nref,eur,eas,n4,len(genes),len(events),n,retained)==(56,18253,18207,647,283,1465,1652,1259)
def start(height):
    global fig,ax,h
    h=height
    fig=plt.figure(figsize=(170/mm,h/mm),dpi=180,facecolor='white')
    ax=fig.add_axes([0,0,1,1],xlim=(0,170),ylim=(h,0))
    ax.axis('off')
def text(x,y,t,size=8.5,align='center',c=ink,b=False,i=False,angle=0):
    return ax.text(x,y,t,fontsize=size,va='center',ha=align,rotation=angle,
                   weight='bold' if b else 'normal',style='italic' if i else 'normal',
                   linespacing=1.15,color=c,zorder=5)
def line(x,y,x2,y2,c=guide,lw=.6,z=1):
    ax.plot([x,x2],[y,y2],lw=lw,c=c,solid_capstyle='butt',zorder=z)
def box(x,y,w,h,c,z=1):
    ax.add_patch(patch.Rectangle((x,y),w,h,fc=c,ec='none',zorder=z))
def dot(x,y,r,c,edge='none',lw=.65):
    ax.add_patch(patch.Circle((x,y),r,fc=c,ec=edge,lw=lw,zorder=3))
def arrow(x,y,x2,y2,c=sub,lw=.75):
    ax.add_patch(patch.FancyArrowPatch((x,y),(x2,y2),arrowstyle='-|>',mutation_scale=7,
                 shrinkA=0,shrinkB=0,fc=c,ec=c,lw=lw,zorder=2))
# Panel letters and titles share a baseline. Legends sit above the data.
def panel(x,y,t):
    text(x,y-.6,t,14,'left',b=True)
def title(x,y,t):
    text(x,y,t,8.8,'left')
def tick_axis(x,base,height,upper,ticks,axis):
    line(x,base,x,base-height,ink,.8)
    for v in ticks:
        y=base-v/upper*height
        line(x-1.15,y,x,y,ink,.65)
        text(x-2.2,y,v,8.2,'right')
    text(x-11.4,base-height/2,axis,9.2,angle=90)
def marker(x,y,k):
    dot(x,y,2.27,colours[k])
    text(x,y,k,8.1,c=ink if k in 'GH' else 'white',b=True)
def variant(x,y,k):
    dot(x,y,2.55,[red,blue,teal,purple][k-1])
    text(x,y,'v'+str(k),8.0,c='white',b=True)
def square_key(x,y,col,t):
    box(x,y-1.35,2.7,2.7,col)
    text(x+4,y,t,8.2,'left')
def gene(x,y,w,exons):
    line(x,y,x+w,y,ink,.85)
    for start,width in exons:
        box(x+start,y-1.15,width,2.3,ink)
def gwas(x,y,colour):
    # These points illustrate ranks, not individual loci.
    heights=([2,3,4,2,6,9,12,7,5,4,2,3,2,1,3,4,5,3,4,2,3,5,7,4,3,4,2,3,2] if colour==teal else
             [3,4,3,1,2,3,5,7,5,3,1,2,4,3,2,3,3,5,4,3,6,8,12,7,4,2,4,2,1])
    for j,height in enumerate(heights):
        for k in range(height):
            dot(x+j*.765,y-(k+.5)*.98-((j*7+k*3)%5)*.10,.295,colour if k>=5 else (sub if (j//4)%2 else '#9EAFB9'))
    line(x-.9,y,x+22.3,y,sub,.58)

def percent_axis(x,base,w,percent=False):
    line(x,base,x+w,base,ink,.7)
    for value in range(0,101,25):
        tick=x+w*value/100
        line(tick,base,tick,base+1.35,ink,.6)
        text(tick,base+4.2,str(value)+('%' if percent else ''),8.1)

def figure1():
    dy=6
    start(119+dy)
    # Keep v1 in both input sets after removing the reference gene by name.
    panel(2.8,5.5,'a')
    title(9.2,5.5,'Before exclusion')
    title(90,5.5,'After exclusion by gene name')
    for x,name in [(24,'Gene X'),(48,'Reference gene'),(74,'Gene Y')]:
        text(x,13,name,8.5)
    gene(16,18,16,[(0,2),(4.2,1.3),(8.2,3),(13.6,2.4)])
    gene(37.5,18,21,[(0,2),(5,2.7),(9,3),(17,4)])
    gene(65.5,18,17,[(0,3),(6,2),(10,1.3),(14,3)])
    text(3,25,'Mapped variants',8.2,'left')
    site=[19.5,25,30.5,36,41.5,48,53.5,59,65.5,73,80.5]
    marks={48:1,65.5:2,73:3,80.5:4}
    box(44.8,19.4,6.4,29.2,'#FCF0EB',0)
    line(48,19.15,48,22.5,red,.75)
    for x,k in marks.items():
        text(x,25,'v'+str(k),8.4,c=[red,blue,teal,purple][k-1],b=True)
        line(x,27.7,x,45,red if k==1 else pale,.72)
    text(129,16,'Minimum-P variant',8.5)
    xx=[111.6,123,134.4,145.8]
    for j,x in enumerate(xx,1):
        text(x,25,'Trait '+str(j),8.1)
    text(96,25,'Gene',8.2)
    text(160.4,23,'Distinct\nvariants',8.2)
    for j,(name,sites,ks) in enumerate([('Gene X',site[:8],[1,1,1,1]),('Gene Y',site[5:],[1,2,3,4])]):
        y=34.5+10.5*j
        text(3,y,name,8.5,'left')
        line(sites[0],y,sites[-1],y,guide,.9)
        for x in sites:
            if x in marks:variant(x,y,marks[x])
            else:dot(x,y,1.14,guide)
        text(96,y,name,8.5)
        for x,k in zip(xx,ks):variant(x,y,k)
        text(160.4,y,len(set(ks)),8.5)

    panel(2.8,56.5,'b')
    title(9.2,56.5,'Gene selection')
    key_y=63.2
    key_x=(9.2,40.5,65.5)
    square_key(key_x[0],key_y,teal,'Liver trait top 5%')
    square_key(key_x[1],key_y,blue,'HCC top 5%')
    square_key(key_x[2],key_y,light,'Other ranks')
    # DejaVu Sans needs extra space at the two outer edges of panel b.
    text(15 if use_arial else 15.8,66+dy,'11 liver-trait GWAS',8.1)
    text(47.2,66+dy,'Trait support',8.2)
    text(73.5,66+dy,'Trait count (B)',8.2)
    gwas(4.5,86.8+dy,teal)
    arrow(28.2,79.5+dy,32.2,79.5+dy)
    for j,pattern in enumerate(['11110000000','11110000000','00001000100','00000000000']):
        y=72+dy+j*5.05
        for k,flag in enumerate(pattern):
            box(34+k*2.43,y-1.78,2.08,3.56,teal if flag=='1' else light)
        text(73.5,y,pattern.count('1'),8.5)
    text(15,95+dy,'HCC GWAS',8.2)
    gwas(4.5,112.8+dy,blue)
    text(56.6,95+dy,'HCC gene ranks',8.2)
    arrow(28.2,106.8+dy,32.2,106.8+dy)
    for j,name in enumerate(['EUR','EAS']):
        y=103.3+dy+7*j
        text(42,y,name,8.2,'right')
        for k in range(20):
            box(44+k*1.71,y-1.9,1.39,3.8,blue if k==0 else light)
    # The samples overlap. Only the central branch applies the EUR HCC cutoff to the 647 genes.
    for x,y in [(77.5,79.5+dy),(79.3,106.8+dy)]:
        line(x,y,83,y,sub,.65)
    line(83,79.5+dy,83,106.8+dy,sub,.65)
    line(83,90.5+dy,89,90.5+dy,sub,.65)
    line(89,70.7+dy,89,109.7+dy,sub,.65)
    dot(83,90.5+dy,.68,sub)
    dot(89,90.5+dy,.68,sub)
    for j,(y,header,desc) in enumerate([
        (70.7+dy,'HCC top 5% enrichment (B ≥ 1 vs. B = 0)',f'{eur:,} EUR genes, {eas:,} EAS genes'),
        (90.5+dy,'Primary variant analysis (B ≥ 4, EUR HCC top 5%)',f'{len(genes)} of {n4} genes, {len(events):,} gene–trait events'),
        (109.7+dy,'Secondary regression (B ≥ 4 vs. B = 1–3)',f'{n:,} genes, {retained:,} after positional exclusion')]):
        arrow(89,y,95,y,blue if j==1 else sub,1.0 if j==1 else .65)
        text(97.1,y-2.75,header,8.4 if use_arial else 7.9,'left')
        text(97.1,y+2.75,desc,8.3,'left')


def figure2():
    start(149)
    panel(2.6,5.5,'a')
    freq=Counter(int(r['distinct_verified_B4']) for r in genes if r['B']=='4')
    total=sum(freq.values())
    assert total==94 and total-freq[1]==90
    title(9.2,5.5,f'Four supporting traits (n = {total})')
    tick_axis(15.8,40.4,28.5,70,range(0,71,10),'Genes')
    line(15.8,40.4,64.2,40.4,ink,.7)
    for k in range(1,5):
        x=22.1+11.7*(k-1)
        hh=freq[k]/70*28.5
        box(x-3.65,40.4-hh,7.3,hh,blue)
        text(x,37.9-hh,freq[k],8.25)
        text(x,44.3,k,8.2)
    text(39.7,50,'Distinct minimum-P variants',8.6)
    panel(70,5.5,'b')
    title(76.6,5.5,'Same four traits (n = 14)')
    data=defaultdict(dict)
    for r in read('S20_'):
        data[r['gene_symbol']][r['trait']]=r
    assert len(data)==14 and all(set(row)==set(traits) for row in data.values())
    # Keep the identifiers and within-chromosome order from Table S20.
    groups=defaultdict(list)
    for name,row in data.items():
        chrom,={r['variant_key'].split(':')[1] for r in row.values()}
        groups[chrom].append(name)
    assert [len(groups[c]) for c in ['19','1']]==[4,10]
    # Plot each gene separately with its Rule A status.
    # Allow extra space between the longer trait labels in the wider fallback font.
    xs = [102.5, 113.7, 124.9, 136.1] if use_arial else [102.5, 113.0, 125.6, 136.1]
    for x,t in zip(xs,alt):text(x,13.2,t,8.15)
    text(88,13.2,'Gene',8.2)
    text(148.8,13.2,'Distinct\nvariants',8.1)
    text(162.1,13.2,'Rule A',8.15)
    y=20.1
    kept=[]
    for c in ['19','1']:
        names=groups[c]
        text(71.9,y+(len(names)-1)*2.82,'chr'+c,8.5,angle=90)
        y1,y2=y-2.2,y+5.64*(len(names)-1)+2.2
        line(75.8,y1,75.8,y2,sub,.55)
        for end in (y1,y2):line(75.8,end,77.1,end,sub,.55)
        for name in names:
            row=data[name]
            r=row['ALT']
            keep=r['retained_by_rule_A']=='True'
            text(96,y,name,8.35,'right',i=True)
            for x,t in zip(xs,traits):marker(x,y,row[t]['display_id'])
            text(148.8,y,r['distinct_variants'],8.5)
            if keep:
                kept.append(name)
                ax.plot([160.4,161.55,164],[y,y+1.35,y-1.45],color=teal,lw=1.55,solid_capstyle='round')
            else:
                for sign in (-1,1):
                    line(160.9,y-1.2*sign,163.3,y+1.2*sign,red,1.15)
            y+=5.64
        y+=2.25
    assert kept==['DUSP10']
    assert Counter(''.join(row[t]['display_id'] for t in traits) for row in data.values())=={'AAAA':1,'ABAA':2,'CDEF':1,'GGHG':10}
    panel(2.6,59,'c')
    title(9.2,59,'Sharing across traits (n = 283)')
    counts=read('Fig2_counts')
    freqs=Counter(r['sharing'] for r in genes)
    i=0
    for x,k,c in [(6,'all',red),(23,'some',blue),(46,'none','#BCCBD4')]:
        dot(x,66,1.32,c)
        text(x+2.65,66,f'{k.title()} ({freqs[k]})',8.15,'left')
        for _ in range(freqs[k]):
            dot(5.8+(i%24)*2.47,72.2+(i//24)*2.32,1.00,c)
            i+=1
    assert i==283 and freqs['all']+freqs['some']==int(counts[0]['numerator'])==184

    # Each row has its own unit and denominator.
    panel(2.6,108,'d')
    text(31,108,'CIRR',8.15)
    text(44.5,108,'Liver fat',8.15)
    text(106.5,108,'Sharing (%)',8.5)
    text(155,108,'Shared / total',8.35)
    for side,(heading,unit,r) in enumerate(zip(['Within genes','Across genes'],['trait pairs','gene–trait events'],counts[1:3])):
        y=118.6+14.7*side
        a,b=int(r['numerator']),int(r['denominator'])
        text(76,y,heading+'\n('+unit+')',8.15,'right')
        for j,g in enumerate(['IFI30','MPV17L2']):
            cy=y-3.03+j*6.06
            text(23.8,cy,g,8.15,'right',i=True)
            for k,x in enumerate([31,44.5]):
                if (not side and j==0) or (side and k==0):
                    dot(x,cy,1.99,red)
                    text(x,cy,data[g][traits[k]]['display_id'],7.75,c='white',b=True)
                else:dot(x,cy,1.07,guide)
        if not side:line(31,y-3.03,44.5,y-3.03,red,1.1)
        else:
            line(31,y-3.03,31,y+3.03,red,1.1)
            dot(31,y-3.03,2.72,'none',ink,.67)
        xx=81+51*a/b
        line(81,y,xx,y,teal,1.05)
        dot(xx,y,1.54,teal)
        text(xx+2.9,y,f'{a/b:.1%}',8.15,'left')
        text(155,y,f'{a:,}/{b:,}',8.25)
    percent_axis(81,140.9,51)


def figure3():
    dc=6.5
    dd=12
    start(168+dd)
    overlap={r['unit']:r for r in read('Fig3_overlap')}
    region=read('S22_')
    panel(2.6,5.5,'a')
    title(9.2,5.5,'Overlap after name exclusion')
    tick_axis(15.8,39.5,26.5,100,range(0,101,25),'Overlap (%)')
    line(15.8,39.5,59.8,39.5,ink,.7)
    for j,key in enumerate(['genes','events']):
        x=26.8+22*j
        r=overlap[key]
        a,b=int(r['count']),int(r['total'])
        height=26.5*a/b
        box(x-6.3,39.5-height,12.6,height,red)
        text(x,36.7-height,f'{a/b:.1%}',8.3)
        text(x,44,('Genes','Events')[j],8.5)
        text(x,49.2,f'{a}/{b:,}',8.3)
    panel(65.5,5.5,'b')
    text(72.1,5.5,'TM6SF2',8.8,'left',i=True)
    text(85.6,5.5,'E167K (rs58542926)',8.8,'left')
    # Align the left edge of the first marker with the title.
    first=72.1+1.45
    for x,yes,name in [(first,True,'At minimum P'),(first+30.2,False,'Other or none')]:
        dot(x,13.7,1.45,red if yes else 'white',red if yes else '#8396A4')
        text(x+3,13.7,name,8.2,'left')
    t19=['LIVER_FAT','ALT','BILI','ALP','CIRR','NAFLD']
    profiles=defaultdict(set)
    for row in region:
        if row['region']=='rs58542926':profiles[row['gene_symbol']].add(row['trait'])
    patterns=Counter(tuple(t in row for t in t19) for row in profiles.values())
    assert sorted(patterns.values())==[1,1,48]
    assert sum(sum(k)*v for k,v in patterns.items())==154
    for i,t in enumerate(['Liver fat','ALT','Bilirubin','ALP','CIRR','NAFLD','Events']):
        text(88+12.3*i,21.5,t,8.05)
    for j,(pattern,cnt) in enumerate(sorted(patterns.items(),key=lambda z:sum(z[0]))):
        y=30+8.8*j
        name=f'{cnt} genes' if cnt>1 else next(g for g,row in profiles.items() if tuple(t in row for t in t19)==pattern)
        text(81,y,name,8.35,'right',i=cnt==1)
        for i,flag in enumerate(pattern):
            if flag:dot(88+12.3*i,y,2.3,red)
            else:dot(88+12.3*i,y,1.65,'white','#879AA6')
        text(161.8,y,cnt*sum(pattern),8.4)
    panel(2.6,58.5,'c')
    title(9.2,58.5,'Chr6 interval after Rule A')
    key_y=65.7
    text(9.2,key_y,'Genes',8.4,'left')
    sizes=[(23.7,1,2.1),(36.3,10,3.1),(53,50,4.5)]
    for x,k,space in sizes:
        dot(x,key_y,3.11*(k/54)**.5,blue)
        text(x+space,key_y,k,8.2,'left')
    text(14,67+dc,'Mb',8.3)
    text(46.8,67+dc,'Position',8.3)
    text(70.5,67+dc,'Alleles',8.3)
    for j,t in enumerate(['CIRR','Bilirubin','PSC','AIH']):
        text(95.3+j*21,67+dc,t,8.35)
    # Connect the physical scale to evenly spaced rows.
    counts=Counter((row['variant_key'],row['trait']) for row in region if row['region']=='chr6')
    keys=sorted({k for k,t in counts},key=lambda k:int(k.split(':')[2]))
    assert len(keys)==10 and sum(counts.values())==194
    top=73.7+dc
    bottom=125.2+dc
    def scale(v):return top+(bottom-top)*(v-25684587)/(26791233-25684587)
    line(16,top,16,bottom,ink,1.05)
    for v in range(25700000,26800000,200000):
        yy=scale(v)
        line(14.5,yy,16,yy,ink)
        text(13,yy,f'{v/1e6:.1f}',8.1,'right')
    for j,key in enumerate(keys):
        _,_,v,a,b=key.split(':')
        y=top+j*(bottom-top)/(len(keys)-1)
        yy=scale(int(v))
        line(16,yy,19,yy,blue,.62)
        line(19,yy,33,y,'#718CA0',.56)
        line(33,y,35,y,'#718CA0',.56)
        text(46.8,y,f'{int(v):,}',8.4)
        text(70.5,y,a+'/'+b,8.35)
        for i,t in enumerate(['CIRR','BILI','PSC','AIH']):
            n=counts[key,t]
            if n:
                x=93.3+i*21
                dot(x,y,3.11*(n/54)**.5,blue)
                text(x+4.1,y,n,8.3,'left')
    panel(2.6,134.5+dc,'d')
    title(9.2,134.5+dc,'Whole-gene exclusion (Rule A)')
    key_y=147.6
    square_key(9.2,key_y,blue,'Chr6 minimum')
    square_key(40,key_y,light,'No chr6 minimum')
    for i,r in enumerate(read('Fig3_composition')):
        y=143.7+dd+9.2*i
        total,k,q=[int(r[f]) for f in ['genes','chr6_minimum','other']]
        assert total==k+q
        text(31,y,r['stage'],8.4,'right')
        w=91*k/total
        box(35,y-2.7,w,5.4,blue)
        box(35+w,y-2.7,91-w,5.4,light)
        text(35+w/2,y,k,8.35,c='white')
        if q>1:
            text(35+(91+w)/2,y,q,8.35)
        else:
            line(125.6,y,128.2,y,sub,.58,3)
            text(129.9,y,q,8.25)
        text(165.8,y,f'{k/total:.1%} ({k}/{total})',8.35,'right')
    percent_axis(35,159.5+dd,91,True)


def check_layout(idx):
    # Measure rendered labels in data coordinates to check spacing.
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    bounds=[(t.get_text(),t.get_window_extent(renderer).transformed(ax.transData.inverted())) for t in ax.texts]
    margin=min(min(r.xmin,170-r.xmax,r.ymin,h-r.ymax) for s,r in bounds)
    for (a,r),(b,s) in combinations(bounds,2):
        if min(r.xmax,s.xmax)>max(r.xmin,s.xmin) and min(r.ymax,s.ymax)>max(r.ymin,s.ymin):
            raise ValueError((idx,'overlapping text',a,b))
    print(f'Figure {idx}: 170 x {h} mm, {len(bounds)} labels, minimum margin {margin/pt:.2f} pt')
    assert margin>1.7

# Keep the supplemental plot at its original size, style and SVG identifier seed.
def figure_s1():
    ink='#18242D'
    sub='#475968'
    blue='#366A93'
    teal='#197B73'
    fig = plt.figure(figsize=(170 / mm, 96 / mm))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 170), ylim=(96, 0))
    ax.axis('off')
    def end(n):
        fig.canvas.draw()
        for t in ax.texts:
            r=t.get_window_extent(fig.canvas.get_renderer())
            if r.x0<0 or r.y0<0 or r.x1>fig.bbox.width or r.y1>fig.bbox.height:
                raise ValueError((t.get_text(),r))
        for ext in ['png','svg','pdf']:
            fig.savefig(out/f'Figure {n}.{ext}',dpi=600,facecolor='white')
        plt.close(fig)
    def label(x,y,s,sz=8.6,align='center',c=ink,bold=False,italic=False):
        ax.text(x,y,s,size=sz,ha=align,va='center',color=c,weight='bold' if bold else 'normal',style='italic' if italic else 'normal',linespacing=1.22)
    def line(x,y,x2,y2,c=sub,lw=.72):
        ax.plot([x,x2],[y,y2],lw=lw,c=c,solid_capstyle='butt',zorder=1)
    def dot(x,y,r,c):
        ax.add_patch(patch.Circle((x,y),r,fc=c,ec='none',zorder=2))
    def panel(x,y,k):
        label(x,y,k,13,'left',bold=True)
    def rect(x,y,w,h,c):
        ax.add_patch(patch.Rectangle((x,y),w,h,lw=0,fc=c))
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


if __name__ == '__main__':
    print(f'Figure font: {font}')
    for idx, draw in enumerate((figure1, figure2, figure3), 1):
        draw()
        check_layout(idx)
        for ext in ('pdf', 'svg', 'png'):
            fig.savefig(out / f'Figure {idx}.{ext}', dpi=600, facecolor='white')
        plt.close(fig)
    with mpl.rc_context({'svg.hashsalt': 'hcc-r3'}):
        figure_s1()
