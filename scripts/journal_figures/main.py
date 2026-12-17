"""Draw main figures 1–3 at 183 mm. Each SVG unit is 1 pt."""
from html import escape
from pathlib import Path
import json, math
here=Path(__file__).resolve().parent
D=json.loads((here/'data.json').read_text())
P=json.loads((here/'paths.json').read_text())
W=518.74
K='#151515'; M='#424950'; T='#007C78'; B='#3168B0'; Pm='#A0578D'; O='#CC6419'; G='#95ABBC'; L='#D1DAE0'; white='#ffffff'
colors=[T,M,B,Pm]
out=[]
def begin(h,title):
    out.clear()
    out.extend([f'<svg xmlns="http://www.w3.org/2000/svg" width="183mm" height="{h*25.4/72:.4f}mm" viewBox="0 0 {W} {h}"><title>{escape(title)}</title>'])
    rect(0,0,W,h,white)
def end(n):
    out.append('</svg>')
    (here/f'Figure_{n}.svg').write_text('\n'.join(out))
def text(x,y,s,a='start',sz=6.5,b=False,ital=False,c=K,rot=0):
    tf=f' transform="rotate({rot} {x} {y})"' if rot else ''
    out.append(f'<text x="{x}" y="{y}" font-size="{sz}" font-weight="{700 if b else 400}" font-family="Liberation Sans" font-style="{"italic" if ital else "normal"}" fill="{c}" text-anchor="{a}"{tf}>{escape(str(s))}</text>')
def mid(x,y,s,**kw):text(x,y,s,'middle',**kw)
def right(x,y,s,**kw):text(x,y,s,'end',**kw)
def panel(x,y,s):text(x,y,s,sz=8,b=True)
def line(x,y,u,v,c=K,w=.5,dash='none'):
    out.append(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{dash}"/>')
def path(d,c=K,w=.6,fill='none',dash='none'):
    out.append(f'<path d="{d}" fill="{fill}" stroke="{c}" stroke-width="{w}" stroke-linejoin="round" stroke-dasharray="{dash}"/>')
def rect(x,y,w,h,c,border='none',lw=.5):
    out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}" stroke="{border}" stroke-width="{lw}"/>')
def circ(x,y,r,c,border='none',lw=.5):
    out.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}" stroke="{border}" stroke-width="{lw}"/>')
def marker(x,y,i,r=2.15,hollow=False):
    z=colors[i];f=white if hollow else z
    if i==0:circ(x,y,r,f,z,.6)
    elif i==1:rect(x-r*.89,y-r*.89,1.78*r,1.78*r,f,z,.6)
    elif i==2:path(f'M{x} {y-r*1.25}l{r*1.15} {2.12*r}h{-2.3*r}Z',z,.6,f)
    else:path(f'M{x} {y-r*1.28}l{r*1.23} {1.28*r}l{-r*1.23} {1.28*r}l{-1.23*r} {-1.28*r}Z',z,.6,f)
def arrow(x,y,u,c=K):
    line(x,y,u-3,y,c,.65)
    path(f'M{u} {y}l-3.3 -1.5v3Z',c,.4,c)
def axis(x1,x2,y,ticks,title,fmt=str,title_dy=21):
    line(x1,y,x2,y)
    for x,s in ticks:
        line(x,y,x,y+2.6)
        mid(x,y+10,fmt(s),sz=6)
    if title:mid((x1+x2)/2,y+title_dy,title)
def first():
    begin(322,'Alignment in haplotype coordinates and projection onto GRCh38')
    panel(2,9,'a')
    for j,(title,desc) in enumerate([('Chromosome routing','Minimizer votes'),('Exact matching','Graph anchors'),('Chaining and voting','Selected haplotype'),('Alignment and projection','GRCh38 alignment')]):
        x=67+129*j
        mid(x,10,title,b=True)
        mid(x,75,desc)
        if j<3:arrow(x+52,41,x+75,M)
    # Read minimizers and candidate chromosomes
    line(21,24,113,24,K,1)
    for x in [25,41,62,74,101]:
        rect(x-2.5,21.4,5,5.2,T)
        line(x,28,67,51,T,.45)
    for x,n in [(33,'1'),(67,'20'),(101,'X')]:
        rect(x-13,53,26,4,T if n=='20' else G)
        mid(x,65,n,sz=5.7)
    for j in [0,1]:
        u=151+129*j
        for k in range(4):
            y=24+11*k
            line(u,y,u+90,y,T if j and k==1 else G,.8 if k==1 else .5)
            for x,w in [[(6,13),(40,9),(78,8)],[(1,8),(13,10),(35,16),(57,12),(78,8)],[(4,8),(23,10),(64,14)],[(5,5),(46,9),(71,9)]][k]:
                rect(u+x,y-1.7,w,3.4,G if j and k!=1 else T)
    path('M410 34H432Q437 34 437 29V24Q437 20 442 20H467Q472 20 472 24V29Q472 34 477 34H500',T,1)
    for x in [410,416,422,428,434,476,482,488,494,500]:line(x,36,x,49,G,.5)
    line(410,51,500,51,K,1)
    line(455,45,455,57,O,1);mid(455,41,'Insertion',c=K,sz=6)
    # Schematic of preprocessing stages
    panel(2,96,'b')
    for x,label in [(21,'Workflow'),(119,'Once per reference'),(267,'For each sample'),(407,'For each read')]:text(x,96,label,b=True)
    for j,(a,b,c,d) in enumerate([('minimap2','Linear index','—','Align to GRCh38'),('Giraffe, direct','Graph indexes','—','Align to full graph'),('Giraffe, sampled','Graph and sampling indexes','Select and index subgraph','Align to sampled graph'),('TagAlign','Move-TAG index and router','—','Select and extend walks')]):
        y=113+15*j
        text(21,y,a)
        text(119,y,b)
        arrow(230,y-2,254,M)
        if c=='—':mid(305,y,c)
        else:text(267,y,c)
        arrow(370,y-2,394,M)
        text(407,y,d)
    panel(2,182,'c');panel(267,182,'d')
    rect(43,177,6,5,T);text(53,182,'Move-TAG rows')
    rect(119,177,6,5,G);text(129,182,'Walk tables and other data')
    mid(12,242,'Haplotypes',rot=-90)
    # The search-table components are rounded to two decimals in the manuscript.
    for k,(count,rows) in enumerate([(1,.62),(90,.85),(458,1.28)]):
        y=207+34*k;size=P['indexes'][f'tagalign_h{count}']
        right(37,y+2.1,count)
        rect(42,y-6.4,rows*22,12.8,T);rect(42+rows*22,y-6.4,(size-rows)*22,12.8,G)
        text(46+size*22,y+2.2,f'{size:.2f}')
        if count==458:
            mid(42+rows*11,y+2,'1.28',sz=6,c=white);mid(42+(size+rows)*11,y+2,'6.82',sz=6)
    line(42,191,42,292)
    axis(42,240,292,[(42+22*i,i) for i in range(0,9,2)],'Chromosome 20 index size (GiB)')
    hist=P['bubble']['walk_length_histogram']
    n_short=sum(v for k,v in hist.items() if int(k)<5000)
    n_long=sum(v for k,v in hist.items() if int(k)>=5000)
    short_kb=1.913; long_kb=10.287; delta_kb=long_kb-short_kb
    mid(398,182,'GRCh38 chr20:25,544,091 (89 HPRC v1.1 haplotypes)',b=True)
    x0=294; x1=510; sc=(x1-x0)/12.0
    xs=x0+short_kb*sc; xl=x0+long_kb*sc
    # Row 1: Reference-length haplotypes (GRCh38 + 77 haplotypes)
    y1=218
    text(x0+3,y1-9,f'GRCh38 + {n_short-1} haplotypes (n = {n_short}; 1,913–1,914 bp)',sz=6,b=True,c=M)
    rect(x0,y1-5,xs-x0,12,M)
    line(xs,y1+1,xl,y1+1,O,.75,'2.5,2')
    line(xl,y1-3,xl,y1+5,O,.7)
    mid((xs+xl)/2,y1+11,f'+{delta_kb:.2f} kb absent from GRCh38',sz=5.8,c=O,b=True)
    # Row 2: Insertion-bearing donor haplotypes (e.g. HG00741#2)
    y2=264
    text(x0+3,y2-9,f'{n_long} donor haplotypes, e.g. HG00741#2 (n = {n_long}; 10,287–10,288 bp)',sz=6,b=True,c=T)
    rect(x0,y2-5,xs-x0,12,G)
    rect(xs,y2-5,xl-xs,12,T)
    mid((xs+xl)/2,y2+3,'+8.37 kb alignment template (0 bp gap)',sz=5.8,c=white,b=True)
    line(x0,196,x0,292)
    axis(x0,x1,292,[(x0+i*sc,i) for i in range(0,13,2)],'Path length between shared flanking nodes (kb)')
    end(1)

def second():
    begin(494,'Chromosome 20 alignment time by panel and HiFi/ONT variant accuracy')
    for i,x in enumerate((59,126,196,293)):
        marker(x,8,i)
        text(x+6,10,['TagAlign','minimap2','Giraffe, sampled','Giraffe, direct'][i])
    line(379,8,393,8,B,.7,'2,1.4')
    marker(393,8,2,2.1,True)
    text(399,10,'Including sample preparation')
    for idx,tech in enumerate(['HiFi','ONT']):
        u=idx*261
        panel(u+2,30,'ab'[idx])
        mid(u+141,30,'PacBio HiFi' if not idx else 'Oxford Nanopore R10.4.1 SUP',b=True)
        x0=u+39;y0=162
        y=lambda v:y0-119*math.log(v/15)/math.log(1100/15)
        xx={1:u+62,90:u+141,458:u+220}
        axis(x0,u+245,y0,[(x,n) for n,x in xx.items()],'Haplotypes in reference panel')
        line(x0,43,x0,y0);mid(u+9,102,'Wall time (s)',rot=-90)
        for v in (20,50,100,200,500,1000):
            right(x0-5,y(v)+2,f'{v:,}',sz=6)
            line(x0-2.6,y(v),x0,y(v))
        for name,i in [('TagAlign',0),('minimap2',1),('lr:hq',1),('map-ont',1),('sampled',2),('direct',3)]:
            last=None
            for row in D['timings']:
                if row['tech']!=tech or row['workflow']!=name:continue
                v=row['seconds'];p=row['panel']
                x=xx[p]+({2:4.5,3:-4.5}.get(i,0))
                cy=y(v)
                if last:line(*last,x,cy,colors[i],.85)
                last=x,cy
                if i==2:
                    hi=y(v+row['prep'])
                    line(x,hi,x,cy,B,.7,'2,1.4')
                    marker(x,hi,i,2.15,True)
                    text(x+4.8,hi+1.8,f"{v+row['prep']:.1f}",sz=5.8)
                marker(x,cy,i)
                if i==0:mid(x,cy-6,f'{v:.1f}',sz=6)
                elif i==1:text(x+5,cy+2,f'{v:.1f}'+('  '+name if idx else ''),sz=6)
                elif i==2:mid(x,cy+10,f'{v:.1f}',sz=6)
                elif p==90:right(x-5,cy+1.6,f'{v:.1f}',sz=6)
                else:right(x+2,cy-5.4,f'{v:.1f}',sz=6)
    panel(2,205,'c')
    mid(269,205,'PacBio HiFi variant calling',b=True)
    text(16,228,'Aligner',b=True);right(112,228,'Haplotypes',b=True)
    keys=['minimap2','TagAlign','sampled','direct']
    yy=[242,253,262,271,282,291,302,311]
    for cy in yy:
        line(107,cy,506,cy,'#CDD6DC',.28,'1.4,1.6')
    for j,row in enumerate(D['acc']):
        y=yy[j]
        label=['minimap2','TagAlign','Giraffe, sampled','Giraffe, direct'][keys.index(row['workflow'])]
        if not j or row['workflow']!=D['acc'][j-1]['workflow']:text(16,y+2,label,sz=6.2)
        right(100,y+2,row['panel'],sz=6.1)
    for k,(key,title,unit,ticks) in enumerate([('snp','SNPs outside SDs','F1 (%)',[99.90,99.94,99.98]),('sd','SNPs in SDs','F1 (%)',[93,96.5,100]),('indel','Indels','F1 (%)',[96,98,100]),('sv','Structural variants','F1 (%)',[74,81,88])]):
        x=127+99*k
        mid(x+39,220,title,b=True);mid(x+39,229,unit,sz=6)
        pos=lambda v:x+(v-ticks[0])*78/(ticks[-1]-ticks[0])
        axis(x,x+78,318,[(pos(t),f'{t:.2f}' if k==0 else t) for t in ticks],'')
        for j,row in enumerate(D['acc']):
            v=row[key] if k==0 else row[key][0]
            marker(pos(v),yy[j],[1,0,2,3][keys.index(row['workflow'])],2.1)
    panel(2,350,'d')
    mid(269,350,'Oxford Nanopore R10.4.1 SUP variant calling',b=True)
    text(16,373,'Aligner',b=True);right(112,373,'Haplotypes',b=True)
    ont_keys=['lr:hq','map-ont','TagAlign','sampled','direct']
    ont_labs=['minimap2, lr:hq','minimap2, map-ont','TagAlign','Giraffe, sampled','Giraffe, direct']
    ont_mkr=[1,1,0,2,3]
    yy_o=[387,396,407,416,425,436,445,456,465]
    for cy in yy_o:
        line(107,cy,506,cy,'#CDD6DC',.28,'1.4,1.6')
    for j,row in enumerate(D['ont_acc']):
        y=yy_o[j]
        ki=ont_keys.index(row['workflow'])
        if not j or row['workflow']!=D['ont_acc'][j-1]['workflow']:text(16,y+2,ont_labs[ki],sz=6.2)
        right(100,y+2,row['panel'],sz=6.1)
    for k,(key,title,unit,ticks) in enumerate([('snp','SNPs outside SDs','F1 (%)',[99.75,99.85,99.95]),('sd','SNPs in SDs','F1 (%)',[90,95,100]),('indel','Indels','F1 (%)',[82,84.5,87]),('sv','Structural variants','F1 (%)',[75,82,89])]):
        x=127+99*k
        mid(x+39,365,title,b=True);mid(x+39,374,unit,sz=6)
        pos=lambda v:x+(v-ticks[0])*78/(ticks[-1]-ticks[0])
        axis(x,x+78,472,[(pos(t),f'{t:.2f}' if k==0 else t) for t in ticks],'')
        for j,row in enumerate(D['ont_acc']):
            val=row[key]
            if val is None:
                mid(x+39,yy_o[j]+2,'—',sz=5.8,c='#7A8A96')
            else:
                v=val if k==0 else val[0]
                marker(pos(v),yy_o[j],ont_mkr[ont_keys.index(row['workflow'])],2.1)
    end(2)

def third():
    begin(337,'Whole-genome HiFi alignment and variant calling in HG002')
    for i,x in enumerate((172,238)):
        marker(x,7,i);text(x+6,9,['TagAlign','minimap2'][i])
    rect(302,4.5,6,5,G);text(312,9,'Sort and index')
    panel(2,26,'a')
    mid(269,26,'Time to a sorted, indexed BAM',b=True)
    fx=lambda v:65+v*2.72
    for i,(al,tot) in enumerate(D['wgs']):
        y=40+17*i
        right(57,y+2,['TagAlign','minimap2'][i])
        rect(fx(0),y-4.3,fx(al/60)-fx(0),8.6,colors[i])
        rect(fx(al/60),y-4.3,fx(tot/60)-fx(al/60),8.6,G)
        text(fx(tot/60)+5,y+2,f'{tot//60} min {tot%60:02d} s')
    axis(fx(0),fx(150),68,[(fx(t),t) for t in range(0,151,30)],'Elapsed time (min)')
    line(fx(0),32,fx(0),68)
    panel(2,110,'b');panel(265,110,'c')
    mid(134,110,'Share in segmental duplications',b=True)
    mid(392,110,'False-positive SNPs',b=True)
    s=D['small']
    total=lambda label:sum(s[k][label][0]['total'] for k in s)
    net=lambda label:sum(s[k][label][0][e]-s[k][label][1][e] for k in s for e in ('fp','fn'))
    for i,fn in enumerate((total,net)):
        y=135+32*i;n=fn('SegDups');den=fn('*')
        text(24,y-7,['Benchmark small variants','Net excess errors'][i])
        right(237,y-7,f'{n:,} of {den:,}',sz=6)
        rect(24,y-3,213,8,L)
        rect(24,y-3,213*n/den,8,O)
        text(241,y+3.2,f'{n/den:.1%}',sz=6)
    axis(24,237,183,[(24+2.13*i,i) for i in (0,25,50,75,100)],'Fraction in segmental duplications (%)')
    
    for i,label in enumerate(('Outside SDs','Inside SDs')):
        y=134+31*i
        text(282,y+2,label)
        x=lambda v:331+156*math.log(v/500)/math.log(50)
        vals=[s['SNP']['SegDups'][j]['fp'] if i else s['SNP']['*'][j]['fp']-s['SNP']['SegDups'][j]['fp'] for j in (0,1)]
        sep=3 if i==0 else 0
        line(x(vals[0]),y-sep,x(vals[1]),y+sep,G,.65)
        for j,v in enumerate(vals):
            marker(x(v),y-sep+2*sep*j,j)
            if (j==0)==(i==0):right(x(v)-5,y+2-sep+2*sep*j,f'{v:,}',sz=6)
            else:text(x(v)+5,y+2-sep+2*sep*j,f'{v:,}',sz=6)
    axis(331,487,183,[(331+156*math.log(v/500)/math.log(50),f'{v:,}') for v in [500,1000,2500,5000,10000,25000]],'False positives (log scale)')
    panel(2,226,'d');panel(265,226,'e')
    mid(134,226,'Structural variant detection',b=True)
    mid(392,226,'Discordant CMRG insertions',b=True)
    X=lambda v:74+(v-80)*10
    for i,(lab,pair) in enumerate((('GIAB v5.0q',D['svs'][1]),('CMRG v1.00',D['svs'][0]))):
        y=255+i*35
        text(15,y,lab);text(15,y+9,f"n = {pair[0]['base_cnt']:,}",sz=6)
        vals=[z['f1_pct'] for z in pair]
        line(X(vals[0]),y,X(vals[1]),y,G,.8)
        for j,v in enumerate(vals):
            marker(X(v),y,j)
            (right if v==min(vals) else text)(X(v)+(-5 if v==min(vals) else 5),y+2,f'{v:.2f}',sz=6.2)
    axis(74,234,310,[(X(t),t) for t in range(80,97,4)],'F1 (%)')
    genes=['LMF1','ABR','SLC6A3','EEF1A2','GTF2IRD2','HNF1A']
    X=lambda v:335+v*.063
    for i,gene in enumerate(genes):
        y=[241,257,269,281,293,305][i]
        right(325,y+2,gene,ital=True)
        for j,records in enumerate(D['cmrg']):
            for chrom,start,v,g in records:
                if g!=gene:continue
                cy=y+(-4 if j==0 else 4) if i==0 else y
                marker(X(v),cy,j,1.9)
                text(X(v)+4.5,cy+1.9,f'{v:,}',sz=5.7)
    axis(335,X(2500),313,[(X(t),f'{t:,}') for t in range(0,2501,500)],'Insertion length (bp)',title_dy=19.5)
    end(3)

if __name__=='__main__':
    first()
    second()
    third()
