"""Regenerate the editable two-column locus figure from data.json."""
from pathlib import Path
from html import escape
import json

here = Path(__file__).resolve().parent
data = json.loads((here / 'data.json').read_text())
W, H = 518.74, 389
ink, ta, mm, vg = '#151515', '#007C78', '#424950', '#3168B0'
purple, orange, gray = '#A0578D', '#CC6419', '#95ABBC'
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="183mm" height="{H*25.4/72:.5f}mm" viewBox="0 0 {W} {H}" font-family="Liberation Sans" fill="{ink}">',
       '<title>HG002 HiFi alignments at an 8.4 kb allele on chromosome 20</title>',
       f'<rect width="{W}" height="{H}" fill="white"/>']
put = svg.append
def line(x,y,u,v,c=ink,w=.5,dash='none',opacity=1):
    put(f'<line x1="{x:.3f}" y1="{y:.3f}" x2="{u:.3f}" y2="{v:.3f}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{dash}" opacity="{opacity}"/>')
def txt(x,y,s,anchor='start',size=6.5,bold=False):
    put(f'<text x="{x:.3f}" y="{y:.3f}" text-anchor="{anchor}" font-family="Liberation Sans" font-size="{size}" font-weight="{700 if bold else 400}">{escape(str(s))}</text>')
def panel(x,y,s):
    txt(x,y,s,size=8,bold=True)
def rect(x,y,w,h,c,opacity=1):
    put(f'<rect x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h:.3f}" fill="{c}" opacity="{opacity}"/>')
def circle(x,y,r,c,outline='none',width=.5):
    put(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r}" fill="{c}" stroke="{outline}" stroke-width="{width}"/>')
def tri(x,y,r,c):
    put(f'<path d="M{x-r:.3f},{y+r*.8:.3f} L{x:.3f},{y-r:.3f} L{x+r:.3f},{y+r*.8:.3f} Z" fill="{c}"/>')
def diamond(x,y,r,c):
    put(f'<path d="M{x:.3f},{y-r:.3f} l{r},{r} l{-r},{r} l{-r},{-r} Z" fill="{c}"/>')
def ticks(x1,x2,y,values,fx,align=False):
    line(x1,y,x2,y)
    for i,v in enumerate(values):
        x=fx(v)
        line(x,y,x,y+2)
        a='start' if align and i==0 else 'end' if align and i==len(values)-1 else 'middle'
        txt(x,y+9,f'{v:,}',a,6)
def ins(x,y,bp):
    if bp>=5000: tri(x,y,2.25,ta)
    elif bp>=1000: diamond(x,y,2.15,purple)
def clip(x,y):
    rect(x-.9,y-1.95,1.8,3.9,orange)

# The three phased GIAB records are 1|0. Deletion POS denotes the preceding
# anchor, and the deleted interval covers the following 134 bases.
truth = data['truth']
(pos1,bp1),(pos2,bp2),(pos3,bp3) = truth
assert bp1>0 and bp2<0 and bp3>0 and pos2-bp2<pos3
net=sum(v for _,v in truth)
put('<g id="phased-records">')
panel(.5,7,'a')
fx=lambda p:79+(p-25543800)*(498-79)/400
for j in [0,1]:
    y=18+12*j
    txt(12,y+2,'HG002 haplotype '+str(j+1))
    if j==0:
        line(79,y,fx(pos2),y,mm,1)
        line(fx(pos2-bp2),y,498,y,mm,1)
        line(fx(pos2),y,fx(pos2-bp2),y,orange,.75,'2 1.4')
        for p in [pos2,pos2-bp2]:line(fx(p),y-1.8,fx(p),y+1.8,orange,.65)
        for p,v in [(pos1,bp1),(pos3,bp3)]:
            ins(fx(p),y,v)
            txt(fx(p),10,f'{v:+,} bp','middle')
        txt((fx(pos2)+fx(pos2-bp2))/2,10,f'−{-bp2:,} bp','middle')
    else:line(79,y,498,y,mm,1)
ticks(79,498,36,list(range(25543800,25544201,100)),fx)
txt(288.5,54,'GRCh38 chromosome 20 position (bp)','middle')
put('</g>')

# Keep read names paired across columns, placing the highlighted read first.
reads=data['reads']
example='m64011_190830_220126/66650256/ccs'
names=[r['qname'] for r in reads['tagalign']]
names.sort(key=lambda name: name!=example)
assert names[0]==example and len(names)==len(set(names))==34
assert all(set(r['qname'] for r in rows)==set(names) for rows in reads.values())
assert set(names[:6])=={r['qname'] for r in reads['tagalign'] if r['max_ins_bp']>=5000}
put('<g id="paired-alignments">')
panel(.5,70,'b')
line(22,68,33,68,mm,1);txt(36,70,'Primary')
line(88,68,99,68,mm,1,'2.1 1.3');txt(102,70,'Supplementary')
ins(187,68,5000);txt(192,70,'Insertion ≥5 kb')
ins(277,68,1000);txt(282,70,'Insertion 1 to <5 kb')
clip(386,68);txt(391,70,'Clip ≥1 kb')
rect(448,65,8,5.5,'#F7E4A2');txt(459,70,'Example read')
top,step=94,5.1
end=top+33*step
for i,(key,alg,col) in enumerate([('tagalign','TagAlign',ta),('minimap2','minimap2',mm),('vg_giraffe','vg Giraffe',vg)]):
    x=24+168*i
    width=153
    pos=lambda p:x+(p-25542000)*width/4000
    put(f'<g id="{key}">')
    txt(x+width/2,84,alg,'middle',7,True)
    rect(x,top-step/2,width,step,'#F7E4A2')
    for p in [pos1,pos3]:
        line(pos(p),top-step/2,pos(p),end+step/2,gray,.45,'1.25 1.25')
    for j,n in enumerate(names):
        y=top+j*step
        if i==0 and (j in (0,5,33) or (j+1)%5==0 and j>=9):
            txt(x-4,y+2,str(j+1),'end',6)
        put(f'<g><title>{escape(n)}</title>')
        for r in [r for r in reads[key] if r['qname']==n]:
            l=max(x,pos(r['start'])); h=min(x+width,pos(r['end']))
            if l>h:continue
            line(l,y,h,y,col,1 if j<6 else .85,'2.1 1.3' if r['is_supp'] else 'none',1 if j<6 else .68)
            ins(pos(r['max_ins_pos']),y,r['max_ins_bp'])
            for p,bp in [(r['start'],r['lclip']),(r['end'],r['rclip'])]:
                if bp>=1000 and x<=pos(p)<=x+width:clip(pos(p),y)
        put('</g>')
    ticks(x,x+width,269,[25542000,25544000,25546000],pos,True)
    put('</g>')
txt(268.5,288,'GRCh38 chromosome 20 position (bp)','middle')
put('<text transform="translate(8 178.15) rotate(-90)" font-size="6.5" text-anchor="middle">HiFi molecule</text>')
put('</g>')

# Separate local reference control, restricted to 30 molecules.
put('<g id="reference-control">')
panel(.5,308,'c')
circle(94,306,2.2,'white',ta,.85);txt(99,308,'GRCh38')
circle(154,306,2.35,ta);txt(159,308,'90 haplotypes')
fx=lambda n:94+n*9.7
for j,(key,lab) in enumerate([('unclipped_ge5kb_ins_molecules','Unclipped insertion ≥5 kb'),('breakpoint_clipped_ge1kb_molecules','Breakpoint clip ≥1 kb')]):
    y=328+j*23
    txt(88,y+2,lab,'end')
    a,b=[entry[0][key] for entry in data['ablation']]
    line(fx(a),y,fx(b),y,gray,.75)
    circle(fx(a),y,2.2,'white',ta,.85)
    circle(fx(b),y,2.35,ta)
    for v in [a,b]:txt(fx(v),y-5,str(v),'middle')
ticks(94,fx(15),363,[0,5,10,15],fx)
txt((94+fx(15))/2,383,'Molecules (of 30)','middle')
put('</g>')

# Full chromosome calls. Nominal insertion lengths are plotted regardless
# of whether Sniffles2 represented the phased components correctly.
put('<g id="called-lengths">')
panel(260,308,'d')
fx=lambda v:321+(v-8300)*180/250
line(fx(net),314,fx(net),363,ink,.55,'2 1.4')
txt(fx(net),308,f'Net change on haplotype 1 (+{net:,} bp)','middle')
for i,(keys,lab) in enumerate([(['TagAlign'],'TagAlign'),(['minimap2'],'minimap2'),(['sampled','direct'],'vg Giraffe')]):
    calls=[r['ins'] for r in data['acc'] if r['workflow'] in keys]
    assert len(set(calls))==1 and len(calls)==[3,1,4][i]
    v=calls[0]; y=323+15*i
    txt(314,y+2,lab,'end')
    if i==0:circle(fx(v),y,2.35,ta)
    if i==1:rect(fx(v)-2.1,y-2.1,4.2,4.2,mm)
    if v is not None:
        txt(fx(v)+(9 if i==0 else -6),y+2,f'{v:,} bp (1/1)','start' if i==0 else 'end')
    else:txt(fx(net)+6,y+2,'No matching call (4 configurations)')
ticks(321,501,363,list(range(8300,8550+1,50)),fx)
txt(411,383,'Sniffles2 insertion length (bp)','middle')
put('</g>')
put('</svg>')
(here/'Figure_4.svg').write_text('\n'.join(svg)+'\n')
