"""Draw all columns from the CIGAR-based base calls. Export the editable SVGs with Inkscape."""
import json,csv
from pathlib import Path
from html import escape
import base
src=Path(__file__).resolve().parent
home=src.parent; fig=home/'figures';fig.mkdir(exist_ok=True)
ref,h1,h2,insert1,insert2,deleted=[''.join(r.splitlines()[1:]) for r in (home/'data'/'GRCh38_and_HG002.fa').read_text().split('>') if r]
allrows=json.loads((home/'analysis'/'molecules.json').read_text())
tools=('tagalign','minimap2','vg_giraffe')
keys=['TagAlign','minimap2','vg Giraffe']
versions=['v1.0.0','v2.26','v1.79.0']
rows={(d['row'],d['aligner']):d for d in allrows}
numbers=sorted(set(i for i,z in rows))
assert len(rows)==45 and numbers==[1,2,3,4,5,6,18,19,21,22,23,24,25,26,29]
nat={k:{int(r['row']):r for r in csv.DictReader(open(home/f),delimiter='\t')} for k,f in [('tagalign','native/native_diagnostic.tsv'),('vg_giraffe','analysis/giraffe_native.tsv')]}
for i in numbers:
    ds=[rows[i,k] for k in tools]
    for j,s in enumerate(['861','935']):
        assert all(d[s+'_expected_q1']==ds[0][s+'_expected_q1'] for d in ds)
        assert ds[0][s+'_expected_q1']==int(nat['tagalign'][i][s+'_query'])+1
        assert nat['tagalign'][i][s+'_native_op'] in ['=','X']
        assert nat['tagalign'][i][s+'_query_base']==nat['vg_giraffe'][i][s+'_chr_base']==ds[0]['expected'][j]
        assert nat['vg_giraffe'][i][s+'_state']=='aligned'
    if i<=6:assert ds[0]['935_aligned_origin']=='INS_after_25543911_base_26' and ds[0]['935_primary_op']=='I' and ds[0]['935_primary_anchor']==25544091
for k in tools: assert sum(rows[i,k]['pair_preserved'] for i in numbers[6:])==9
W=518.74
COL={'A':'#087747','C':'#195BBD','G':'#A45C00','T':'#C23436'}
LIGHT={'A':'#CAF0DD','C':'#DBE9FB','G':'#FFE9BD','T':'#FFD6D6'}
K='#16191C'; M='#475260'; GRAY='#D1D7DC'; PURP='#73399A';GOLD='#F9E4A2'
out=[]
def add(v):out.append(v)
def begin(h,title):
    out.clear()
    add(f'<svg xmlns="http://www.w3.org/2000/svg" width="183mm" height="{h*25.4/72:.5f}mm" viewBox="0 0 {W} {h}"><title>{title}</title>')
    rect(0,0,W,h,'white')
def save(name):
    add('</svg>');(fig/name).write_text('\n'.join(out)+'\n')
def line(x,y,u,v,c=K,w=.45,d='none'):
    add(f'<line x1="{x:.3f}" y1="{y:.3f}" x2="{u:.3f}" y2="{v:.3f}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{d}"/>')
def rect(x,y,w,h,c,stroke='none',sw=.45,d='none'):
    add(f'<rect x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h:.3f}" fill="{c}" stroke="{stroke}" stroke-width="{sw}" stroke-dasharray="{d}"/>')
def t(x,y,z,a='start',size=6.25,c=K,b=False,mono=False):
    fam='Liberation Mono' if mono else 'Liberation Sans'
    add(f'<text x="{x:.3f}" y="{y:.3f}" text-anchor="{a}" font-family="{fam}" font-size="{size}" font-weight="{700 if b else 400}" fill="{c}">{escape(str(z))}</text>')
def letter(x,y,b,sz=6.25):t(x,y+sz*.315,b,'middle',sz,COL[b],True,True)
def ends(y):
    for j,(desc,seq) in enumerate([('+1,814 bp',insert1),('−134 bp',deleted),('+6,695 bp',insert2)]):
        x=8+172*j
        t(x,y,desc,size=6.5,b=True,c=PURP if j!=1 else K)
        t(x+35,y,'GIAB insert' if j!=1 else 'Deleted bases',size=5.8,c=M)
        t(x+155,y,'25,543,911' if j==0 else '25,543,956–25,544,089' if j==1 else '25,544,091','end',6,M)
        for i,ch in enumerate(seq[:15]+seq[-15:]):letter(x+2.4+i*4.73+(13 if i>=15 else 0),y+9,ch)
        t(x+77,y+10,'…','middle',7,K,True)
def panel():
    # A gap separates two discontinuous GRCh38 intervals.
    pitch=4.53; width=15*pitch; gap=6.3; step=155.4
    def xx(j,s):return 60+j*step+s*(width+gap)
    def cx(j):return xx(j,0)+width+gap/2
    def ry(i):return 40+i*6.95+4.2*(i>=6)
    t(2,9,'HG002 HiFi',size=7.1,b=True)
    t(2,19,'chr20 (bp)',size=6.2,c=M)
    t(2,31.0,'GRCh38',size=6.5,b=True)
    t(54,31,'Read','end',5.9,M)
    for ii,jj,hp,alleles in [(0,5,'H1','G–T'),(6,14,'H2','A–G')]:
        a=ry(ii)-2.8;b=ry(jj)+2.8;c=(a+b)/2
        t(17,c-1,hp,'middle',7.2,K,True)
        t(17,c+7,alleles,'middle',6.7,M,True)
        line(37,a,34,a,M,.5);line(34,a,34,b,M,.5);line(34,b,37,b,M,.5)
    for i,n in enumerate(numbers):t(52.9,ry(i)+2.0,n,'end',6.2,K,n==1)
    for j,key in enumerate(tools):
        add(f'<g id="{key}">')
        t(cx(j),9,keys[j]+'  '+versions[j],'middle',7.45,K,True)
        for sn,p in enumerate([25543861,25543935]):
            pos=str(p)[-3:];x=xx(j,sn);mid=x+width/2
            t(mid,19,format(p,','),'middle',6.45,K,True)
            add(f'<path d="M{mid-1.75},21 l3.5,0 -1.75,2.5 Z" fill="#394653"/>')
            template=ref[p-25543800-7:p-25543800+8]
            for k,baseletter in enumerate(template):
                if k==7:rect(x+k*pitch,25.45,pitch,6.65,LIGHT[baseletter])
                letter(x+(k+.5)*pitch,28.85,baseletter,6.45)
            for i,n in enumerate(numbers):
                d=rows[n,key];y=ry(i)
                w=d[pos+'_window'][3:-3]
                assert not d[pos+'_insertions']
                assert w[7]==d[pos+'_base']
                add('<g><title>'+escape(f"Read {n} · {d['qname']} · {p:,} · {w[7]}")+'</title>')
                if w=='.'*15:
                    line(mid-2.5,y,mid+2.5,y,'#75818B',.7)
                else:
                    assert set(w)<=set('ACTG')
                    rect(x,y-2.72,width,5.44,GOLD if n==1 else GRAY)
                    if d[pos+'_segment']=='sup':rect(x+.1,y-2.72,width-.2,5.44,'none',M,.55,'1.7 1.1')
                    for k,nt in enumerate(w):
                        if nt!=template[k] or k==7:
                            rect(x+k*pitch-.03,y-2.95,pitch+.06,5.9,LIGHT[nt] if k==7 else '#FFFFFF')
                            letter(x+(k+.5)*pitch,y,nt,6.55 if k==7 else 6.4)
                add('</g>')
            if key=='tagalign' and sn==1:
                rect(mid-pitch/2-.28,ry(0)-3.18,pitch+.56,ry(5)-ry(0)+6.36,'none',PURP,.68)
        add('</g>')
    y=154
    rect(2,y-2.3,9,4.6,GRAY);t(14,y+2,'Reference match',size=6.25)
    rect(85,y-2.3,9,4.6,GOLD);t(97,y+2,'Read 1',size=6.25)
    rect(144,y-2.3,10,4.6,GRAY,M,.55,'1.5 1.1');t(157,y+2,'Supplementary',size=6.25)
    line(224,y,230,y,'#75818B',.7);t(233,y+2,'No aligned base',size=6.25)
    rect(320,y-3.1,5.5,6.2,LIGHT['T'],PURP,.7);letter(322.75,y,'T',6.4);t(329,y+2,'T from base 26 of the 1,814 bp insertion',size=6.25)
    # A compact summary separates allele identity and read-coordinate preservation.
    y=171
    centers=[231,345,461]
    t(2,y,'SNP pairs on individual reads',size=7.05,b=True)
    for x,title in zip(centers,keys):t(x,y,title,'middle',7.05,K,True)
    for i,(title,hp,state) in enumerate([('H1   G–T aligned before projection',1,'native'),('H1   G–T visible in the GRCh38 pileup',1,'letter'),('H1   Both original bases at their GRCh38 sites',1,'placed'),('H2   Both original bases at their GRCh38 sites',2,'placed')]):
        yy=y+10.1+i*9.3
        if i==2:rect(0,yy-6.5,W,8.85,'#EFF2F4')
        t(2,yy,title,size=6.5,b=i==2)
        for j,key in enumerate(tools):
            r=[d for d in allrows if d['aligner']==key and d['haplotype']==hp]
            ct=sum((d['861_base']+d['935_base']==d['expected']) if state=='letter' else d['pair_preserved'] for d in r)
            suffix=('6 in insertion','4 soft-clipped','6 soft-clipped')[j] if i==2 else ''
            val=f'{ct}/{len(r)}'+('  ('+suffix+')' if suffix else '')
            if state=='native':val='6/6' if key in nat else 'Linear reference'
            t(centers[j],yy,val,'middle',6.5,K,i==2)
    yy=225
    t(2,yy,'Read 1',size=7.05,b=True)
    t(55,yy,'Read position','middle',6.4,M,True)
    t(157,yy,'Sequence around the T','middle',6.4,M,True)
    t(236,yy,'TagAlign projection onto GRCh38',size=6.5,b=True)
    d=next(z for z in csv.DictReader((home/'analysis'/'records.tsv').open(),delimiter='\t') if z['row']=='1' and z['tool']=='tagalign')
    for j,(tag,label) in enumerate([('aligned','T displayed at chr20:25,543,935'),('expected','SNP T at base 1,648 of the 8,329 bp insertion after chr20:25,544,091')]):
        y=yy+9+j*9.1
        seq=d['935_'+tag+'_25mer'];q=int(d['935_'+tag+'_q1'])
        t(2,y+2,'Shown' if j==0 else 'Phased',size=6.3)
        t(55,y+2,f'{q:,}','middle',6.6,K,True)
        for k,b in enumerate(seq):
            x=157+(k-12)*5.12
            if k==12:rect(x-2.65,y-3.35,5.3,6.7,LIGHT['T'],PURP if not j else 'none',.68)
            t(x,y+2.1,b,'middle',6.8,COL[b] if k==12 else '#354552',True,True)
        t(236,y+2,label,size=6.5)
    t(2,256,'Read positions are 1-based in the GRCh38 orientation. H1 and H2 were assigned with both SNPs masked.',size=6.2,c=M)
def main():
    begin(259,'HG002 • matched HiFi molecules across two phased SNPs on GRCh38 chromosome 20')
    panel();save('TagAlign_SNP_comparison.svg')
    extra=277
    begin(389+extra,'HG002 • alignment of two SNPs at the chromosome 20 structural allele')
    v=base.base_svg
    add(v[v.index('<g id="phased-records">'):v.index('<g id="paired-alignments">')])
    add('<g transform="translate(0 61)">');panel();add('</g>')
    ends(327)
    add(f'<g transform="translate(0 {extra})">')
    add(v[v.index('<g id="paired-alignments">'):v.rindex('</svg>')]);add('</g>')
    save('TagAlign_Figure_4_SNPs.svg')
if __name__=='__main__':main()
