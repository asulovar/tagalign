"""Build each figure as an editable SVG, a vector PDF and a 600 dpi PNG.
Dependencies: Python 3.10+, Inkscape 1.x, Liberation Sans and pypdf.
"""
from pathlib import Path
import subprocess as sp, sys, os, re
from pypdf import PdfWriter,PdfReader
from xml.etree import ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
here=Path(__file__).resolve().parent
repo_root=here.parent.parent
out=repo_root/'docs'/'figures'
os.chdir(here)
stems=['fig1_method_schematic_and_scaling','fig2_haplotype_scaling_1_90_458','fig3_wgs_throughput_sv_segdup','fig4_errors_control_and_pileup','figS1_wgs_25shards','figS2_indel_bins_and_symmetric_discordance','figS3_mhc_loo_simulation']
out.mkdir(parents=True,exist_ok=True)
(out/'pdf').mkdir(exist_ok=True)
for file in ['main.py','locus.py','supp.py']:sp.run([sys.executable,file],check=True)
def draw(pair):
    lab,name=pair
    file=here/('Figure_'+lab+'.svg')
    t=ET.parse(file)
    assert t.getroot().attrib['width']=='183mm'
    letters=[]
    for e in t.iter():
        if e.tag.endswith('text'):
            size=float(e.attrib['font-size'])
            if size==8:
                assert e.attrib['font-weight']=='700' and e.text in 'abcde'
                letters.append(e.text)
            else: assert 5<=size<=7
            assert e.attrib.get('font-family',t.getroot().attrib.get('font-family'))=='Liberation Sans'
        if 'stroke-width' in e.attrib: assert .25 <= float(e.attrib['stroke-width']) <=1
    assert ''.join(letters)=='abcde'[:len(letters)] and len(letters)>=2
    svg=out/(name+'.svg')
    os.replace(file,svg)
    pdf=out/'pdf'/(name+'.pdf')
    png=out/(name+'.png')
    sp.run(['inkscape',str(svg),'--export-filename='+str(pdf),'--export-area-page'],check=True)
    sp.run(['inkscape',str(svg),'--export-dpi=600','--export-filename='+str(png),'--export-area-page'],check=True)
    return pdf
with ThreadPoolExecutor(3) as pool:
    pdfs=list(pool.map(draw,zip(['1','2','3','4','S1','S2','S3'],stems)))
book=PdfWriter()
for label,fn in zip(['1','2','3','4','S1','S2','S3'],pdfs):
    reader=PdfReader(fn)
    pg=reader.pages[0]
    assert abs(float(pg.mediabox.width)*25.4/72-183)<.05
    assert len(pg.extract_text())>75
    book.add_page(pg)
    book.add_outline_item('Figure '+label,len(book.pages)-1)
book.add_metadata({'/Title':'TagAlign | Figures 1–4 and Supplementary Figures S1–S3','/Author':'Arvis Sulovari'})
book.write(str(out/'TagAlign_Figures.pdf'))
