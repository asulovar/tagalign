"""Create the offline manuscript proof with native MathML and the seven current graphics. Needs Pandoc 3."""
import subprocess, re, base64, os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent.parent)
s=subprocess.check_output(['pandoc','--wrap=none','-f','markdown-implicit_figures-smart','-t','html5','--mathml','manuscript.md'],text=True)
def equation(m):
    z=m.group(1); num=re.search(r'\\tag\{(\d)\}',z)
    return '<div class="equation">'+z+('<span>('+num[1]+')</span>' if num else '')+'</div>'
s=re.sub(r'<p>(<math display="block".*?</math>)</p>',equation,s,flags=re.S)
s=re.sub(r'<colgroup>.*?</colgroup>', '',s,flags=re.S)
s=re.sub(r'<table.*?>','<div class="data"><table>',s).replace('</table>','</table></div>')
def figure(m):
    url,alt,caption=m.groups()
    f=Path(url)
    img=base64.b64encode(f.read_bytes()).decode()
    return '<figure><img src="data:image/png;base64,'+img+'" alt="'+alt+'"><figcaption>'+caption+'</figcaption></figure>'
s=re.sub(r'<p><img src="([^"]+)" alt="([^"]+)"\s*/></p>\s*<p>(<strong>(?:Supplementary )?Figure .*?)</p>',figure,s,flags=re.S)
assert s.count('<figure>')==7 and s.count('class="equation"')==5
assert s.count('<table>')==13 and len(re.findall(r'[01]\|[01]',s))==8
s=s.replace('<p><strong>Arvis Sulovari</strong>','<p class="credit"><strong>Arvis Sulovari</strong>')
open('manuscript.html','w').write("""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>TagAlign — Arvis Sulovari</title>
<style>
*{box-sizing:border-box} body{margin:0 auto;background:white;color:#181818;font:18px/1.56 Georgia,serif;padding:48px 18px 80px;max-width:1030px;overflow-wrap:anywhere}
p,h1,h2,h3,h4,ol,hr{max-width:740px;margin:0 auto 1em} h1,h2,h3,h4{font-family:Arial,sans-serif;text-wrap:balance;line-height:1.18;letter-spacing:-.025em}
h1{font-size:clamp(29px,3.6vw,41px);margin-bottom:15px}h2{font-size:28px;margin-top:38px;margin-bottom:17px}
h3{font-size:22px;margin-top:33px;margin-bottom:14px}h4{font-size:18px;margin-top:26px}hr{display:none}
.credit{font:14px/1.5 Arial,sans-serif;color:#333}.credit strong{font-size:17px}.credit em{display:block;font-style:normal}
a{color:#006965;text-underline-offset:2px}code{font-size:.88em;white-space:normal}figure{margin:38px auto 34px;break-inside:avoid;width:100%}
img{width:100%;height:auto;display:block}figcaption{font:15px/1.5 Arial,sans-serif;margin:16px auto 0;max-width:910px}
.equation{display:flex;gap:15px;align-items:center;max-width:800px;margin:26px auto;overflow-x:auto;overflow-y:hidden;padding:7px}math[display=block]{margin:0 auto;font-size:110%}
.data{overflow-x:auto;margin:14px auto 17px} table{font:14px/1.4 Arial,sans-serif;border-collapse:collapse;min-width:76%;margin:auto;font-variant-numeric:tabular-nums;border-block:1.2px solid #343434;overflow-wrap:normal} td,th{padding:7px 8px;vertical-align:top}
tr+tr td{border-top:1px solid #ddd}th{border-bottom:1px solid #515151}li{margin-bottom:9px}ol,.data+p:has(>em:only-child){font:15px/1.45 Arial,sans-serif}
@media(max-width:760px){body{font-size:17px;padding-top:24px}figure{overflow-x:auto}img{min-width:710px}figcaption{position:sticky;left:0;font-size:14px}td,th{min-width:88px}math{font-size:85%}}
@media print{body{font-size:10pt;max-width:183mm;padding:0}h1{font-size:22pt}h2{font-size:16pt}h3{font-size:13pt}h1,h2,h3,h4{break-after:avoid}img{min-width:0}tr{break-inside:avoid}table,td,th{font-size:7pt;padding:3px}ol,figcaption{font-size:9pt}.data{overflow:visible}}
</style></head><body>"""+s+'</body></html>')
