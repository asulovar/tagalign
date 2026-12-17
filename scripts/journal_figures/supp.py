"""Draw the three supplementary figures as editable SVG files at 183 mm.
Run with Python 3.9+ alongside supp_data.json. All drawing coordinates are pt.
"""
from html import escape
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / 'supp_data.json').read_text(encoding='utf-8'))
W = 518.74
K = '#151515'
WHITE = '#FFFFFF'
TA = '#007C78'
MM = '#424950'
VG = '#3168B0'
BERRY = '#A0578D'
ORANGE = '#CC6419'
STEEL = '#95ABBC'
out = []


def start(h, title):
    out.clear()
    out.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="183mm" height="{h * 25.4/72:.5f}mm" '
               f'viewBox="0 0 {W} {h}"><title>{escape(title)}</title>')
    out.append(f'<rect width="{W}" height="{h}" fill="{WHITE}"/>')


def finish(n):
    (HERE / f'Figure_S{n}.svg').write_text('\n'.join(out + ['</svg>']) + '\n', encoding='utf-8')


def line(x, y, u, v, color=K, w=.5, dash=''):
    extra = f' stroke-dasharray="{dash}"' if dash else ''
    out.append(f'<line x1="{x:.3f}" y1="{y:.3f}" x2="{u:.3f}" y2="{v:.3f}" '
               f'stroke="{color}" stroke-width="{w}"{extra}/>')


def label(x, y, value, size=6.5, align='middle', bold=False, vertical=False):
    transform = f' transform="rotate(-90 {x:.3f} {y:.3f})"' if vertical else ''
    out.append(f'<text x="{x:.3f}" y="{y:.3f}" font-family="Liberation Sans" '
               f'font-size="{size}" text-anchor="{align}" fill="{K}" '
               f'font-weight="{700 if bold else 400}"{transform}>{escape(str(value))}</text>')


def panel(x, y, letter):
    label(x, y, letter, 8, 'start', True)


def point(x, y, color, shape='circle', hollow=False, r=2.25):
    attr = f'fill="{WHITE if hollow else color}" stroke="{color}" stroke-width="0.85"'
    if shape == 'circle':
        out.append(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r:.3f}" {attr}/>')
        return
    if shape == 'square':
        s = r*.9
        out.append(f'<rect x="{x-s:.3f}" y="{y-s:.3f}" width="{2*s:.3f}" height="{2*s:.3f}" {attr}/>')
        return
    if shape == 'triangle':
        nodes = [(x, y-r*1.25), (x+r*1.11, y+r*.9), (x-r*1.11, y+r*.9)]
    elif shape == 'diamond':
        s = r*1.27
        nodes = [(x, y-s), (x+s, y), (x, y+s), (x-s, y)]
    coords = ' '.join(f'{u:.3f},{v:.3f}' for u,v in nodes)
    out.append(f'<polygon points="{coords}" {attr}/>')


def xaxis(left, right, y, low, high, ticks, caption, size=6.5):
    def fx(value):
        return left + (right-left) * (value-low) / (high-low)
    line(left, y, right, y)
    for v, lab in ticks:
        x = fx(v)
        line(x, y, x, y+2.5)
        label(x, y+10, lab, 6.25)
    label((left+right)/2, y+21.5, caption, size)
    return fx


def fig_s1():
    rows = DATA['shards']
    assert [r['chrom'] for r in rows] == ['chr'+str(i) for i in range(1,23)] + ['chrX','chrY','chrUn_decoys']
    start(309, 'HPRC whole-genome index size, build time and peak memory per shard')
    left, right = 37, 511
    stride = (right-left) / len(rows)
    series = [
        ('a', 'Index size (GiB)', 'size_bytes', 2**30, TA, 8, 2),
        ('b', 'Build time (min)', 'build_wall_sec', 60, STEEL, 40, 10),
        ('c', 'Peak RSS (GiB)', 'build_peak_rss_gib', 1, BERRY, 24, 6)]
    for j, (letter, axis_label, key, divisor, col, maxval, step) in enumerate(series):
        top = 9 + j * 96
        bottom = top+77
        panel(3, top, letter)
        label(15, (top+bottom)/2, axis_label, vertical=True)
        zero = bottom - (4 if j == 2 else 0)
        line(left, top, left, bottom)
        line(left, bottom, right, bottom)
        for tick in range(0, maxval+1, step):
            y = zero - tick/maxval * (zero-top)
            line(left-2.5, y, left, y)
            label(left-5, y+2.1, tick, 6.25, 'end')
        for i, row in enumerate(rows):
            x = left + (i+.5)*stride
            h = (row[key]/divisor)/maxval * (zero-top)
            y = zero-h
            if j == 2:
                point(x, y, col, r=2.25)
            else:
                out.append(f'<rect x="{x-5.8:.3f}" y="{y:.3f}" width="11.6" height="{h:.3f}" fill="{col}"/>')
            line(x, bottom, x, bottom+2.4)
            if j == 2:
                name = 'Decoy' if i == 24 else row['chrom'][3:]
                label(x, bottom+10.1, name, 6.25)
    label((left+right)/2, 300.5, 'Chromosome or decoy shard')
    finish(1)


def fig_s2():
    start(224, 'Differences in indel F1 by length and counts of discordant variant calls')
    panel(3, 9, 'a')
    palette = [('Easy_NotInDifficult', 'Easy regions', STEEL, 'square'),
               ('AllTandemRepeats', 'Tandem repeats', BERRY, 'diamond'),
               ('*', 'All regions', ORANGE, 'circle')]
    for x, (_, name, col, sym) in zip([60,129,205],palette):
        point(x, 9, col, sym, r=1.95)
        label(x+5.5, 11.15, name, align='start')
    axis = xaxis(65, 261, 195, -.4, .05,
                 [(-.4,'−0.4'),(-.3,'−0.3'),(-.2,'−0.2'),(-.1,'−0.1'),(0,'0')],
                 'Indel F1, TagAlign − minimap2 (percentage points)')
    line(axis(0), 21, axis(0), 195, MM, .5, '2 1.8')
    keys = ['I1_5','I6_15','I16_PLUS','D1_5','D6_15','D16_PLUS']
    for i, key in enumerate(keys):
        y = 34 + i*28 + (8 if i>2 else 0)
        name = ('Ins. ' if i<3 else 'Del. ') + ['1–5 bp','6–15 bp','≥16 bp'][i%3]
        label(58, y+2.2, name, align='end')
        for j, (region, _, col, sym) in enumerate(palette):
            rec = DATA['indels'][region][key]
            value = rec['tagalign_v22']['f1'] - rec['minimap2_v231']['f1']
            point(axis(value), y+6*(j-1), col, sym, r=1.95)
    for x, name, color, shape in [(340, 'TagAlign only', TA, 'circle'),(423, 'minimap2 only', MM, 'square')]:
        point(x, 9, color, shape, r=2.05)
        label(x+5.5, 11.15, name, align='start')
    for j, (kind, tick, title) in enumerate([('SNP',6000,'Discordant SNPs (count)'),
                                           ('INDEL',500,'Discordant indels (count)')]):
        base = 86 + j*109
        panel(278, 9+j*109, 'bc'[j])
        axis = xaxis(316, 505, base, 0, tick*3,
                     [(i*tick,f'{i*tick:,}') for i in range(4)], title)
        venn = DATA['venn'][kind]
        vals = [(venn['tagalign_only_tp'],venn['minimap2_only_tp']),
                (DATA['added'][kind],DATA['eliminated'][kind])]
        for k, (n0, n1) in enumerate(vals):
            y = base-52+k*33
            label(307, y+2.1, ['TP','FP'][k], align='end')
            line(axis(n0), y, axis(n1), y, STEEL, .8)
            for n, col, sym in [(n0, TA,'circle'),(n1, MM,'square')]:
                point(axis(n), y, col, sym)
                label(axis(n), y-6.2, f'{n:,}', 6.25)
    finish(2)


def fig_s3():
    start(122, 'Simulated MHC read placement for all reads and high-MAPQ reads')
    aligners = [('tagalign','TagAlign',TA,'circle'), ('vg_giraffe_hifi','vg Giraffe',VG,'triangle'),
                ('minimap2_linear','minimap2',MM,'square')]
    panel(3, 9, 'a')
    panel(268, 9, 'b')
    for x, title, hollow in [(96,'Strict',False), (148,'Relaxed',True)]:
        point(x, 9, MM, hollow=hollow, r=2.1)
        label(x+6, 11.15, title, align='start')
    label(508,11.15,'Errors / reads',align='end')
    a = xaxis(52, 252, 94, 0, 4, [(v,v) for v in range(5)], 'Placement failures among all reads (%)')
    b = xaxis(316, 461, 94, 0, 2, [(v*.5, f'{v*.5:g}') for v in range(5)], 'Placement errors at MAPQ ≥60 (%)')
    for i, (key, name, color, shape) in enumerate(aligners):
        rec = DATA['mhc'][key]
        total = rec['total_reads']
        assert total == 6669
        y = 29+i*24
        for x in [45,309]:
            label(x, y+2.1, name, align='end')
        # At n=6,669 the released percentage resolves each count uniquely.
        rates = []
        for cutoff in (50,250):
            pct = rec[f'acc_{cutoff}bp_pct']
            failures = total-round(pct*total/100)
            assert round(100*(total-failures)/total,3) == pct
            rates.append(100*failures/total)
        strict, relaxed = rates
        line(a(relaxed), y, a(strict), y, color, .8)
        point(a(strict), y, color, shape)
        point(a(relaxed), y, color, shape, hollow=True)
        label(a(relaxed)-5, y+2.15, f'{relaxed:.2f}', 6.25, 'end')
        label(a(strict)+5, y+2.15, f'{strict:.2f}', 6.25, 'start')
        wrong, subset = rec['mapq60_wrong'], rec['mapq60_reads']
        rate = 100*wrong/subset
        point(b(rate), y, color, shape)
        label(b(rate)-5, y+2.15, f'{rate:.2f}', 6.25, 'end')
        label(508, y+2.15, f'{wrong:,} / {subset:,}', 6.5, 'end')
    finish(3)


if __name__ == '__main__':
    fig_s1()
    fig_s2()
    fig_s3()
