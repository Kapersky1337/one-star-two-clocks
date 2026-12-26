"""Render a standalone vector figure from curves.csv."""
import csv
from html import escape
from pathlib import Path

root = Path(__file__).resolve().parent
curves = list(csv.DictReader((root/'curves.csv').open()))
svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1380 952" width="1380" height="952" role="img" aria-labelledby="title desc">',
       '<title id="title">TIC 279727635, two proposed intervals</title>',
       '<desc id="desc">Three dips repeat on the 111.63 day schedule. The competing 203.82 day schedule predicts a Sector 28 dip that is missing and a Sector 88 dip that appears in corrected flux alone.</desc>',
       '<rect width="1380" height="952" fill="#FAF9F5"/>']
ink, gray, blue, orange, rule = '#12292B', '#4E6264', '#006C72', '#B74D17', '#D1D8D7'

def label(x, y, words, size=16, color=ink, weight=400, anchor="start", mono=False):
    family = "SFMono-Regular,Consolas,monospace" if mono else "Helvetica Neue,Arial,sans-serif"
    svg.append(f'<text x="{x}" y="{y}" font-family="{family}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{color}">{escape(words)}</text>')


def line(x1,y1,x2,y2,color=rule,width=1,dash=''):
    svg.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}" stroke-dasharray="{dash or "none"}"/>')


def panel(col, top, sector, tag, series):
    left = 104 + col * 430
    width = 365
    x = lambda h: left + (h+7)*width/14
    y = lambda f: top + (3.6-f)*15
    label(left, top-15, f'Sector {sector}', 20, ink, 600)
    label(left+width, top-15, tag, 17, gray, anchor='end')
    svg.append(f'<rect x="{x(-2)}" y="{top}" width="{x(2)-x(-2)}" height="189" fill="#EDF1EC"/>')
    for level in (0, -4, -8):
        line(left,y(level),left+width,y(level),'#8E9C9E' if not level else rule,1.25)
        if not col:
            label(left-10, y(level)+5, str(level).replace('-', '−'), 16, gray, anchor="end", mono=True)
    for h in (-6,-3,0,3,6):
        label(x(h), top+212, f'{h:+d}'.replace('-', '−') if h else '0', 15, gray, anchor="middle", mono=True)
    for kind, color in series:
        rows=[r for r in curves if int(r['sector']) == sector and r['series'] == kind]
        last = None
        for start in range(-7,7):
            samples = [r for r in rows if start <= float(r['hours']) < start+1]
            if not samples:
                last=None
                continue
            n = sum(int(r['n']) for r in samples)
            flux=sum(float(r['flux_ppt'])*int(r['n']) for r in samples)/n
            px=x(start+.5)
            py=y(flux)
            if last:
                line(last[0],last[1],px,py,color,2.8,'6 4' if kind=='SPOC_PDC' else '')
            last=(px,py)
            if kind == 'SPOC_PDC':
                svg.append(f'<rect x="{px-3:.2f}" y="{py-3:.2f}" width="6" height="6" stroke="{color}" fill="#FAF9F5" stroke-width="2"/>')
            else:
                svg.append(f'<circle cx="{px:.2f}" cy="{py:.2f}" r="4.4" fill="{color}"/>')

label(64,51,'TIC 279727635.01     /     TESS PHOTOMETRY',18,blue,600,mono=True)
label(64,113,'One dip, two competing periods',49,ink,700)
label(64,151,'Both schedules point to the August 2025 dip. Earlier observations separate them.',23,gray)
line(64,181,1316,181)
label(64,222,'111.63 days',28,ink,600)
label(266,221,'Three dips in aperture flux',21,blue,600)
for i,(s,tag) in enumerate([(1,'August 2018'),(30,'October 2020'),(96,'August 2025')]):
    panel(i,286,s,tag,[('SPOC_SAP' if s==96 else 'QLP_SAP',blue)])
line(64,523,1316,523)
label(64,566,'203.82 days',28,ink,600)
label(266,565,'A missed prediction and a correction-sensitive dip',21,ink,500)
line(854,556,888,556,blue,3)
label(898,562,'Aperture',17,blue,500)
line(1012,556,1046,556,orange,3,'6 4')
label(1056,562,'Corrected',17,orange,500)
for i,(s,tag) in enumerate([(28,'August 2020'),(88,'January 2025'),(96,'Same August 2025 event')]):
    panel(i,630,s,tag,[('SPOC_SAP',blue),('SPOC_PDC',orange)])
line(64,867,1316,867)
label(64,898,'Hours from predicted center   /   Flux change in parts per thousand   /   One-hour means relative to hours +6.5 through +14.5',17,ink)
label(64,927,'Analysis by Zeel Patel   •   Hawthorn et al. (2024), NASA TESS, QLP and SPOC via MAST   •   An eclipse or blended source remains possible.',16,gray)
(root/'chart.svg').write_text('\n'.join(svg+['</svg>'])+'\n')
