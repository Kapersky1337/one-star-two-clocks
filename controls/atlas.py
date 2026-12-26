"""Render 25 simultaneous stellar light curves. No interpolation of missing exposures."""
import csv
from pathlib import Path
from html import escape
folder=Path(__file__).resolve().parent
data={}
for r in csv.DictReader((folder/'traces.csv').open()):
    data.setdefault(r['tic'],[]).append((float(r['hours']),int(r['n']),float(r['sap_ppt'])))
target='279727635'
stars=sorted(data,key=lambda t:-max(v for _,_,v in data[t]))
stars.remove(target)
stars.insert(12,target)
drop={}
for t in stars:
    core=[(n,v) for h,n,v in data[t] if abs(h)<2]
    drop[t]=-sum(n*v for n,v in core)/sum(n for n,v in core)
    assert len(data[t])==48
for r in csv.DictReader((folder/'comparisons.csv').open()):
    if r['group_tic']==target:assert abs(drop[r['tic']]-float(r['sap_ppt']))<1e-6
assert len(stars)==25
bg='#061425';white='#F6F6EC';faint='#9FB9CC';ice='#A8E7EC';hot='#FFC477'
W,H=1650,1512
l,r=252,1320
mid=(l+r)/2
x=lambda h:mid+(r-l)*h/24
z=lambda v:1450-19*v
o=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" role="img" aria-labelledby="title desc">',
   '<title id="title">Did the camera blink?</title>',
   '<desc id="desc">At a predicted dimming of TIC 279727635 in August 2025, its four-hour mean fell 0.43 percent below the reference. On the same TESS detector each of 24 comparison stars fell by less than 0.10 percent or brightened.</desc>',
   f'<rect width="{W}" height="{H}" fill="{bg}"/>']
def line(a,b,c,d,col,sw=1,op=1):
    o.append(f'<path d="M{a:.2f} {b:.2f}L{c:.2f} {d:.2f}" stroke="{col}" stroke-width="{sw}" opacity="{op}"/>')
def txt(a,b,s,sz=20,col=white,f='Arial, sans-serif',align='start',bold=400,track=0):
    o.append(f'<text x="{a}" y="{b}" fill="{col}" font-size="{sz}" font-family="{f}" text-anchor="{align}" font-weight="{bold}" letter-spacing="{track}">{escape(s)}</text>')
def dot(a,b,rad,col):
    o.append(f'<circle cx="{a:.2f}" cy="{b:.2f}" r="{rad}" fill="{col}"/>')
mono='Menlo, Consolas, monospace'
txt(62,55,'TESS     /     SECTOR 96     /     CAMERA 3     /     CCD 4',18,ice,mono)
txt(W-62,55,'23 AUG 2025     ·     04:37 TDB     ·     EVENT CENTER',18,faint,mono,'end')
line(62,85,W-62,85,faint,1,.45)
txt(58,177,'Did the camera blink?',81,white,'Georgia, serif',track=-2)
txt(W-62,150,'0.43%',53,hot,'Georgia, serif','end')
txt(W-62,182,'MEAN DROP  /  TARGET',17,hot,mono,'end')
txt(63,231,'One star faded on a schedule inferred from two earlier dips. Did 24 others fade with it?',28,white)
o.append(f'<rect x="{x(-2)}" y="316" width="{x(2)-x(-2)}" height="984" fill="#122B41"/>')
txt(62,298,'TIC NUMBER',17,faint,mono)
txt(mid,298,'FOUR-HOUR TEST',17,white,mono,'middle')
txt(1584,298,'MEAN DROP (%)',17,faint,mono,'end')
for h in [-12,-8,-4,0,4,8,12]:
    line(x(h),316,x(h),1300,faint,1,.25)
    txt(x(h),1337,('+' if h>0 else '')+str(h).replace('-','−')+' h',18,faint,mono,'middle')
line(z(0),316,z(0),1300,faint,1,.4)
for j,t in enumerate(stars):
    y=418+33*j+22*min(2,j)+(0 if j<12 else 9 if j==12 else 33)
    color=hot if t==target else ice
    txt(62,y+6,t,20,hot if t==target else faint,mono,bold=700 if t==target else 400)
    line(l,y,r,y,white,1,.14)
    v=drop[t]
    txt(1586,y+6,('{:.3f}'.format(v/10) if abs(v)>=.005 else '0.000').replace('-','−'),19,color,mono,'end')
    line(z(0),y,z(v),y,color,5)
    dot(z(v),y,3.8,color)
    points=[(x(h),y-5.55*value) for h,n,value in data[t]]
    coords=' '.join(f'{a:.2f},{b:.2f}' for a,b in points)
    for sw,op in [(12,.075),(6,.16),(2.4,1)]:
        o.append(f'<polyline points="{coords}" stroke="{color}" stroke-width="{sw if t!=target else sw*1.5}" opacity="{op}" stroke-linejoin="round" fill="none"/>')
    if t==target:
        for a,b in points:dot(a,b,3.3,color)
line(62,1370,W-62,1370,faint,1,.45)
txt(62,1411,'Each trace spans 24 hours. A lower point means less light. Half-hour means use the same scale for all stars.',23)
txt(62,1446,'Drops compare the shaded interval with hours +6.5 to +14.5. A negative drop means a brightening. The cause is unknown.',21,faint)
txt(62,1488,'Graphic © 2026 Zeel Patel     /     NASA TESS, SPOC via MAST     /     Original candidate reported by Hawthorn et al. (2024)',18,ice)
(folder/'twenty-five.svg').write_text('\n'.join(o+['</svg>'])+'\n')
