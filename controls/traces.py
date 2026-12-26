"""Rebuild the 25 simultaneous profiles. Use validated prefixes of the public light curves."""
from pathlib import Path
import csv
import numpy as np
from check_detector import CENTER, TARGETS, extract
here=Path(__file__).resolve().parent
rows=[r for r in csv.DictReader((here/'comparisons.csv').open()) if int(r['group_tic'])==TARGETS[0]]
assert len(rows)==25 and int(rows[0]['tic'])==TARGETS[0]
out=[]
for r in rows:
    tic=int(r['tic'])
    d,digest=extract(tic,{'Camera':r['camera'],'CCD':r['ccd']})
    assert digest==r['sha256_first_307200']
    if tic==TARGETS[0]:
        frames=d['CADENCENO']
        x=(d['TIME']-CENTER)*24
    assert np.array_equal(frames,d['CADENCENO'])
    ok=(d['QUALITY']==0)&np.isfinite(d['SAP_FLUX'])&np.isfinite(d['PDCSAP_FLUX'])
    f=d['SAP_FLUX'].astype(float)
    ref=f[ok&(x>6.5)&(x<14.5)].mean()
    rel=1000*(f/ref-1)
    drop=-rel[ok&(abs(x)<2)].mean()
    assert abs(drop-float(r['sap_ppt']))<1e-6
    for b in range(-24,24):
        v=ok&(x>=b/2)&(x<(b+1)/2)
        assert v.sum()>=13
        out.append((tic,b/2+.25,int(v.sum()),round(rel[v].mean(),6)))
    print(tic, round(drop,3), flush=True)
with (here/'traces.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['tic','hours','n','sap_ppt'])
    w.writerows(out)
