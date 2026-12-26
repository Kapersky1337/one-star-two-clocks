"""Compare the two flagged targets by spacecraft frame, using the same source slices."""
from check_detector import ROOT, TARGETS, CENTER, extract
import numpy as np
import csv

with (ROOT / 'comparisons.csv').open() as f:
    targets = {int(r['tic']):r for r in csv.DictReader(f) if r['group_tic'] == r['tic']}

out = []
for tic in TARGETS:
    summary = targets[tic]
    data, digest = extract(tic, dict(Camera=summary['camera'], CCD=summary['ccd']))
    assert digest == summary['sha256_first_307200']
    if tic == TARGETS[0]:
        first = data
    assert np.array_equal(data['CADENCENO'], first['CADENCENO'])
    x = (first['TIME'] - CENTER) * 24
    ref = (x > 6.5) & (x < 14.5)
    good = abs(x) < 24
    assert np.all(data['QUALITY'][good] == 0)
    assert np.all(np.diff(data['CADENCENO'][good]) == 1)
    for h in range(-6, 7):
        inside = abs(x - h) < .5
        row = dict(tic=tic, hour=h, first_frame=int(data['CADENCENO'][inside][0]),
                   last_frame=int(data['CADENCENO'][inside][-1]), n=int(inside.sum()))
        for kind in ('SAP_FLUX','PDCSAP_FLUX','SAP_BKG'):
            flux = data[kind].astype(float)
            contrast = 1 - np.mean(flux[inside]) / np.mean(flux[ref])
            row[kind.lower() + '_drop_ppt'] = round(contrast * 1000, 5)
        out.append(row)
    for kind in ('SAP_FLUX','SAP_BKG'):
        flux = data[kind].astype(float)
        print(tic, kind, 'reference minus core in electrons/s', np.mean(flux[ref])-np.mean(flux[abs(x)<2]))
with (ROOT / 'hourly.csv').open('w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(out)
