"""Cross-check Sector 96 events on simultaneous two-minute postage stamps."""
import csv
import hashlib
import io
import math
import sys
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
LIST = 'https://tess.mit.edu/public/target_lists/2m/all_targets_S096_v1.csv'
BASE = 'https://stpubdata.s3.amazonaws.com/tess/public/tid/s0096/'
CENTER = 3910.692248571429
TARGETS = (279727635, 218977148)
session = requests.Session()


def choose():
    r = session.get(LIST, timeout=35)
    r.raise_for_status()
    table = csv.DictReader(line for line in r.text.splitlines() if not line.startswith('#'))
    rows = {int(x['TICID']): x for x in table}
    for target in TARGETS:
        z = rows[target]
        def separation(row):
            d, b = map(math.radians, (float(row['Dec']), float(z['Dec'])))
            a = math.radians(float(row['RA']) - float(z['RA']))
            return math.degrees(math.acos(min(1, math.sin(d)*math.sin(b) + math.cos(d)*math.cos(b)*math.cos(a))))
        eligible = [(separation(v), tic, v) for tic, v in rows.items()
                    if v['Camera'] == z['Camera'] and v['CCD'] == z['CCD']
                    and 11.5 <= float(v['Tmag']) <= 13.5 and tic != target]
        for dist, tic, row in [(0., target, z)] + sorted(eligible)[:24]:
            yield target, dist, tic, row


def extract(tic, row):
    ident = f'{tic:016d}'
    rel = '/'.join(ident[k:k+4] for k in range(0, 16, 4))
    url = BASE + rel + f'/tess2025232030459-s0096-{ident}-0293-s_lc.fits'
    with session.get(url, headers={'Range':'bytes=0-307199'}, stream=True, timeout=20) as r:
        assert r.status_code == 206, (tic, r.status_code)
        raw = r.raw.read(307200)
    stream = io.BytesIO(raw)
    main = fits.Header.fromfile(stream)
    tab = fits.Header.fromfile(stream)
    assert int(main['TICID']) == tic and int(main['SECTOR']) == 96
    assert int(main['CAMERA']) == int(row['Camera']) and int(main['CCD']) == int(row['CCD'])
    kinds = {'D':'>f8', 'E':'>f4', 'J':'>i4'}
    fields = [(tab[f'TTYPE{i}'], kinds[tab[f'TFORM{i}']]) for i in range(1, tab['TFIELDS']+1)]
    dtype = np.dtype(fields)
    assert dtype.itemsize == tab['NAXIS1']
    offset = stream.tell()
    d = np.frombuffer(raw, dtype=dtype, count=(len(raw)-offset)//dtype.itemsize, offset=offset)
    return d, hashlib.sha256(raw).hexdigest()


def evaluate():
    ref = None
    for target, dist, tic, row in choose():
        d, digest = extract(tic, row)
        if ref is None:
            ref = d
        assert np.array_equal(d['CADENCENO'], ref['CADENCENO'])
        x = (ref['TIME'] - CENTER) * 24
        valid = (d['QUALITY'] == 0) & np.isfinite(d['SAP_FLUX']) & np.isfinite(d['PDCSAP_FLUX'])
        core = valid & (abs(x) < 2)
        left = valid & (x > -14.5) & (x < -6.5)
        right = valid & (x > 6.5) & (x < 14.5)
        day = abs(x) < 24
        assert core.sum() >= 108 and min(left.sum(), right.sum()) >= 216
        res = dict(group_tic=target, tic=tic, camera=row['Camera'], ccd=row['CCD'],
                   tmag=row['Tmag'], distance_deg=round(dist, 5), core_n=core.sum(),
                   left_n=left.sum(), right_n=right.sum(), good_48h=(valid & day).sum(),
                   first_frame=d['CADENCENO'][core][0], last_frame=d['CADENCENO'][core][-1],
                   max_step_min=round(np.nanmax(np.diff(d['TIME'][valid & day]))*1440, 6))
        for key, tag in [('SAP_FLUX','sap'), ('PDCSAP_FLUX','pdc'), ('SAP_BKG','background')]:
            f = d[key].astype(float)
            inner = np.mean(f[core])
            post = np.mean(f[right])
            both = (np.mean(f[left])+post)/2
            res[tag+'_ppt'] = round((1-inner/post)*1000, 6)
            res[tag+'_symmetric_ppt'] = round((1-inner/both)*1000, 6)
        res['sha256_first_307200'] = digest
        print(tic, res['sap_ppt'], res['pdc_ppt'], flush=True)
        yield res


if __name__ == '__main__':
    if sys.argv[1:]:
        dest = Path(sys.argv[1])
    else:
        dest = ROOT / 'comparisons.csv'
    with dest.open('w', newline='') as out:
        for i, result in enumerate(evaluate()):
            if i == 0:
                writer = csv.DictWriter(out, fieldnames=list(result), lineterminator='\n')
                writer.writeheader()
            writer.writerow(result)
            out.flush()
