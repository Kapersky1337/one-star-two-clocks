"""Test image cores of resolved Gaia sources against the differential signal."""
import csv
import json
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import numpy as np
from analysis import DATA, THIRD, write

wcs = WCS(fits.Header(json.loads((DATA / 'pixels.json').read_text())['aperture']), naxis=2)
stars = list(csv.DictReader((DATA / 'gaia.csv').open()))
coords = SkyCoord([float(r['ra']) for r in stars], [float(r['dec']) for r in stars], unit='deg')
xs, ys = wcs.world_to_pixel_values(coords.ra.deg, coords.dec.deg)
with np.load(DATA / 'pixels.npz') as d:
    time = (d['t'] - THIRD) * 24
    flux = d['flux'].astype(float)
    good = d['q'] == 0

def measure(values):
    # Compare non-overlapping 30-minute averages. Scatter assumes independent blocks.
    def blocks(start, stop):
        result = []
        for t in np.arange(start, stop, .5):
            use = good & (time >= t) & (time < t + .5)
            assert use.sum() >= 12
            result.append(np.mean(values[use]))
        return np.array(result)
    core = blocks(-2, 2)
    ref = np.r_[blocks(-11, -4), blocks(4, 11)]
    delta = ref.mean() - core.mean()
    sem = np.sqrt(ref.var(ddof=1)/len(ref) + core.var(ddof=1)/len(core))
    return delta, sem

out = []
for source, sep, x, y in zip(stars, coords.separation(coords[0]).arcsec, xs, ys):
    # A square containing the four pixels whose centers bracket the catalog coordinates.
    i, j = int(np.floor(y)), int(np.floor(x))
    loss, scatter = measure(flux[:, i:i+2, j:j+2].sum(axis=(1, 2)))
    out.append(dict(source_id=source['source_id'], G=source['phot_g_mean_mag'],
                    separation_arcsec=round(sep, 3), column=round(x, 3), row=round(y, 3),
                    core_deficit_eps=round(loss, 4), block_sem_eps=round(scatter, 4)))
write('field.csv', out)
