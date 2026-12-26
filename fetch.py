"""Check archived extracts against public MAST products without overwriting the evidence."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import requests
import numpy as np
from astropy.io import fits

DATA = Path(__file__).resolve().parent / 'data'
SOURCES = json.loads((DATA / 'sources.json').read_text())


def require_digest(content, entry):
    if hashlib.sha256(content).hexdigest() != entry['sha256']:
        raise ValueError('Source bytes changed since the snapshot. Inspect archive version.')


def lightcurve(key):
    source = SOURCES[key]
    with requests.get(source['url'], stream=True, timeout=60) as response:
        response.raise_for_status()
        raw = response.raw.read(source['bytes'] + 1)
    require_digest(raw, source)
    with fits.open(io.BytesIO(raw)) as f, np.load(DATA / f'{key}.npz') as extract:
        assert int(f[0].header['TICID']) == 279727635
        for k in extract.files:
            np.testing.assert_array_equal(f[1].data[k], extract[k])


def dv():
    with requests.get(SOURCES['dv']['url'], stream=True, timeout=60) as r:
        r.raise_for_status()
        stream = io.BytesIO(r.raw.read(1600000))
    headers = [fits.Header.fromfile(stream) for _ in range(2)]
    text = ''.join(s.rstrip() + '\n' for h in headers for s in h.tostring(sep='\n').splitlines() if s.strip())
    assert text == (DATA / 'dv.hdr').read_text()
    table = headers[1]
    assert table['TTYPE9'] == 'MODEL_INIT' and table['NAXIS1'] == 44
    dtype = np.dtype([('time', '>f8'), ('unused', 'V28'), ('model', '>f4'), ('white', '>f4')])
    rows = np.frombuffer(stream.getbuffer(), dtype=dtype, offset=stream.tell(), count=table['NAXIS2'])
    x = (rows['time'] - (table['TEPOCH'] + table['TPERIOD'])) * 24
    keep = abs(x) < 4.
    samples = np.column_stack((x[keep], -rows['model'][keep].astype(float) * 1000))
    expected = np.loadtxt(DATA / 'dv_model.csv', delimiter=',', skiprows=1)
    np.testing.assert_allclose(samples, expected, atol=1e-9)


def pixels():
    meta = json.loads((DATA / 'pixels.json').read_text())
    pieces = []
    for section in meta['ranges']:
        start, end = section['first'], section['last']
        with requests.get(meta['url'], headers={'Range':f'bytes={start}-{end}'}, stream=True, timeout=60) as r:
            assert r.status_code == 206
            content = r.raw.read(end - start + 1)
        require_digest(content, section)
        pieces.append(content)
    header, aperture, body = pieces
    f = io.BytesIO(header)
    assert int(fits.Header.fromfile(f)['TICID']) == 279727635
    tab = fits.Header.fromfile(f)
    assert (tab['NAXIS1'], tab['TFORM5']) == (2448, '121E')
    g = io.BytesIO(aperture)
    ap = fits.Header.fromfile(g)
    mask = np.frombuffer(aperture, dtype='>i4', count=121, offset=g.tell()).reshape(11, 11)
    dtype = np.dtype([('t','>f8'), ('off','>f4'), ('cad','>i4'), ('counts','>i4',(11,11)),
                      ('flux','>f4',(11,11)), ('err','>f4',(11,11)), ('bkg','>f4',(11,11)),
                      ('ebkg','>f4',(11,11)), ('q','>i4'), ('x','>f4'), ('y','>f4')])
    table = np.frombuffer(body, dtype=dtype)
    with np.load(DATA / 'pixels.npz') as d:
        for k in d.files:
            np.testing.assert_array_equal(mask if k == 'mask' else table[k], d[k])
    for k, v in meta['aperture'].items():
        assert ap[k] == v


if __name__ == '__main__':
    names = sorted(k for k in SOURCES if k.startswith(('qlp', 'spoc'))) + ['dv', 'pixels']
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('keys', nargs='*', help='Optional subset of ' + ' '.join(names))
    args = parser.parse_args()
    for key in args.keys or names:
        if key not in names:
            parser.error(f'Unknown product {key}')
        if key == 'dv':
            dv()
        elif key == 'pixels':
            pixels()
        else:
            lightcurve(key)
        print(f'{key} matches', flush=True)
