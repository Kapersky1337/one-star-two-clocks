"""Reproduce the TIC 279727635 period comparison from the accompanying archive extracts."""
import csv
import json
import os
from pathlib import Path

for env in ('OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[env] = '1'

import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
FIRST = 1343.22676
SECOND = 2124.62930
P = (SECOND - FIRST) / 7
THIRD = FIRST + 23 * P
# The pipeline's third-sector projection differs by 63 seconds.
def header(key):
    line = next(line for line in (DATA / 'dv.hdr').read_text().splitlines() if line.startswith(key.ljust(8) + '='))
    return float(line.split('=')[1].split('/')[0])

EPOCH = header('TEPOCH')
PERIOD = header('TPERIOD')
DURATION = header('TDUR')
PEAK = header('TDEPTH') / 1000
CENTERS = {1: FIRST, 30: SECOND, 96: THIRD, 28: EPOCH - 8 * PERIOD, 88: EPOCH}
Q, S, C = 'QLP_SAP', 'SPOC_SAP', 'SPOC_PDC'
CROWD = {28: .97674567, 88: .96731186, 96: .97329897}
SECTORS = sorted(int(p.stem[3:]) for p in DATA.glob('qlp*.npz'))


def write(path, rows):
    with (ROOT / path).open('w', newline='') as output:
        table = csv.DictWriter(output, fieldnames=list(rows[0]), lineterminator='\n')
        table.writeheader()
        table.writerows(rows)


def load(sector, series):
    prefix = 'qlp' if series == Q else 'spoc'
    with np.load(DATA / f'{prefix}{sector}.npz') as d:
        time = d['TIME']
        flux = d['PDCSAP_FLUX' if series == C else 'SAP_FLUX'].astype(float)
        keep = (d['QUALITY'] == 0) & np.isfinite(time) & np.isfinite(flux)
    return time[keep], flux[keep]


def contrast(x, flux, limit=2):
    core = abs(x) < limit
    ref = (x > 6.5) & (x < 14.5)
    baseline = np.mean(flux[ref])
    drop = (1 - np.mean(flux[core]) / baseline) * 1000
    return drop, core, ref, baseline


def collect():
    curves, tests, checks = [], [], []
    for sector, center in sorted(CENTERS.items()):
        for series in ([Q] if sector in (1, 30) else [Q, S, C]):
            t, f = load(sector, series)
            x = (t - center) * 24
            drop, core, ref, base = contrast(x, f)
            y = (f / base - 1) * 1000
            for start in np.arange(-9, 9, .5):
                window = (x >= start) & (x < start + .5)
                n = int(window.sum())
                if n:
                    sem = np.std(y[window], ddof=1) / np.sqrt(n) if n > 1 else None
                    curves.append(dict(sector=sector, series=series, center_btjd=round(center, 9),
                                       hours=start + .25, flux_ppt=round(np.mean(y[window]), 5),
                                       sem_ppt=round(sem, 5) if n > 1 else '', n=n))
            # Same filter applied every 30 minutes outside the event neighborhood.
            cadence = np.median(np.diff(x))
            grid = np.arange(np.ceil(x.min() * 2), np.floor(x.max() * 2) + 1) / 2
            grid = grid[abs(grid) >= 30]
            a, b, c, d = [np.searchsorted(x, grid + h) for h in (-2, 2, 6.5, 14.5)]
            good = ((b - a) * cadence > 3.5) & ((d - c) * cadence > 7)
            a, b, c, d = [v[good] for v in (a, b, c, d)]
            total = np.r_[0, np.cumsum(f)]
            inner = (total[b] - total[a]) / (b - a)
            outer = (total[d] - total[c]) / (d - c)
            noise = (1 - inner / outer) * 1000
            # Triangular proxy using the archive peak, full width and half-width ingress.
            scale = CROWD[sector] if series == S else 1.
            def inject(u, v, time):
                idx = np.arange(u, v)
                weight = np.maximum(0., 1 - abs(x[idx] - time) / (.5 * DURATION))
                return np.mean(f[idx] * (1 - PEAK * scale * weight / 1000))
            recovered = (1 - np.array([inject(u, v, z) for u, v, z in zip(a, b, grid[good])]) / outer) * 1000
            threshold = np.quantile(noise, .99)
            tests.append(dict(sector=sector, series=series, center_btjd=round(center, 9),
                              core_n=int(core.sum()), ref_n=int(ref.sum()), drop_ppt=round(drop, 5),
                              controls=len(noise), drop_rank_count=int((noise >= drop).sum()),
                              control_p01=round(np.quantile(noise, .01), 5),
                              control_p99=round(threshold, 5),
                              control_mad_sigma=round(1.4826 * np.median(abs(noise - np.median(noise))), 5),
                              injected_peak=round(PEAK * scale, 5),
                              injected_p01=round(np.quantile(recovered, .01), 5),
                              injected_p50=round(np.median(recovered), 5),
                              recovered_above_p99=int((recovered > threshold).sum()),
                              injected_at_or_below_observed=int((recovered <= drop).sum())))
            if sector in (88, 96, 28):
                for l, r in [(4, 10), (6.5, 14.5), (10, 16), (12, 20)]:
                    ctrl = (x > l) & (x < r)
                    for width in (1.5, 2, 2.5):
                        inside = abs(x) < width
                        checks.append(dict(sector=sector, series=series, halfwidth_h=width,
                                           reference_from_h=l, reference_to_h=r,
                                           core_n=inside.sum(), ref_n=ctrl.sum(),
                                           drop_ppt=round(1000 * (1 - np.mean(f[inside]) / np.mean(f[ctrl])), 5)))
    write('curves.csv', curves)
    write('depths.csv', tests)
    write('baseline_test.csv', checks)



def timing():
    """Fit flexible trapezoids. Each timestamp has one vote in the final fit."""
    rng = np.random.default_rng(1412)
    entries = []
    for sector, series, used in [(1, Q, True), (30, Q, True), (96, Q, False),
                                 (96, C, True), (96, S, False)]:
        center = CENTERS[sector]
        t, f = load(sector, series)
        use = abs(t - center) < .75
        x = (t[use] - center) * 24
        exposure = np.median(np.diff(x))
        y = (f[use] / np.median(f[use]) - 1) * 1000
        sx = x[:, None] + np.linspace(-.45, .45, 10)[None, :] * exposure
        limits = ([-5, -1, -1.6, 1.5, .05, 1], [5, 1, 1.6, 5.8, 1, 14])
        outside = y[abs(x) > 5]
        sigma = 1.4826 * np.median(abs(outside - np.median(outside)))

        def model(params):
            bias, slope, tc, half, fraction, depth = params
            transit = np.clip((half - abs(sx - tc)) / (half * fraction), 0, 1).mean(axis=1)
            return bias + slope * x - depth * transit

        def solve(flux, guess):
            fit = least_squares(lambda p: model(p) - flux, guess, bounds=limits,
                                loss='soft_l1', f_scale=1.5 * sigma, ftol=1e-7, xtol=1e-7)
            if not fit.success:
                raise ArithmeticError(fit.message)
            return fit.x

        p = solve(y, [0., 0., 0., 2.8, .7, 7])
        mu = model(p)
        shifts = rng.choice(len(x), size=min(len(x), 400), replace=False)
        draws = [solve(mu + np.roll(y - mu, k), p)[2] for k in shifts]
        entries.append(dict(sector=sector, series=series, used=int(used),
                            cycle={1: 0, 30: 7, 96: 23}[sector],
                            center_btjd=round(center, 9), fitted_btjd=round(center + p[2] / 24, 9),
                            offset_min=round(60 * p[2], 5), scatter_min=round(np.std(draws) * 60, 5),
                            n_shifts=len(shifts), duration_h=round(p[3] * 2, 4),
                            ingress_fraction_of_halfwidth=round(p[4], 5), peak_ppt=round(p[5], 5)))
    write('timing.csv', entries)
    chosen = [r for r in entries if r['used']]
    design = np.array([[1., r['cycle']] for r in chosen])
    y = np.array([r['fitted_btjd'] for r in chosen])
    precision = np.diag([(1440 / r['scatter_min']) ** 2 for r in chosen])
    cov = np.linalg.inv(design.T @ precision @ design)
    pars = cov @ design.T @ precision @ y
    return dict(epoch_btjd=pars[0], period_days=pars[1],
                epoch_scatter_days=np.sqrt(cov[0, 0]), period_scatter_days=np.sqrt(cov[1, 1]),
                covariance_days2=cov.tolist(), residuals_min=((y - design @ pars) * 1440).tolist())


def aliases():
    """Compare every integer cycle count giving period >= 1 d, with the same primary timing."""
    rows = []
    tests = []
    loaded = {s: load(s, Q) for s in SECTORS}
    for n in range(1, int(SECOND - FIRST) + 1):
        p = (SECOND - FIRST) / n
        k = int(round((THIRD - FIRST) / p))
        delta = (FIRST + k * p - THIRD) * 24
        row = dict(n=n, period_days=round(p, 9), cycle_to_s96=k, offset_to_s96_h=round(delta, 4),
                   additional_windows=0, shallow_windows=0, shallow_example_btjd='', example_sector='')
        if abs(delta) < 1:
            for s, (t, f) in loaded.items():
                cadence = np.median(np.diff(t)) * 24
                for j in range(int(np.ceil((t.min() - FIRST) / p)), int(np.floor((t.max() - FIRST) / p)) + 1):
                    if j in (0, n, k):
                        continue
                    center = FIRST + j * p
                    x = (t - center) * 24
                    core = abs(x) < 2
                    left = (x > -10) & (x < -4)
                    right = (x > 4) & (x < 10)
                    if core.sum() * cadence < 3.4 or min(left.sum(), right.sum()) * cadence < 5:
                        continue
                    base = (np.mean(f[left]) + np.mean(f[right])) / 2
                    drop = (1 - np.mean(f[core]) / base) * 1000
                    row['additional_windows'] += 1
                    if abs(drop) < 1.5:
                        row['shallow_windows'] += 1
                        if row['shallow_example_btjd'] == '':
                            row['shallow_example_btjd'] = round(center, 7)
                            row['example_sector'] = s
                    tests.append(dict(n=n, sector=s, prediction_btjd=round(center, 7),
                                      drop_ppt=round(drop, 5), ncore=int(core.sum()),
                                      nleft=int(left.sum()), nright=int(right.sum())))
        rows.append(row)
    write('aliases.csv', rows)
    write('windows.csv', tests)
    return [r['n'] for r in rows if abs(r['offset_to_s96_h']) < 1 and not r['shallow_windows']]


def stress():
    rows = []
    for series in (S, C):
        t, f = load(28, series)
        for shift in np.arange(-24, 24.01, .25):
            drop, core, ref, _ = contrast((t - CENTERS[28]) * 24 - shift, f)
            assert core.sum() >= 21 and ref.sum() >= 42
            rows.append(dict(series=series, shift_h=shift, core_n=int(core.sum()), ref_n=int(ref.sum()),
                             drop_ppt=round(drop, 6)))
    write('s28_shifts.csv', rows)


def pixels():
    with np.load(DATA / 'pixels.npz') as d:
        x = (d['t'] - THIRD) * 24
        f = d['flux'].astype(float)
        ok = d['q'] == 0
        aperture = (d['mask'] & 2) != 0
    base = np.nanmean(f[ok & (abs(x) > 4) & (abs(x) < 11)], axis=0)
    deficit = base - np.nanmean(f[ok & (abs(x) < 2)], axis=0)
    yy, xx = np.indices(deficit.shape)
    def centroid(field):
        return np.array([np.average(axis[aperture], weights=field[aperture]) for axis in (xx, yy)])
    baseline_xy, diff_xy = centroid(base), centroid(deficit)
    write('difference.csv', [dict(column=j, row=i, selected=int(aperture[i, j]),
                                  baseline_eps=round(base[i, j], 5), deficit_eps=round(deficit[i, j], 5))
                             for i, j in np.ndindex(base.shape)])
    return dict(aperture_pixels=int(aperture.sum()), baseline_xy=baseline_xy.tolist(),
                difference_xy=diff_xy.tolist(), separation_px=np.linalg.norm(baseline_xy - diff_xy),
                strongest_pixel_xy=[int(v) for v in np.unravel_index(np.argmax(deficit), deficit.shape)[::-1]])


if __name__ == '__main__':
    collect()
    stress()
    results = dict(hawthorn_btjd=[FIRST, SECOND], prediction_period_days=P, prediction_btjd=THIRD,
                   tce_epoch_btjd=EPOCH, tce_period_days=PERIOD, tce_duration_h=DURATION,
                   tce_peak_ppt=PEAK, tce_s28_btjd=CENTERS[28], tce_s96_btjd=EPOCH+PERIOD,
                   difference_image=pixels(), remaining_cycle_counts=aliases(), refit=timing())
    (ROOT / 'summary.json').write_text(json.dumps(results, indent=2) + '\n')
    print(json.dumps(results, indent=2))
