"""Repeat the injection check with the archive's fitted transit shape."""
import numpy as np
from analysis import load, write, DATA, EPOCH, PERIOD, CROWD, S, C

hx, model = np.loadtxt(DATA / 'dv_model.csv', delimiter=',', skiprows=1).T
output = []
for sector, cycle in [(28, -8), (88, 0), (96, 1)]:
    for series in (S, C):
        times, flux = load(sector, series)
        x = (times - (EPOCH + cycle * PERIOD)) * 24
        cadence = np.median(np.diff(x))
        factor = CROWD[sector] if series == S else 1.
        def evaluate(center):
            in_event = abs(x-center) < 2.
            after = (x-center > 6.5) & (x-center < 14.5)
            if in_event.sum() * cadence <= 3.5 or after.sum() * cadence <= 7.:
                return None
            observed = flux[in_event] / np.mean(flux[after])
            dip = factor * np.interp(x[in_event]-center, hx, model)
            return 1000*(1-np.mean(observed)), 1000*(1-np.mean(observed*(1-dip/1000))), np.mean(dip)
        observed, _, expected = evaluate(0.)
        grid = np.arange(np.ceil(x.min()*2), np.floor(x.max()*2)+1)/2
        values = [evaluate(at) for at in grid if abs(at) >= 30]
        original, injected, _ = np.array([v for v in values if v is not None]).T
        p99 = np.quantile(original, .99)
        output.append(dict(sector=sector, series=series, center_btjd=round(EPOCH+cycle*PERIOD, 9),
                           observed_ppt=round(observed, 5), expected_ppt=round(expected, 5),
                           controls=len(original), control_p99=round(p99, 5),
                           injected_p01=round(np.quantile(injected, .01), 5),
                           injected_p50=round(np.median(injected), 5),
                           recovered_above_p99=int((injected > p99).sum()),
                           injected_at_or_below_observed=int((injected <= observed).sum())))
write('model_check.csv', output)
