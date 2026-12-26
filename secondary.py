"""Search two specific eclipse phases, without scanning phase for a favorable result."""
import numpy as np
from analysis import load, SECTORS, FIRST, EPOCH, P, Q, S, C, write

tests = []
for role, anchor in [('half', FIRST + P/2), ('s88', EPOCH)]:
    for sector in SECTORS:
        for series in ([Q, S, C] if sector in (28, 88, 96) else [Q]):
            t, f = load(sector, series)
            step = np.median(np.diff(t)) * 24
            j = round((np.median(t) - anchor)/P)
            center = anchor + j*P
            if not t.min() <= center <= t.max():
                continue
            x = (t-center)*24
            inside = abs(x) < 2
            before = (x > -10) & (x < -4)
            after = (x > 4) & (x < 10)
            valid = inside.sum()*step >= 3.4 and min(before.sum(), after.sum())*step >= 5
            depth = 1000*(1-2*f[inside].mean()/(f[before].mean()+f[after].mean())) if valid else None
            tests.append(dict(test=role, phase=round(((anchor-FIRST)/P) % 1, 7),
                              sector=sector, series=series, center_btjd=round(center, 9),
                              core_n=inside.sum(), before_n=before.sum(), after_n=after.sum(),
                              drop_ppt=round(depth, 5) if valid else ''))
write('secondary.csv', tests)
