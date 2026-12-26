"""Check the reported numerical conclusions against the generated tables."""
import csv
import json
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np

ROOT = Path(__file__).resolve().parent

def read(stem):
    with (ROOT / f'{stem}.csv').open() as handle:
        return list(csv.DictReader(handle))

summary = json.loads((ROOT / 'summary.json').read_text())
assert len(list((ROOT/'data').glob('qlp*.npz'))) == 14
assert abs(summary['prediction_btjd'] - summary['tce_s96_btjd']) * 86400 < 63
assert summary['difference_image']['separation_px'] < .21
assert summary['remaining_cycle_counts'] == [7]
assert np.isclose(summary['refit']['period_days'], 111.628788, atol=.000005, rtol=0)
assert np.isclose(summary['refit']['period_scatter_days'], .00037, atol=.00001, rtol=0)
assert len(read('aliases')) == 781
options = [r for r in read('aliases') if abs(float(r['offset_to_s96_h'])) < 1]
assert len(options) == 111
assert min(int(r['shallow_windows']) for r in options if r['n'] != '7') == 3
assert len(read('s28_shifts')) == 386
assert max(float(r['drop_ppt']) for r in read('s28_shifts')) < 1.05
for s, count, recovered in [('28', 808, 808), ('88', 821, 771)]:
    match = next(r for r in read('model_check') if r['sector'] == s and r['series'] == 'SPOC_SAP')
    assert int(match['controls']) == count and int(match['recovered_above_p99']) == recovered
    assert float(match['observed_ppt']) < 0
    assert float(match['expected_ppt']) > 3.6
    assert int(match['injected_at_or_below_observed']) == 0
for s, series, sign in [('88', 'SPOC_SAP', -1), ('88', 'SPOC_PDC', 1), ('96', 'SPOC_SAP', 1)]:
    depths = [float(r['drop_ppt']) for r in read('baseline_test') if r['sector'] == s and r['series'] == series]
    assert len(depths) == 12 and min(sign * d for d in depths) > .5
assert len(read('difference')) == 121
assert float(read('field')[0]['core_deficit_eps']) > 4
assert len(read('timing')) == 5
assert len([r for r in read('secondary') if r['test']=='half' and r['series']=='QLP_SAP' and r['drop_ppt']]) == 3
assert ET.parse(ROOT / 'chart.svg').getroot().tag.endswith('svg')
print('All numerical checks passed.')
