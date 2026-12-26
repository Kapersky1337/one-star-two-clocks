# The third dip of TIC 279727635.01

Independent archive analysis by Zeel Patel · 26 December 2026

A 2025 TESS dip falls within two minutes of a 111.63-day schedule derived from two earlier dips. An automated search paired the 2025 event with a different signal and returned 203.82 days. The longer schedule misses a well-covered 2020 window, and the earlier member of its pair depends strongly on how the flux is corrected. **The three-event interpretation favors 111.63 days. The object causing the dips remains unidentified.**

[Hawthorn and colleagues](https://doi.org/10.1093/mnras/stad3783) discovered the candidate. Their paper lists it as number 57. This analysis concerns which event times belong together. The public [community candidate record](https://exofop.ipac.caltech.edu/tess/target.php?id=279727635) had no period in the snapshot checked. Neither a discovery claim nor a claim of priority follows from that omission.

![Six light curves showing the competing event assignments](chart.svg)

## How the two schedules diverge

All times use BTJD, the barycentric Julian date in TDB minus 2,457,000. A drop of one part per thousand (ppt) means 0.1% less light.

| TESS sector | Fixed center, BTJD | What the data show |
|---|---:|---|
| 1 | 1343.226760 | Published first dip. The central four hours average 5.40 ppt below baseline in QLP aperture flux. |
| 30 | 2124.629300 | Published second dip. The same measure gives 5.54 ppt. |
| 96 | 3910.692249 | Both schedules coincide within 63 seconds. Two-minute aperture flux drops 4.30 ppt. |
| 88 | 3706.876213 | The longer schedule starts here. Corrected flux drops 3.83 ppt, while aperture flux is 1.08 ppt brighter than its reference. |
| 28 | 2076.353758 | Eight cycles before Sector 88, the longer schedule predicts an eclipse. The 10-minute aperture series covers all 24 central samples. The observed drop is −0.02 ppt. |

The first two dates are 781.40254 days apart. Seven cycles between them give 111.6289343 days. Extrapolating to cycle 23 places the next observed dip at BTJD 3910.692249. A separate fit to Sector 96 corrected flux puts its center **1.55 minutes earlier**, with 8.73 minutes of scatter from shifting fit residuals. The two-minute aperture fit is 0.41 minutes early and the full-frame fit is 1.59 minutes late. These are different reductions of the same exposure stream. The period was selected in a retrospective survey, so the agreement is descriptive and subject to selection.

A weighted line through three fitted times gives

    BTJD = 1343.230731 + 111.628788 × cycle

The internal scatter estimates are 0.00481 day on the epoch and 0.00037 day on the period. [summary.json](summary.json) includes the covariance. Three epochs leave one residual degree of freedom. Timing variations, detrending and source confusion could dominate those internal errors.

## The strongest test

The [SPOC data validation product](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2018206190142-s0001-s0096-0000000279727635-01071_dvt.fits) reports one automated threshold-crossing event. Its two modeled occurrences are separated by 203.8153069 days. This is an automated detection statistic. The data validation file's time span starts in Sector 88. Sector 28 offers a separate test outside that span.

Using the file's actual fitted transit shape and the archived crowding correction, the predicted four-hour mean loss in Sector 28 aperture flux is **3.72 ppt**. The measured −0.02 ppt is small relative to ordinary variation. Moving the prediction by up to a day either way in 15-minute steps produces no contrast above 1.05 ppt in 193 trials. All 808 well-covered control windows with the fitted shape added to their extracted flux exceed the unmodified same-sector 99th-percentile contrast. The corresponding figure in Sector 88 is 771 of 821. Windows overlap. This is a sensitivity experiment on extracted data, without rerunning the pipeline. No false-alarm probability follows.

In Sector 88, two-minute samples carry the scattered-light exclusion bit until about 2.55 hours before the fitted center. The corrected-flux dip lies at that boundary. It is absent from both the usable two-minute aperture measurements and the separate QLP aperture reduction. Across 12 choices of core width and reference interval the two-minute contrast stays between −1.75 and −0.53 ppt in aperture flux and between +3.09 and +4.03 ppt after correction. The correction sensitivity weakens the proposed pairing. The physical cause of the discrepancy is unresolved.

## Other explanations

- **Shorter periods.** We tested 781 integer subdivisions of the original gap that give periods of at least a day. Of 111 that land within an hour of the Sector 96 prediction, only seven cycles between the original events avoid additional well-covered shallow windows. Each of the other 110 choices has at least three such windows. This screen assumes similar eclipses on a fixed linear clock and exact input epochs. Its thresholds are diagnostic.
- **A second eclipse.** At half phase the three well-covered QLP tests range from −0.12 to +0.22 ppt. If the Sector 88 signal were a secondary at phase 0.17416 on the shorter schedule, its predicted repeats in Sectors 2 and 96 are also shallow. A faint or displaced secondary, eccentric orbit or grazing stellar eclipse remains possible.
- **A nearby star.** The strongest pixel in the Sector 96 difference image is in the target aperture. Within the six pipeline aperture pixels the difference centroid is 0.20 pixel from the baseline centroid. The 2 × 2 pixel box bracketing the Gaia position loses 4.55 ± 0.80 electrons per second. For the two other bright stars, at 60 and 81 arcseconds, the corresponding changes are −0.13 ± 0.33 and 0.00 ± 0.37. These are approximate block errors. Aperture truncation biases centroids toward the target. Unresolved companions remain possible. Gaia DR3 reports RUWE 1.36 and no published non-single-star solution for the target. That does not establish singleness.

The most useful next evidence would be a spatially resolved repeat at a future prediction, preferably in two filters, with nearby stars measured simultaneously. A well-covered missing return would challenge the interpretation. Spectroscopy could test a stellar companion.

## Reproduce

The included extracts suffice offline. See [references.md](references.md) for sources, filtering, model details and provenance. Python 3.14.7 was used. The pinned packages record that environment.

```sh
python3 -m pip install -r requirements.txt
python3 analysis.py
python3 exact_model.py
python3 field.py
python3 secondary.py
python3 chart.py
python3 check.py
```

Run `python3 fetch.py` separately to compare the extracts with the public FITS products over the network. It checks the source bytes and retained arrays without modifying the snapshots. For a quick subset use `python3 fetch.py dv spoc28 spoc96`. A changed source version triggers a verification failure.

| Files | Purpose |
|---|---|
| [curves.csv](curves.csv) · [depths.csv](depths.csv) | Half-hour means and fixed-window contrasts, including a triangular injection sensitivity check |
| [model_check.csv](model_check.csv) · [s28_shifts.csv](s28_shifts.csv) · [baseline_test.csv](baseline_test.csv) | Archive-model injections, timing offsets and reference-interval tests |
| [timing.csv](timing.csv) · [summary.json](summary.json) | Three-event fit, other reductions and geometry |
| [aliases.csv](aliases.csv) · [windows.csv](windows.csv) · [secondary.csv](secondary.csv) | Cycle counts tested, additional predicted windows and secondary-eclipse checks |
| [difference.csv](difference.csv) · [field.csv](field.csv) | Sector 96 pixel contrasts and Gaia-source checks |
| [data/sources.json](data/sources.json) · [data/pixels.json](data/pixels.json) | MAST source URLs, digest values, catalog queries and pixel byte ranges |

## A follow-up from Earth

[Open the interactive comparison](https://kapersky1337.github.io/one-star-two-clocks/). To reproduce [followup.csv](followup.csv), run `python3 visibility.py` after the timing fit. The script inverts the barycentric light-time correction for each site. It uses Astropy’s built-in ephemeris, geometric altitudes and the bundled Earth orientation table. Times are UTC truncated to minutes. Recheck clocks and coordinates before observing.

At the 4 March 2027 prediction, the Mackenzie Basin in New Zealand has a useful three-hour interval around nominal egress, 09:21–12:21 UTC. On 13 October 2027, New Zealand could cover ingress at 09:57–12:57 UTC and the Perth region could cover egress at 15:27–18:27 UTC. These edges assume a 5.5-hour event and can move. A complete observation needs out-of-event baseline. Poor weather, telescope sensitivity, blending, site access, actual duration and timing changes are beyond this calculation.

The screen uses six representative points, a five-minute cadence, target altitude at least 30°, solar altitude at most −18° and Moon separation at least 40° throughout each interval. Only three points represent [named observatories](https://lco.global/observatory/sites/). The others are regional examples. Neither [Sector 114](https://tess.mit.edu/observations/sector-114/) nor [Sector 116](https://tess.mit.edu/observations/sector-116/) has a planned camera center near this target for the March and April predictions.

Analysis and visual presentation by Zeel Patel. AI tools assisted the archive search, code, analysis and drafting. This study has not been independently reviewed by an astronomer.

## A second star at nearly the same time

The search also found a dip in TIC 218977148 at roughly the same time in Sector 96. The two stars are about 48° apart, on different cameras. They have different profiles. For TIC 279727635, the 4.305 ppt drop in aperture flux exceeds those of all 24 controls on its detector in the same 120 frames. A crowded field or a localized instrumental effect could still matter. See the [detector comparison](controls/README.md) for the selection, timing, plots in tabular form, and limits.

Similar primary and secondary eclipses could give a physical orbit twice the inferred recurrence interval. The event timings do not by themselves distinguish a planet from a binary.
