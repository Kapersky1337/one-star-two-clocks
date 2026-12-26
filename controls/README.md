# Could another star’s simultaneous dip point to a spacecraft effect?

TIC 218977148 dimmed near the third event of TIC 279727635. We compared both stars and 46 controls in the same 120 two-minute TESS exposures. **None of the 24 comparison stars on the detector of TIC 279727635 dimmed by as much as one part per thousand in aperture flux.** TIC 279727635 dimmed by 4.305 parts per thousand. This argues against a common detector-wide dip of comparable size. It leaves local artifacts, blends and eclipsing binaries open.

| Camera / CCD | Series | Target drop (ppt) | Controls | Median (ppt) | Largest drop (ppt) |
|---|---|---:|---:|---:|---:|
| 3 / 4 · TIC 279727635 | Aperture | 4.305 | 24 | 0.222 | 0.962 |
| 3 / 4 · TIC 279727635 | Corrected | 4.194 | 24 | −0.013 | 0.901 |
| 1 / 1 · TIC 218977148 | Aperture | 5.049 | 22 | 1.196 | 20.745 |
| 1 / 1 · TIC 218977148 | Corrected | 5.817 | 22 | 0.259 | 20.595 |

The targets are 48.09° apart. The [hourly comparison](hourly.csv) shows different shapes. Three hours before the center, TIC 218977148 is already 6.6 ppt fainter in corrected flux, while TIC 279727635 is about 0.7 ppt brighter. Three hours later the first still shows a 2.4 ppt drop while the second is about 0.9 ppt brighter. Several stars on Camera 1 also have large changes. This check cannot identify the cause of the event on that detector.

## How the comparison works

We took up to the nearest 24 other [Sector 96 two-minute targets](https://tess.mit.edu/public/target_lists/2m/all_targets_S096_v1.csv) on the same camera and CCD with catalog TESS magnitudes from 11.5 to 13.5 inclusive. Selection used only the target list. No controls were removed for variability. Camera 1 / CCD 1 supplied 22 other stars. We used the targeted SPOC products so that all series could be matched by exact spacecraft frame. Barycentric timestamps differ by sky position.

The center is BTJD 3910.692248571429 on the time axis of TIC 279727635. Central TESS cadences 1931870 through 1931989 cover four hours. We use the mean at hours +6.5 to +14.5 as reference and express 1 minus the ratio of the core to reference means in parts per thousand. Positive means dimmer. With the average of matching left and right reference intervals, TIC 279727635 gives 4.356 ppt in aperture flux against a maximum of 0.839 ppt across controls. The background estimate changes by 0.178 electrons/s versus a 5.195 electrons/s aperture change. Background estimates alone cannot rule out processing effects.

## Quality and gaps

Both targets have 1,440 consecutive exposures with QUALITY equal to zero in ±24 hours. The [NASA Sector 96 notes](https://archive.stsci.edu/missions/tess/doc/tess_drn/tess_sector_96_drn131_v01.pdf) describe scattered light and momentum dumps. This interval sits within observing segment 199a, well away from its downlinks. The [aperture warning list](https://heasarc.gsfc.nasa.gov/docs/tess/sector_96_star_list.html) contains neither target. Quality flags cannot identify every systematic.

## Reproduce

Use the [parent requirements](../requirements.txt) and run the commands below from this directory. The first command downloads a 307,200-byte range per NASA SPOC file, about 15 MB total, and records its SHA-256 digest. The second rechecks the two target slices by digest. No credentials are needed.

```sh
python3 check_detector.py
python3 pair.py
```

The [comparison table](comparisons.csv) includes every selected target, number of retained measurements, signed contrasts, and range digest. Counts describe this sample. They do not imply a detection significance.

## Did the camera blink?

[Full-size graphic](twenty-five.png) · [Scalable plot](twenty-five.svg) · [Every plotted value](traces.csv)

The 25 traces show the same 24 hours of Sector 96 aperture photometry, centered at BTJD 3910.69224857 (23 August 2025 at 04:37 TDB to the nearest minute, barycentric time). The center was computed from the two published events assuming seven intervening orbital intervals and 16 further intervals. The choice of intervals is retrospective. The orange row is TIC 279727635. The controls run from largest to smallest positive half-hour excursion, with a gap in the middle for the target. All vertical offsets are for layout. The scale is common to all rows, 5.55 SVG units per part per thousand. Brighter is higher.

Dots and straight segments connect 30-minute bin means. A thin glow follows the same lines. The four-hour comparisons at right use the original two-minute observations and a reference that extends beyond the plotted window. Some individual traces vary strongly. The test is specifically about a common downward shift in the middle four hours. The data cannot identify the cause of any individual dip.

Run `python3 traces.py` in this folder to redownload the prefixes, check all 25 digests and mean drops and export the 1,200 rows. Run `python3 atlas.py` offline to redraw the SVG and verify the central averages against comparisons.csv. The PNG is a 1.5× browser rendering of the SVG. No sky image or synthetic exposure is used.

Graphic by Zeel Patel. Photometry from NASA TESS, SPOC via MAST. Original candidate by Hawthorn et al. (2024). See the [archive credits and references](../references.md).
