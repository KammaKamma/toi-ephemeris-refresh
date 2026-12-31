# TOI Ephemeris Refresh

Re-fitted transit ephemerides for TESS Objects of Interest (TOIs), using all MIT Quick-Look Pipeline (QLP) light curves from TESS Sectors 1-98, plus the code that made them.

**Why.** A transit prediction gets worse with time. For 825 of the unconfirmed TOIs we could measure, the ephemeris in the public TOI table has a 1-sigma timing error above 1 hour by mid-2027, so a ground-based or JWST/CHEOPS observer could miss the transit. In many cases TESS has re-observed the star since the table entry was made.

**Result.** For **577 unconfirmed TOIs** (501 PC, 76 APC) the predicted error on 2027-07-01 drops from more than 1 h to less than 30 min (median 4.7 h to 6.4 min). For 80 % of them the refreshed mid-transit differs from the catalogue prediction by more than half a transit duration. Overall, 4,727 unconfirmed TOIs have a usable refreshed ephemeris.

**Independent check.** TESS Sectors 99-109 are not in these fits. Transit times measured there by a separate project ([lost-transits](https://github.com/FelipeBeltranING/lost-transits)) fall within half a transit duration of our prediction for 133 of 134 stale TOIs. The TOI table manages 41 of the same 134. The one miss, TOI-7912.01, has been taken off the list.

![Stale ephemerides and hold-out test](figure.png)

## Related work
Two earlier public datasets cover much of the same ground. Please look at them too.
- **lost-transits** (FelipeBeltranING, 30 December 2026, doi:10.5281/zenodo.25645509): refitted ephemerides for 1,242 TOIs whose transits will be lost by 2030, with sectors up to 109. It contains 509 of our 577.
- **AutoTTV** (Shporer & Drori 2026, doi:10.3847/1538-4365/aec1e2): individual transit times. It contains 382 of our 577.

23 of the 577 are in neither. What this repository adds is a second, separately written fit of the same objects, refreshed ephemerides for 4,727 unconfirmed TOIs in total, and the comparison between the two catalogues. For the 483 TOIs fitted by both, the predicted times for July 2027 differ by 3.0 minutes in the median. 11 differ by more than a quarter of the transit duration (`agree = False` in `data/comparison_lost_transits.csv`); treat those with care.

## Files
| File | Content |
|---|---|
| `data/toi_ephemerides.csv` | All 6,730 TOIs processed (every TOI not marked FP/FA on 2026-12-23), old and new ephemeris, quality tier, flags |
| `data/recovered_stale_tois.csv` | The 577 TOIs described above |
| `data/comparison_lost_transits.csv` | Our mid-transit times against lost-transits, 483 TOIs |
| `data/validation_*.csv` | Per-object results of the checks below |
| `code/` | `fetch.py` (download), `run.py` + `ephem.py` (fit), `predict.py` (list upcoming transits), `qlp_time_fix.py`, `compare_lost_transits.py`, `figure.py` |

Quick use: `python code/predict.py 6699.01 --start 2027-07-01 --days 30`

Re-fit: `pip install -r code/requirements.txt`, download the ExoFOP TOI table as `toi.csv`, then
`python code/fetch.py --toi-table toi.csv --out lc --toi 6699.01` and `python code/run.py --toi-table toi.csv --lc lc --out fits.jsonl --toi 6699.01`.

## Method
1. QLP detrended flux, quality-flagged cadences removed, binned to 10 min; the edges of each data segment are dropped. QLP barycentric time-stamp errors in Sectors 14, 15 and 80 are corrected with the function published in AutoTTV (Shporer & Drori 2026).
2. Transits of other TOIs of the same star are masked.
3. Box search in a narrow period/epoch window around the catalogue ephemeris, coherently over all sectors. The window is the larger of 6 catalogue sigma and the drift allowed by the catalogue's own time span.
4. Trapezoid fit (epoch, period, depth, duration, ingress) with a local linear baseline per transit. Errors are scaled by a red-noise factor (`red_noise_beta`).
5. The best competing period alias gives `delta_chi2_alias`.

## Columns that need explanation
- `tier`: 1 = SNR >= 7, `delta_chi2_alias` > 30, and the transit is seen at SNR >= 3 in at least two sectors, two or more sectors apart. 2 = same cuts but not confirmed in separate sectors. 0 = no usable refit (new-ephemeris columns empty).
- `cov_t0_p`: covariance of epoch and period in d^2. Error after n orbits: sqrt(t0_err^2 + n^2 period_err^2 + 2 n cov).
- `offset_2027jul_h`: refreshed minus catalogue mid-transit time, propagated to 2027-07-01.
- `in_autottv`: TOI is in the AutoTTV sample, which publishes individual transit times.
- `flags`: `CATALOG_OFFSET` new and catalogue times disagree by > 5 sigma and > half a duration; `ALIAS_RISK` second-best period nearly as good; `FEW_TRANSITS` three or fewer, true period may be a fraction of the listed one; `ODD_EVEN` possible eclipsing binary; `SECONDARY` a dip half a period later, so either an eclipsing binary or a true period of half the listed value; `KNOWN_TTV` a linear ephemeris is not adequate; `MISSED_LATER` the strongest dip in the first sector measured after our data is not where we predict it (TOI-7912.01 and TOI-1097.02, see Checks).

## Checks
| Check | N | Result |
|---|---|---|
| Hold-out: fit on Sectors <= 70, predict transits in Sectors 71-98 | 3,795 | robust scatter of (observed - predicted)/sigma = 0.90; 1.9 % beyond 5 sigma |
| Same, only TOIs whose catalogue entry also ends by Sector 70 | 2,706 | 0.89; 1.6 % beyond 5 sigma |
| Published ephemerides (NASA Exoplanet Archive), propagated to 2027-07-01 | 1,149 | 0.90; median difference 3.1 min; 2.0 % beyond 5 sigma |
| Stress test: start values degraded to the errors of the stale TOIs | 1,578 | 5 wrong solutions (0.3 %) after the quality cuts |
| AutoTTV transit times (Shporer & Drori 2026), recovered list only | 382 | all agree within a quarter of the transit duration |
| Sectors 99-109, measured by lost-transits, stale TOIs | 134 | 133 within half a duration (TOI table: 41); median difference 2.1 min |
| Same, all tier 1 TOIs in that test | 182 | 180 within half a duration (TOI table: 58) |

The last check is the most independent one: different data, and dips picked by someone else's code at any phase. The TOIs in it were chosen by lost-transits, so it does not cover the whole list. In TOI-7912.01 the dips at our period are clear in Sectors 12, 66 and 93 (S/N 7 to 9) but the strongest dips in Sectors 100, 102 and 103 lie 6 to 7 hours away. It may not be a steady transit signal at all. In TOI-1097.02, a confirmed planet in a system with several planets, the strongest dip may belong to something else.

The error bars are slightly conservative for most objects, but about 2 % are more than 5 sigma off, so the tails are not Gaussian. Causes include transit-timing variations, aliases and blends. The stress test uses TOIs that already had a good solution. The literature and AutoTTV comparisons partly use the same TESS data, so they test the method, not the photometry.

## Limits
- **No new planets are claimed and no TOI is confirmed here.** Many TOIs will turn out to be false positives.
- Linear ephemerides only. Depths come from QLP detrended flux and are not corrected for dilution beyond what QLP does.
- Light curves end at Sector 98. lost-transits uses sectors up to 109 and is more recent for many TOIs.
- ExoFOP user uploads and individual papers were not searched for every TOI; a better ephemeris may exist for some.
- Not peer reviewed. The analysis and code were produced with the AI system Claude (Anthropic) under the direction of the author.

## Data sources and credit
TESS mission, QLP light curves (Huang et al. 2020, doi:10.17909/t9-r086-e880) from MAST; ExoFOP-TESS TOI table (doi:10.26134/ExoFOP5), downloaded 2026-12-23; NASA Exoplanet Archive; AutoTTV (Shporer & Drori 2026, data doi:10.5281/zenodo.21082325); lost-transits (FelipeBeltranING 2026, MIT licence); tess-point (Burke et al. 2020).
Licences: code MIT (`LICENSE`), data and figure CC BY 4.0 (`LICENSE-DATA.md`). `error_s()` in `qlp_time_fix.py` is MIT-licensed code by Shporer & Drori.

## Found a mistake?
Please open an issue. Corrections will be listed here with a date.
