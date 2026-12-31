"""Compare this catalogue with lost-transits (FelipeBeltranING, 2026, MIT licence, doi:10.5281/zenodo.25645509).

Usage: git clone https://github.com/FelipeBeltranING/lost-transits
       python code/compare_lost_transits.py lost-transits

1. Difference of the two refreshed mid-transit times on 2027-07-01, for every recovered TOI that both catalogues fitted.
2. Check with TESS Sectors 99-109, which are not in our fits. The dips were measured by lost-transits (blindtest/rehearsal.csv):
   strongest dip at any phase, for sectors expected to reach S/N 8. We only ask whether that dip lies within half a transit
   duration of our prediction. One vote per TOI: its first measured sector.
"""
import os, sys
import numpy as np, pandas as pd

lt = sys.argv[1]; data = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
key = lambda s: (s * 100).round().astype(int)
full = pd.read_csv(f"{data}/toi_ephemerides.csv"); rec = pd.read_csv(f"{data}/recovered_stale_tois.csv")
cat = pd.read_csv(f"{lt}/catalog.csv"); reh = pd.read_csv(f"{lt}/blindtest/rehearsal.csv")
for d in (full, rec, cat, reh):
    d["key"] = key(d.toi)

print(f"recovered TOIs also in lost-transits: {rec.key.isin(cat.key).sum()} of {len(rec)}")
new = ~rec.key.isin(cat.key) & ~rec.in_autottv
print(f"recovered TOIs in neither lost-transits nor AutoTTV: {new.sum()}")
m = rec.merge(cat[cat.new_period.notna()][["key", "status", "flags", "new_period", "new_t0_bjd", "sigma_t2030"]], on="key", suffixes=("", "_lt"))
a = m.t0_bjd_tdb + np.round((2461587.5 - m.t0_bjd_tdb) / m.period_d) * m.period_d
b = m.new_t0_bjd + np.round((a - m.new_t0_bjd) / m.new_period) * m.new_period
m["ours_minus_lost_transits_h"] = ((a - b) * 24).round(4)
m["agree"] = m.ours_minus_lost_transits_h.abs() < m.duration_h / 4
print(f"both fitted: {len(m)}; median difference {m.ours_minus_lost_transits_h.abs().median() * 60:.1f} min; "
      f"beyond a quarter of the duration: {(~m.agree).sum()}")
m = m.rename(columns=dict(status_lt="lost_transits_status", flags_lt="lost_transits_flags", new_period="lost_transits_period_d"))
m[["toi", "tic", "period_d", "lost_transits_period_d", "ours_minus_lost_transits_h", "duration_h", "agree", "lost_transits_status",
   "lost_transits_flags"]].to_csv(f"{data}/comparison_lost_transits.csv", index=False)

q = reh[(reh.sector >= 99) & reh.outcome.isin(["hit", "miss"])].sort_values(["key", "sector"]).drop_duplicates("key")
q = q.merge(full[full.tier == 1], on="key", suffixes=("", "_our"))
obs = q.t_pred_bjd + np.where(q.outcome == "hit", q.oc_min / 1440, q.offset_any_h / 24)
def delta(t0, p):
    return (obs - t0 - np.round((obs - t0) / p) * p) * 24
n = np.round((obs - q.t0_bjd_tdb) / q.period_d)
q["observed_minus_ours_h"] = delta(q.t0_bjd_tdb, q.period_d).round(4)
q["observed_minus_catalog_h"] = delta(q.catalog_epoch_bjd, q.catalog_period_d).round(4)
q["our_error_h"] = (np.sqrt((q.t0_err_d**2 + (n * q.period_err_d)**2 + 2 * n * q.cov_t0_p).clip(lower=0)) * 24).round(4)
q["measurement_error_h"] = (q.oc_err_min / 60).round(4)
q["stale_list"] = q.catalog_err_2027jul_h.gt(1) & q.refit_err_2027jul_h.lt(.5) & q.disposition.isin(["PC", "APC"])
q["ours_ok"] = q.observed_minus_ours_h.abs() < q.duration_h / 2
q["catalog_ok"] = q.observed_minus_catalog_h.abs() < q.duration_h / 2
q = q[obs.notna()]
q[["toi", "sector", "snr_any", "observed_minus_ours_h", "our_error_h", "measurement_error_h", "observed_minus_catalog_h", "duration_h",
   "stale_list", "ours_ok", "catalog_ok"]].to_csv(f"{data}/validation_sectors_99_109.csv", index=False)
for name, g in (("stale list", q[q.stale_list]), ("all tier 1", q)):
    ok = g[g.ours_ok]; z = ok.observed_minus_ours_h / np.hypot(ok.our_error_h, ok.measurement_error_h)
    print(f"Sectors 99-109, {name}: ours {g.ours_ok.sum()} of {len(g)}, TOI table {g.catalog_ok.sum()} of {len(g)}; "
          f"median |difference| {ok.observed_minus_ours_h.abs().median() * 60:.1f} min; 1.4826 median |z| {1.4826 * z.abs().median():.2f}; "
          f"misses {g[~g.ours_ok].toi.tolist()}")
