"""Draw figure.png from the tables in data/."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd

root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
r = pd.read_csv(f"{root}/data/recovered_stale_tois.csv"); h = pd.read_csv(f"{root}/data/validation_holdout.csv")
v = pd.read_csv(f"{root}/data/validation_sectors_99_109.csv"); v = v[v.stale_list]
blue, grey = "#2563a8", "#b8bdc6"
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "font.size": 10})
f, a = plt.subplots(1, 3, figsize=(15, 4.4), layout="constrained")
b = np.logspace(-2, 2, 41)
a[0].hist(r.catalog_err_2027jul_h, b, color=grey, label="TOI table"); a[0].hist(r.refit_err_2027jul_h, b, color=blue, label="this work")
a[0].set(xscale="log", xlabel="Transit-time uncertainty on 2027-07-01 (hours, 1 sigma)", ylabel="Unconfirmed TOIs", title=f"{len(r)} TOIs with stale ephemerides")
b = np.linspace(-8, 8, 65); x = np.linspace(-8, 8, 300)
a[1].hist(h.pull.clip(-8, 8), b, density=True, color=blue); a[1].plot(x, np.exp(-x**2 / 2) / np.sqrt(2 * np.pi), "k", lw=1.3, label="unit Gaussian")
a[1].set(xlabel="(observed - predicted) / sigma, Sectors 71-98", ylabel="Density", title=f"Hold-out test, {len(h):,} TOIs")
b = np.linspace(-5, 5, 41)
for c, col, lab in (("observed_minus_catalog_h", grey, "TOI table"), ("observed_minus_ours_h", blue, "this work")):
    ok = v["catalog_ok" if "catalog" in c else "ours_ok"].sum()
    a[2].hist((v[c] / (v.duration_h / 2)).clip(-5, 5), b, color=col, label=f"{lab}: {ok} of {len(v)} within half a duration")
a[2].set(xlabel="(observed - predicted) / half duration, Sectors 99-109", ylabel="TOIs", title="New sectors, measured by lost-transits", ylim=(0, 125))
for q in a:
    q.legend(frameon=False, fontsize=9)
f.savefig(f"{root}/figure.png", dpi=110)
