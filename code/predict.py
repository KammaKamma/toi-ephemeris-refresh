"""Print upcoming transits of a TOI from the refreshed ephemerides.

Usage: python predict.py 943.01 --start 2027-07-01 --days 60 [--table ../data/toi_ephemerides.csv]
"""
import argparse, math, os
import pandas as pd
from astropy.time import Time

a = argparse.ArgumentParser(); a.add_argument("toi", type=float); a.add_argument("--start", default="2027-01-01")
a.add_argument("--days", type=float, default=30)
a.add_argument("--table", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "toi_ephemerides.csv"))
a = a.parse_args()
d = pd.read_csv(a.table); r = d[d.toi.round(2) == round(a.toi, 2)]
if r.empty or not r.iloc[0].tier in (1, 2):
    raise SystemExit("no usable refreshed ephemeris for this TOI")
r = r.iloc[0]
if isinstance(r["flags"], str):
    print("flags:", r["flags"])
s = Time(a.start).jd
n = math.ceil((s - r.t0_bjd_tdb) / r.period_d)
print("mid-transit [UTC at the barycentre, +-8.3 min light travel to Earth]   BJD_TDB        1-sigma [min]")
while (t := r.t0_bjd_tdb + n * r.period_d) < s + a.days:
    e = math.sqrt(max(r.t0_err_d ** 2 + (n * r.period_err_d) ** 2 + 2 * n * r.cov_t0_p, 0)) * 1440
    print(Time(t, format="jd", scale="tdb").utc.iso[:16], f"{t:.5f}  {e:.1f}"); n += 1
