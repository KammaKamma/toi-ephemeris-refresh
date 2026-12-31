"""Re-fit TOI ephemerides from downloaded QLP light curves.

Usage: python run.py --toi-table toi.csv --lc lc --out fits.jsonl [--toi 943.01 ...] [--max-sector 70] [--part 0 --parts 4]
--max-sector restricts the data, e.g. for a hold-out test against later sectors.
"""
import argparse, json, os
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import ephem as E

a = argparse.ArgumentParser(); a.add_argument("--toi-table", required=True); a.add_argument("--lc", default="lc")
a.add_argument("--out", default="fits.jsonl"); a.add_argument("--toi", type=float, nargs="*"); a.add_argument("--max-sector", type=int)
a.add_argument("--part", type=int, default=0); a.add_argument("--parts", type=int, default=1); a = a.parse_args()
t = pd.read_csv(a.toi_table, low_memory=False); t = t[~t["TFOPWG Disposition"].isin(["FP", "FA"])]
c = SkyCoord(t.RA, t.Dec, unit=("hourangle", "deg")); t = t.assign(ra=c.ra.deg, dec=c.dec.deg)
want = None if not a.toi else {round(x, 2) for x in a.toi}
with open(a.out, "w") as fo:
    for tic in sorted(t["TIC ID"].unique())[a.part::a.parts]:
        G = t[t["TIC ID"] == tic]
        if want and not want & set(G.TOI.round(2)):
            continue
        p = f"{a.lc}/{tic}.npz"
        D = E.load(p, G.ra.iloc[0], G.dec.iloc[0]) if os.path.exists(p) else None
        for _, r in G.iterrows():
            if want and round(r.TOI, 2) not in want:
                continue
            P, T0, du = r["Period (days)"], r["Epoch (BJD)"] - 2457000, r["Duration (hours)"] / 24
            o = dict(tic=int(tic), toi=float(r.TOI))
            if not (P > 0 and du > 0):
                o["status"] = "NOPERIOD"
            elif D is None:
                o["status"] = "NODATA"
            else:
                S = [int(x) for x in str(r.Sectors).split(",") if x.strip().isdigit()] or [1]
                eP, eT = r["Period (days) err"], r["Epoch (BJD) err"]
                eP, eT = (eP if eP > 0 else 1e-4 * P), (eT if eT > 0 else .005)
                m = np.ones(len(D[0]), bool) if a.max_sector is None else D[3] <= a.max_sector
                for _, k in G.iterrows():                       # mask the other candidates of the same star
                    Q = k["Period (days)"]
                    if k.TOI == r.TOI or not Q > 0 or abs(Q / P - 1) < .01:
                        continue
                    m &= np.abs((D[0] - (k["Epoch (BJD)"] - 2457000) + Q / 2) % Q - Q / 2) > .7 * k["Duration (hours)"] / 24
                o.update(E.fit([v[m] for v in D], P, T0, du, eP, eT, (max(S) - min(S) + 1) * 27.3))
                o["cat_smax"] = max(S)
            fo.write(json.dumps(o, default=float) + "\n")
