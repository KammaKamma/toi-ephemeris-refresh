"""Download QLP light curves (MIT Quick-Look Pipeline, MAST HLSP) from the public AWS mirror and bin them to 10 min.

Usage: python fetch.py --toi-table toi.csv --out lc [--toi 943.01 2361.01] [--threads 24]
toi.csv = ExoFOP-TESS TOI table (https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv)
"""
import argparse, os, concurrent.futures as cf
import numpy as np, pandas as pd, urllib3
from astropy.coordinates import SkyCoord

BASE = "https://stpubdata.s3.amazonaws.com/"
FM = {"D": ">f8", "J": ">i4", "E": ">f4", "K": ">i8", "I": ">i2", "B": "u1"}
LAST_SECTOR = 98
_proxy = os.environ.get("HTTPS_PROXY")
_kw = dict(maxsize=40, cert_reqs="CERT_REQUIRED")
if os.environ.get("SSL_CERT_FILE"):
    _kw["ca_certs"] = os.environ["SSL_CERT_FILE"]
POOL = urllib3.ProxyManager(_proxy, **_kw) if _proxy else urllib3.PoolManager(**_kw)


def get(tic, s):
    """Raw FITS bytes, or None if there is no QLP light curve for this star and sector."""
    t = f"{tic:016d}"
    v = "v02" if 74 <= s <= 79 else "v01"          # S74-79 were redelivered as v02 with corrected time stamps
    k = (f"mast/hlsp/qlp/s{s:04d}/{t[:4]}/{t[4:8]}/{t[8:12]}/{t[12:]}/"
         f"hlsp_qlp_tess_ffi_s{s:04d}-{t}_tess_{v}_llc.fits")
    for _ in range(4):
        try:
            r = POOL.request("GET", BASE + k, timeout=40)
        except urllib3.exceptions.HTTPError:
            continue
        if r.status == 200:
            return r.data
        if r.status in (403, 404):
            return None
    raise IOError(f"download failed: {k}")


def table(b):
    """Fast reader for the first binary table of a FITS file (scalar columns only)."""
    def hdr(o):
        h = {}
        while True:
            blk = b[o:o + 2880]; o += 2880
            for i in range(0, 2880, 80):
                c = blk[i:i + 80].decode("ascii", "replace")
                if c.startswith("END "):
                    return h, o
                if c[8:10] == "= ":
                    h[c[:8].strip()] = c[10:].split("/")[0].strip().strip("'").strip()
    _, o = hdr(0)
    h, o = hdr(o)
    dt = np.dtype([(h[f"TTYPE{i}"], FM[h[f"TFORM{i}"].replace("1", "")]) for i in range(1, int(h["TFIELDS"]) + 1)])
    return np.frombuffer(b, dt, int(h["NAXIS2"]), o)


def sector(tic, s):
    """(time [BTJD], relative flux - 1), quality-filtered, in 10-min bins; None if unavailable."""
    b = get(tic, s)
    if b is None:
        return None
    d = table(b)
    col = "DET_FLUX" if "DET_FLUX" in d.dtype.names else "KSPSAP_FLUX"
    t, f = d["TIME"].astype(float), d[col].astype(float)
    m = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(f)
    if m.sum() < 200:
        return None
    t, f = t[m], f[m]
    _, i = np.unique(np.floor(t * 144).astype(np.int64), return_inverse=True)
    n = np.bincount(i)
    if np.median(n) > 1.5:
        g = n >= .4 * np.median(n)
        t, f = (np.bincount(i, t) / n)[g], (np.bincount(i, f) / n)[g]
    return t, (f / np.median(f) - 1).astype("f4")


def star(tic, secs, out):
    p = f"{out}/{tic}.npz"
    if os.path.exists(p):
        return
    R = [(s, sector(tic, s)) for s in secs]
    R = [(s, x) for s, x in R if x is not None]
    np.savez(p, s=np.concatenate([np.full(len(x[0]), s, "i2") for s, x in R]) if R else [],
             t=np.concatenate([x[0] for _, x in R]) if R else [],
             f=np.concatenate([x[1] for _, x in R]) if R else [])


if __name__ == "__main__":
    from tess_stars2px import tess_stars2px_function_entry as s2p
    a = argparse.ArgumentParser(); a.add_argument("--toi-table", required=True); a.add_argument("--out", default="lc")
    a.add_argument("--toi", type=float, nargs="*"); a.add_argument("--threads", type=int, default=24); a = a.parse_args()
    t = pd.read_csv(a.toi_table, low_memory=False)
    t = t[~t["TFOPWG Disposition"].isin(["FP", "FA"])]
    if a.toi:
        t = t[t.TOI.round(2).isin([round(x, 2) for x in a.toi])]
    c = SkyCoord(t.RA, t.Dec, unit=("hourangle", "deg"))
    t = t.assign(ra=c.ra.deg, dec=c.dec.deg).drop_duplicates("TIC ID")
    o = s2p(t["TIC ID"].values, t.ra.values, t.dec.values)
    d = pd.DataFrame(dict(tic=o[0], s=o[3])); d = d[(d.s > 0) & (d.s <= LAST_SECTOR)].drop_duplicates()
    os.makedirs(a.out, exist_ok=True)
    with cf.ThreadPoolExecutor(a.threads) as ex:
        list(ex.map(lambda g: star(int(g[0]), sorted(g[1].s), a.out), d.groupby("tic")))
