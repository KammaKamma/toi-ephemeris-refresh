"""Known QLP barycentric time-stamp errors (S14, S15, S80).

error_s() and its helpers are taken unchanged from AutoTTV (Shporer & Drori 2026, https://github.com/shporer/autottv),
MIT License, Copyright (c) 2026 Avi Shporer and Iddo Drori; full licence text in LICENSE-AutoTTV.txt.
"""
import numpy as np


def _astropy():
    from astropy.time import Time
    from astropy.coordinates import get_body_barycentric
    import astropy.units as u
    import astropy.constants as const
    return Time, get_body_barycentric, u, const


def earth_bary(jd):
    Time, get_body_barycentric, u, _ = _astropy()
    p = get_body_barycentric('earth', Time(np.atleast_1d(np.asarray(jd, float)), format='jd', scale='tdb'))
    return np.stack([p.x.to_value(u.AU), p.y.to_value(u.AU), p.z.to_value(u.AU)], -1)


EPS = np.radians(84381.406 / 3600)                       # J2000 obliquity (IAU 2006)


def to_ecl(v):
    return np.stack([v[..., 0], v[..., 1] * np.cos(EPS) + v[..., 2] * np.sin(EPS),
                     -v[..., 1] * np.sin(EPS) + v[..., 2] * np.cos(EPS)], -1)


def unit(ra, dec):
    ra, de = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)], -1)


def error_s(model, jd, ra, dec):
    """QLP time minus true BJD_TDB (seconds) for error `model` at times `jd` (BJD), star at (ra, dec) in degrees."""
    _, _, u, const = _astropy()
    au_s = float((1 * u.AU / const.c).to(u.s).value)   # 499.004784 s
    r = earth_bary(jd)
    re = to_ecl(r)
    if model == 's1415':
        ru = np.stack([re[..., 1], re[..., 2], np.zeros(re.shape[:-1])], -1)
    elif model == 's7479':
        ru = re
    else:
        raise ValueError(f'unknown QLP error model {model!r}')
    return np.sum((ru - r) * unit(ra, dec), -1) * au_s


