"""
Compound drought-heatwave events (CDHE) across Nigeria, 1981-2025
Paper 1: detection, sequencing (drought-led vs heat-led), trends and land-atmosphere coupling.

Input: the GeoTIFFs exported by gee_export_cdhe_nigeria.js (0.25 deg, 50 x 40 cells,
one band per day, NoData = -9999), all in one folder.

Usage:
    python cdhe_analysis.py --data /path/to/CDHE_Nigeria --out /path/to/results

Steps
  1. Load and stack each daily variable (1981-2025), apply Nigeria mask, quality report.
  2. Fill short gaps (<= 3 days, linear in time); report anything longer.
  3. Derived variables: Tmean, vapour pressure deficit (VPD), Hargreaves PET.
  4. Standardised indices by calendar day (1991-2020 baseline, 31-day window):
       STI  = standardised Tmax index
       SSMI = standardised root-zone soil moisture index
  5. Daily compound dry-hot index (SCDHI) per cell from a Frank copula:
       p = P(SM <= sm, T >= t) = u - C(u, v),  SCDHI = Phi^-1(p)   (more negative = more extreme)
  6. Event detection: SCDHI <= -1.645 (rarest 5% of baseline dry-hot states, after an empirical
     Kendall transform of the copula joint probability) on >= 3 consecutive days (1-day gaps bridged).
     Sensitivity: percentile definition (SM <= 20th pct and Tmax >= 90th pct).
  7. Event sequencing: drought-led, heat-led or concurrent, from which condition started first
     in the 30 days before onset.
  8. Annual series, Mann-Kendall (Hamed-Rao) + Sen's slope per cell, Benjamini-Hochberg FDR;
     1981-2002 vs 2003-2025 comparison.
  9. Land-atmosphere coupling: SM-Tmax and EF-Tmax anomaly correlations by season,
     and their change between 1981-2002 and 2003-2025.
 10. Zonal summaries for the six climate zones; GeoTIFF maps for ArcGIS Pro; CSV tables.
"""
import argparse
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)
import glob
import json
import os
import re

import numpy as np
import pandas as pd
import rasterio
from scipy import optimize, stats

try:
    import pymannkendall as mk
except ImportError:  # pragma: no cover
    mk = None

NODATA = -9999.0
GRID = (40, 50)   # rows, cols of the 0.25 deg grid (lat 14->4 N, lon 2.5->15 E)
VARS = ["tmax", "tmin", "td", "smrz", "ef", "pet", "pr"]
BASE = (1991, 2020)
ZONES = [  # name, lat_min, lat_max (same bands as the heatwave paper)
    ("Coastal Forest", 0.0, 5.5),
    ("Derived Savanna", 5.5, 7.0),
    ("Southern Guinea", 7.0, 8.5),
    ("Northern Guinea", 8.5, 10.5),
    ("Sudan", 10.5, 12.5),
    ("Sahel", 12.5, 20.0),
]


# ----------------------------------------------------------------------------- loading
def band_dates(src, start_year):
    """Dates from band descriptions like '19810101_tmax'; fall back to consecutive days."""
    out = []
    for d in src.descriptions:
        m = re.match(r"(\d{8})", d or "")
        out.append(pd.Timestamp(m.group(1)) if m else None)
    if any(x is None for x in out):
        out = list(pd.date_range(f"{start_year}-01-01", periods=src.count, freq="D"))
    return pd.DatetimeIndex(out)


def load_var(folder, name):
    files = sorted(glob.glob(os.path.join(folder, f"CDHE_{name}_*.tif")))
    if not files:
        raise FileNotFoundError(f"No files for {name} in {folder}")
    arrays, dates, profile = [], [], None
    for f in files:
        start_year = int(re.search(rf"CDHE_{name}_(\d{{4}})_", os.path.basename(f)).group(1))
        with rasterio.open(f) as src:
            a = src.read().astype("float32")[:, :GRID[0], :GRID[1]]   # trim edge row/col EE sometimes adds
            if a.shape[1:] != GRID:
                raise ValueError(f"{f} is {a.shape[1:]}, smaller than the {GRID} grid")
            a[a <= NODATA + 1] = np.nan
            arrays.append(a)
            dates.append(band_dates(src, start_year))
            if profile is None:
                profile = src.profile.copy()
                profile.update(height=GRID[0], width=GRID[1])
    arr = np.concatenate(arrays, axis=0)
    idx = dates[0].append(dates[1:]) if len(dates) > 1 else dates[0]
    order = np.argsort(idx.values)
    return arr[order], idx[order], profile


def load_static(folder):
    f = glob.glob(os.path.join(folder, "CDHE_static_mask_cropland_elev*.tif"))[0]
    with rasterio.open(f) as src:
        a = src.read().astype("float32")
        a[a <= NODATA + 1] = np.nan
        return {"nigeria": a[0], "cropland": a[1], "elevation": a[2]}, src.profile


def lat_lon(profile):
    t = profile["transform"]
    rows, cols = profile["height"], profile["width"]
    lats = t.f + t.e * (np.arange(rows) + 0.5)
    lons = t.c + t.a * (np.arange(cols) + 0.5)
    return np.meshgrid(lons, lats)


# ----------------------------------------------------------------------------- quality
def fill_short_gaps(arr, max_gap=3):
    """Linear interpolation in time for runs of NaN <= max_gap days, per cell."""
    T, R, C = arr.shape
    flat = arr.reshape(T, -1)
    filled = 0
    long_gaps = 0
    t = np.arange(T)
    for k in range(flat.shape[1]):
        y = flat[:, k]
        nan = np.isnan(y)
        if not nan.any() or nan.all():
            continue
        # run lengths of NaN
        edges = np.diff(np.concatenate([[0], nan.astype(int), [0]]))
        starts, ends = np.where(edges == 1)[0], np.where(edges == -1)[0]
        good = ~nan
        interp = np.interp(t, t[good], y[good])
        for s, e in zip(starts, ends):
            if e - s <= max_gap and s > 0 and e < T:
                y[s:e] = interp[s:e]
                filled += e - s
            else:
                long_gaps += e - s
        flat[:, k] = y
    return flat.reshape(T, R, C), filled, long_gaps


def quality_report(data, mask, dates):
    rows = []
    n_cells = int(mask.sum())
    for v, a in data.items():
        inside = a[:, mask]
        rows.append({
            "variable": v,
            "days": a.shape[0],
            "first": str(dates[0].date()),
            "last": str(dates[-1].date()),
            "cells_in_nigeria": n_cells,
            "missing_values_in_nigeria": int(np.isnan(inside).sum()),
            "cells_with_any_missing": int(np.isnan(inside).any(axis=0).sum()),
            "cells_all_missing": int(np.isnan(inside).all(axis=0).sum()),
        })
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- derived
def es_kpa(t):
    return 0.6108 * np.exp(17.27 * t / (t + 237.3))


def extraterrestrial_radiation_mm(lat_deg, doy):
    """FAO-56 Ra converted to mm/day equivalent evaporation."""
    phi = np.deg2rad(lat_deg)[None, :, :]
    J = doy[:, None, None]
    dr = 1 + 0.033 * np.cos(2 * np.pi * J / 365)
    delta = 0.409 * np.sin(2 * np.pi * J / 365 - 1.39)
    ws = np.arccos(np.clip(-np.tan(phi) * np.tan(delta), -1, 1))
    Ra = (24 * 60 / np.pi) * 0.0820 * dr * (ws * np.sin(phi) * np.sin(delta)
                                             + np.cos(phi) * np.cos(delta) * np.sin(ws))
    return 0.408 * Ra


def hargreaves_pet(tmax, tmin, lat, dates):
    tmean = (tmax + tmin) / 2
    ra = extraterrestrial_radiation_mm(lat, dates.dayofyear.values)
    return 0.0023 * ra * (tmean + 17.8) * np.sqrt(np.clip(tmax - tmin, 0, None))


# ----------------------------------------------------------------------------- standardising
def standardise_by_doy(arr, dates, base=BASE, window=15):
    """Empirical CDF per cell and calendar day (+/- window days, baseline years),
    Gringorten plotting position, returned as (u in (0,1), z = Phi^-1(u))."""
    doy = np.minimum(dates.dayofyear.values, 365)
    years = dates.year.values
    in_base = (years >= base[0]) & (years <= base[1])
    T, R, C = arr.shape
    u = np.full(arr.shape, np.nan, dtype="float32")
    for d in range(1, 366):
        dist = np.abs(((doy - d + 182) % 365) - 182)
        sample_idx = np.where(in_base & (dist <= window))[0]
        target_idx = np.where(doy == d)[0]
        ref = np.sort(arr[sample_idx], axis=0)                    # (n, R, C), NaN sorted last
        n = np.sum(~np.isnan(arr[sample_idx]), axis=0)            # (R, C)
        for ti in target_idx:
            x = arr[ti]
            # rank of x within reference sample, per cell
            rank = np.sum(ref <= x[None], axis=0).astype("float32")
            uu = (rank - 0.44) / (n + 0.12)
            uu[n < 30] = np.nan
            uu[np.isnan(x)] = np.nan
            u[ti] = np.clip(uu, 1e-4, 1 - 1e-4)
    return u, stats.norm.ppf(u).astype("float32")


# ----------------------------------------------------------------------------- copula
def _debye1(theta):
    """Debye function D1(theta) = (1/theta) * integral_0^theta t / (e^t - 1) dt."""
    if abs(theta) < 1e-8:
        return 1.0
    from scipy.integrate import quad
    integral, _ = quad(lambda t: t / np.expm1(t) if abs(t) > 1e-12 else 1.0, 0, theta)
    return integral / theta


def frank_theta_from_tau(tau):
    tau = float(np.clip(tau, -0.95, 0.95))
    if abs(tau) < 1e-4:
        return 1e-4
    g = lambda th: 1 - 4 / th * (1 - _debye1(th)) - tau
    lo, hi = (1e-4, 80) if tau > 0 else (-80, -1e-4)
    return optimize.brentq(g, lo, hi)


def frank_cdf(u, v, theta):
    if abs(theta) < 1e-4:
        return u * v
    num = np.expm1(-theta * u) * np.expm1(-theta * v)
    return -1 / theta * np.log1p(num / np.expm1(-theta))


def compound_index(u_sm, u_t, mask, dates, base=BASE):
    """SCDHI per cell: Phi^-1( P(SM <= sm, T >= t) ) with a Frank copula fitted on baseline."""
    years = dates.year.values
    in_base = (years >= base[0]) & (years <= base[1])
    T, R, C = u_sm.shape
    scdhi = np.full(u_sm.shape, np.nan, dtype="float32")
    theta_map = np.full((R, C), np.nan, dtype="float32")
    tau_map = np.full((R, C), np.nan, dtype="float32")
    for r in range(R):
        for c in range(C):
            if not mask[r, c]:
                continue
            a, b = u_sm[in_base, r, c], u_t[in_base, r, c]
            ok = ~np.isnan(a) & ~np.isnan(b)
            if ok.sum() < 365:
                continue
            step = max(1, ok.sum() // 3000)            # subsample for speed; tau is stable
            tau = stats.kendalltau(a[ok][::step], b[ok][::step]).statistic
            th = frank_theta_from_tau(tau)
            uu, vv = u_sm[:, r, c], u_t[:, r, c]
            p = uu - frank_cdf(uu, vv, th)               # P(SM <= sm, T >= t)
            # Calibrate: the joint probability p is not itself uniform (Kendall distribution), so
            # rank each day's p against the baseline days of the same cell (empirical Kendall
            # transform). SCDHI <= -1.645 then marks the rarest 5% of baseline dry-hot states.
            base_p = np.sort(p[in_base][~np.isnan(p[in_base])])
            k = (np.searchsorted(base_p, p, side="right") - 0.44) / (len(base_p) + 0.12)
            k = np.clip(k, 1e-4, 1 - 1e-4)
            k[np.isnan(p)] = np.nan
            scdhi[:, r, c] = stats.norm.ppf(k)
            theta_map[r, c], tau_map[r, c] = th, tau
    return scdhi, theta_map, tau_map


# ----------------------------------------------------------------------------- events
def runs(flag, min_len=3, bridge=1):
    """Return (start, end_exclusive) of runs of True of length >= min_len, bridging short gaps."""
    f = flag.copy()
    if bridge:
        idx = np.where(f)[0]
        for i in range(len(idx) - 1):
            if 1 < idx[i + 1] - idx[i] <= bridge + 1:
                f[idx[i]:idx[i + 1]] = True
    edges = np.diff(np.concatenate([[0], f.astype(int), [0]]))
    s, e = np.where(edges == 1)[0], np.where(edges == -1)[0]
    keep = (e - s) >= min_len
    return s[keep], e[keep]


def onset_of_condition(cond, onset, lookback=30):
    """First day of the uninterrupted run of `cond` that reaches `onset` (within lookback)."""
    if not cond[onset]:
        return None
    k = onset
    while k > 0 and onset - k < lookback and cond[k - 1]:
        k -= 1
    return k


def detect_events(scdhi, u_sm, u_t, mask, dates, thr=-1.645, min_len=3,
                  dry_pct=0.2, hot_pct=0.9, lead_days=2):
    """Event table with sequencing; also daily CDHE flags."""
    T, R, C = scdhi.shape
    recs = []
    flags = np.zeros(scdhi.shape, dtype=bool)
    for r in range(R):
        for c in range(C):
            if not mask[r, c] or np.isnan(scdhi[:, r, c]).all():
                continue
            s_idx, e_idx = runs(np.nan_to_num(scdhi[:, r, c], nan=0) <= thr, min_len)
            dry = np.nan_to_num(u_sm[:, r, c], nan=1) <= dry_pct
            hot = np.nan_to_num(u_t[:, r, c], nan=0) >= hot_pct
            for s, e in zip(s_idx, e_idx):
                flags[s:e, r, c] = True
                # first day within the event when each condition holds, then trace back
                d_first = next((k for k in range(s, e) if dry[k]), None)
                h_first = next((k for k in range(s, e) if hot[k]), None)
                d_on = onset_of_condition(dry, d_first) if d_first is not None else None
                h_on = onset_of_condition(hot, h_first) if h_first is not None else None
                if d_on is not None and h_on is not None:
                    gap = h_on - d_on
                    kind = "drought-led" if gap >= lead_days else (
                        "heat-led" if gap <= -lead_days else "concurrent")
                else:
                    kind = "drought-led" if d_on is not None else (
                        "heat-led" if h_on is not None else "concurrent")
                    gap = np.nan
                seg = scdhi[s:e, r, c]
                recs.append({
                    "row": r, "col": c, "start": dates[s], "end": dates[e - 1],
                    "year": dates[s].year, "month": dates[s].month,
                    "duration": e - s, "severity": float(-np.nansum(seg)),
                    "peak": float(-np.nanmin(seg)), "type": kind, "lead_days": gap,
                })
    return pd.DataFrame(recs), flags


# ----------------------------------------------------------------------------- trends
def mk_trend(y):
    y = np.asarray(y, float)
    if np.isnan(y).all() or np.nanstd(y) == 0:
        return np.nan, np.nan
    if mk is not None:
        res = mk.hamed_rao_modification_test(y)
        return res.slope, res.p
    tau, p = stats.kendalltau(np.arange(len(y)), y)
    return stats.theilslopes(y)[0], p


def fdr(p, alpha=0.05):
    p = np.asarray(p, float)
    ok = ~np.isnan(p)
    q = np.full_like(p, np.nan)
    ps = p[ok]
    order = np.argsort(ps)
    ranked = ps[order] * len(ps) / (np.arange(len(ps)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    tmp = np.empty_like(ps)
    tmp[order] = np.clip(ranked, 0, 1)
    q[ok] = tmp
    return q, q <= alpha


# ----------------------------------------------------------------------------- coupling
SEASONS = {"DJF": [12, 1, 2], "MAM": [3, 4, 5], "JJAS": [6, 7, 8, 9], "ON": [10, 11]}


def anomalies_by_doy(arr, dates):
    doy = np.minimum(dates.dayofyear.values, 365)
    clim = np.full((365,) + arr.shape[1:], np.nan, dtype="float32")
    for d in range(1, 366):
        clim[d - 1] = np.nanmean(arr[doy == d], axis=0)
    # smooth climatology with a 31-day circular running mean
    k = 15
    padded = np.concatenate([clim[-k:], clim, clim[:k]])
    cs = np.nancumsum(padded, axis=0)
    sm = (cs[2 * k:] - np.concatenate([np.zeros((1,) + clim.shape[1:]), cs[:-2 * k - 1]])) / (2 * k + 1)
    return arr - sm[doy - 1]


def corr_map(a, b):
    am = a - np.nanmean(a, axis=0)
    bm = b - np.nanmean(b, axis=0)
    num = np.nansum(am * bm, axis=0)
    den = np.sqrt(np.nansum(am ** 2, axis=0) * np.nansum(bm ** 2, axis=0))
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / den


# ----------------------------------------------------------------------------- output
def write_tif(path, arr2d, profile):
    p = profile.copy()
    p.update(count=1, dtype="float32", nodata=NODATA, compress="deflate")
    with rasterio.open(path, "w", **p) as dst:
        dst.write(np.where(np.isnan(arr2d), NODATA, arr2d).astype("float32"), 1)


def zone_of(lat):
    for name, lo, hi in ZONES:
        if lo <= lat < hi:
            return name
    return "Outside"


# ----------------------------------------------------------------------------- main
def main(data_dir, out_dir, fast=False):
    os.makedirs(out_dir, exist_ok=True)
    maps_dir = os.path.join(out_dir, "maps_for_arcgis")
    os.makedirs(maps_dir, exist_ok=True)

    print("1. Loading ...")
    data, dates, profile = {}, None, None
    for v in VARS:
        a, d, prof = load_var(data_dir, v)
        if dates is None:
            dates, profile = d, prof
        elif not d.equals(dates):
            raise ValueError(f"Dates of {v} do not match tmax")
        data[v] = a
    static, sprof = load_static(data_dir)
    mask = static["nigeria"] > 0
    lon, lat = lat_lon(profile)
    # Exclude cells that touch Nigeria but have no ERA5-Land data at all (open water/coast)
    no_data = np.isnan(data["tmax"]).all(axis=0)
    mask &= ~no_data
    print(f"   {len(dates)} days ({dates[0].date()} to {dates[-1].date()}), "
          f"{int(mask.sum())} cells inside Nigeria with data")

    print("2. Quality check and gap filling ...")
    qc_before = quality_report(data, mask, dates)
    gap_log = {}
    for v in VARS:
        data[v], filled, long_gaps = fill_short_gaps(data[v])
        gap_log[v] = {"filled_values": int(filled), "unfilled_values": int(long_gaps)}
    qc_after = quality_report(data, mask, dates)
    qc = qc_before.merge(qc_after[["variable", "missing_values_in_nigeria"]],
                         on="variable", suffixes=("_before", "_after"))
    qc.to_csv(os.path.join(out_dir, "00_quality_report.csv"), index=False)
    json.dump(gap_log, open(os.path.join(out_dir, "00_gap_filling.json"), "w"), indent=2)
    print(qc.to_string(index=False))

    print("3. Derived variables ...")
    data["tmean"] = (data["tmax"] + data["tmin"]) / 2
    data["vpd"] = np.clip(es_kpa(data["tmean"]) - es_kpa(data["td"]), 0, None)
    data["pet_hg"] = hargreaves_pet(data["tmax"], data["tmin"], lat, dates)

    print("4. Standardised indices (this is the slow step) ...")
    u_t, z_t = standardise_by_doy(data["tmax"], dates)
    u_sm, z_sm = standardise_by_doy(data["smrz"], dates)

    print("5. Frank-copula compound index ...")
    scdhi, theta_map, tau_map = compound_index(u_sm, u_t, mask, dates)
    write_tif(os.path.join(maps_dir, "copula_kendall_tau_SM_T.tif"), tau_map, profile)

    print("6-7. Events and sequencing ...")
    ev, flags = detect_events(scdhi, u_sm, u_t, mask, dates)
    ev["zone"] = [zone_of(lat[r, c]) for r, c in zip(ev["row"], ev["col"])]
    ev["lat"] = [lat[r, c] for r, c in zip(ev["row"], ev["col"])]
    ev["lon"] = [lon[r, c] for r, c in zip(ev["row"], ev["col"])]
    ev.to_csv(os.path.join(out_dir, "01_events_all_cells.csv"), index=False)

    # Sensitivity: percentile-based definition
    flag_pct = (u_sm <= 0.2) & (u_t >= 0.9)

    print("8. Annual series and trends ...")
    years = np.arange(dates.year.min(), dates.year.max() + 1)
    yi = dates.year.values
    R, C = mask.shape
    annual_days = np.stack([flags[yi == y].sum(axis=0) for y in years]).astype(float)
    annual_days_pct = np.stack([flag_pct[yi == y].sum(axis=0) for y in years]).astype(float)
    annual_days[:, ~mask] = np.nan
    annual_days_pct[:, ~mask] = np.nan

    slope = np.full((R, C), np.nan); pval = np.full((R, C), np.nan)
    for r in range(R):
        for c in range(C):
            if mask[r, c]:
                slope[r, c], pval[r, c] = mk_trend(annual_days[:, r, c])
    q, sig = fdr(pval[mask])
    sig_map = np.full((R, C), np.nan); sig_map[mask] = sig.astype(float)
    write_tif(os.path.join(maps_dir, "cdhe_days_trend_per_decade.tif"), slope * 10, profile)
    write_tif(os.path.join(maps_dir, "cdhe_days_trend_significant_FDR.tif"), sig_map, profile)
    early = years <= 2002
    write_tif(os.path.join(maps_dir, "cdhe_days_mean_1981_2002.tif"),
              np.nanmean(annual_days[early], axis=0), profile)
    write_tif(os.path.join(maps_dir, "cdhe_days_mean_2003_2025.tif"),
              np.nanmean(annual_days[~early], axis=0), profile)
    write_tif(os.path.join(maps_dir, "cdhe_days_change_2003_2025_minus_1981_2002.tif"),
              np.nanmean(annual_days[~early], axis=0) - np.nanmean(annual_days[early], axis=0),
              profile)

    # Zonal annual table (area-mean days per cell) and trends
    zone_map = np.vectorize(zone_of)(lat)
    rows = []
    for zname, _, _ in ZONES:
        zm = mask & (zone_map == zname)
        if not zm.any():
            continue
        ser = np.nanmean(annual_days[:, zm], axis=1)
        ser_pct = np.nanmean(annual_days_pct[:, zm], axis=1)
        s_, p_ = mk_trend(ser)
        sz = ev[(ev["zone"] == zname)]
        type_share = sz["type"].value_counts(normalize=True).to_dict()
        e_early = sz[sz["year"] <= 2002]["type"].value_counts(normalize=True).to_dict()
        e_late = sz[sz["year"] >= 2003]["type"].value_counts(normalize=True).to_dict()
        rows.append({
            "zone": zname, "cells": int(zm.sum()),
            "mean_cdhe_days_per_year": float(np.nanmean(ser)),
            "mean_days_1981_2002": float(np.nanmean(ser[early])),
            "mean_days_2003_2025": float(np.nanmean(ser[~early])),
            "sen_slope_days_per_decade": s_ * 10, "mk_p": p_,
            "pct_definition_mean_days": float(np.nanmean(ser_pct)),
            "events": int(len(sz)), "mean_duration_days": float(sz["duration"].mean()),
            **{f"share_{k}": v for k, v in type_share.items()},
            **{f"share_{k}_1981_2002": v for k, v in e_early.items()},
            **{f"share_{k}_2003_2025": v for k, v in e_late.items()},
        })
        pd.DataFrame({"year": years, "cdhe_days": ser, "cdhe_days_pct_def": ser_pct}).to_csv(
            os.path.join(out_dir, f"02_annual_{zname.replace(' ', '_')}.csv"), index=False)
    zone_tab = pd.DataFrame(rows)
    zone_tab.to_csv(os.path.join(out_dir, "03_zone_summary.csv"), index=False)
    print(zone_tab.round(3).to_string(index=False))

    # Sequencing by year (national)
    seq = ev.groupby(["year", "type"]).size().unstack(fill_value=0)
    seq.to_csv(os.path.join(out_dir, "04_event_types_by_year.csv"))

    print("9. Land-atmosphere coupling ...")
    sm_a = anomalies_by_doy(data["smrz"], dates)
    t_a = anomalies_by_doy(data["tmax"], dates)
    ef_a = anomalies_by_doy(data["ef"], dates)
    months = dates.month.values
    coup_rows = []
    for sname, mlist in SEASONS.items():
        sel = np.isin(months, mlist)
        for period, psel in (("1981_2002", yi <= 2002), ("2003_2025", yi >= 2003), ("all", yi > 0)):
            s2 = sel & psel
            r_smt = corr_map(sm_a[s2], t_a[s2]); r_smt[~mask] = np.nan
            r_eft = corr_map(ef_a[s2], t_a[s2]); r_eft[~mask] = np.nan
            write_tif(os.path.join(maps_dir, f"coupling_SM_Tmax_{sname}_{period}.tif"), r_smt, profile)
            write_tif(os.path.join(maps_dir, f"coupling_EF_Tmax_{sname}_{period}.tif"), r_eft, profile)
            for zname, _, _ in ZONES:
                zm = mask & (zone_map == zname)
                if zm.any():
                    coup_rows.append({"season": sname, "period": period, "zone": zname,
                                      "r_SM_Tmax": float(np.nanmean(r_smt[zm])),
                                      "r_EF_Tmax": float(np.nanmean(r_eft[zm]))})
    pd.DataFrame(coup_rows).to_csv(os.path.join(out_dir, "05_coupling_by_zone.csv"), index=False)

    # Cropland exposure
    crop = np.nan_to_num(static["cropland"])
    exp = []
    for y_i, y in enumerate(years):
        exp.append({"year": y,
                    "cropland_weighted_cdhe_days": float(np.nansum(annual_days[y_i] * crop * mask)
                                                         / np.nansum(crop * mask))})
    pd.DataFrame(exp).to_csv(os.path.join(out_dir, "06_cropland_exposure.csv"), index=False)

    # Monthly panel for the drivers model (cell x month): CDHE days and predictor anomalies
    print("10. Saving monthly panel for the drivers model ...")
    ym = dates.year.values * 100 + dates.month.values
    months_u = np.unique(ym)
    def monthly(arr, how="mean"):
        out = np.full((len(months_u),) + arr.shape[1:], np.nan, dtype="float32")
        for i, m_ in enumerate(months_u):
            sel = ym == m_
            out[i] = arr[sel].sum(axis=0) if how == "sum" else np.nanmean(arr[sel], axis=0)
        return out
    vpd_a = anomalies_by_doy(data["vpd"], dates)
    pr_a = anomalies_by_doy(data["pr"], dates)
    np.savez_compressed(
        os.path.join(out_dir, "monthly_panel.npz"),
        months=months_u, mask=mask, lat=lat, lon=lon,
        cropland=static["cropland"], elevation=static["elevation"],
        cdhe_days=monthly(flags.astype("float32"), "sum"),
        sm_anom=monthly(sm_a), tmax_anom=monthly(t_a), ef_anom=monthly(ef_a),
        vpd_anom=monthly(vpd_a), pr_anom=monthly(pr_a),
        z_sm=monthly(z_sm), z_t=monthly(z_t))

    write_tif(os.path.join(maps_dir, "cdhe_days_mean_1981_2025.tif"),
              np.nanmean(annual_days, axis=0), profile)
    print("Done. Results in", out_dir)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    main(a.data, a.out)
