"""
Robustness test 1: is the CDHE trend an artefact of ERA5-Land soil moisture?

Rebuild compound dry-hot days with an independent dryness measure:
  SPEI-30 = 30-day accumulated (CHIRPS precipitation - Hargreaves PET), standardised by
  calendar day (1991-2020 baseline). CHIRPS is a satellite + rain-gauge product; it shares
  no input with ERA5-Land soil moisture.
Compound day = SPEI-30 <= 20th percentile AND Tmax >= 90th percentile (Tmax still ERA5-Land),
events of >= 3 consecutive days. Compared, by zone, with the soil-moisture (copula) result.
"""
import os
import numpy as np
import pandas as pd
import pymannkendall as mk
from scipy import stats

import cdhe_analysis as ca

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
OUT = os.path.join(HERE, "results", "robustness")
os.makedirs(OUT, exist_ok=True)

data = {}
dates = profile = None
for v in ["tmax", "tmin", "pr"]:
    a, d, prof = ca.load_var(os.path.join(HERE, "data"), v)
    data[v] = a
    dates, profile = (d, prof) if dates is None else (dates, profile)
static, _ = ca.load_static(os.path.join(HERE, "data"))
mask = (static["nigeria"] > 0) & ~np.isnan(data["tmax"]).all(axis=0)
lon, lat = ca.lat_lon(profile)

pet = ca.hargreaves_pet(data["tmax"], data["tmin"], lat, dates)
wb = data["pr"] - pet
cs = np.nancumsum(wb, axis=0)
wb30 = np.full_like(wb, np.nan)
wb30[29:] = cs[29:] - np.concatenate([np.zeros((1,) + wb.shape[1:]), cs[:-30]])
u_spei, _ = ca.standardise_by_doy(wb30, dates)
u_t, _ = ca.standardise_by_doy(data["tmax"], dates)

flag_raw = (u_spei <= 0.2) & (u_t >= 0.9)
flags = np.zeros_like(flag_raw)
R, C = mask.shape
for r in range(R):
    for c in range(C):
        if mask[r, c]:
            s, e = ca.runs(flag_raw[:, r, c], min_len=3)
            for a_, b_ in zip(s, e):
                flags[a_:b_, r, c] = True

years = np.arange(1981, 2026)
yi = dates.year.values
ann = np.stack([flags[yi == y].sum(axis=0) for y in years]).astype(float)
ann[:, ~mask] = np.nan
zone_map = np.vectorize(ca.zone_of)(lat)
rows = []
for zname, _, _ in ca.ZONES:
    zm = mask & (zone_map == zname)
    ser = np.nanmean(ann[:, zm], axis=1)
    res = mk.hamed_rao_modification_test(ser)
    sm_ser = pd.read_csv(os.path.join(HERE, "results", f"02_annual_{zname.replace(' ', '_')}.csv"))["cdhe_days"].values
    rows.append({"zone": zname,
                 "SPEI_days_1981_2002": ser[years <= 2002].mean(), "SPEI_days_2003_2025": ser[years >= 2003].mean(),
                 "SPEI_sen_slope_per_decade": res.slope * 10, "SPEI_mk_p": res.p,
                 "SM_days_1981_2002": sm_ser[years <= 2002].mean(), "SM_days_2003_2025": sm_ser[years >= 2003].mean(),
                 "r_annual_SPEI_vs_SM": np.corrcoef(ser, sm_ser)[0, 1]})
    pd.DataFrame({"year": years, "cdhe_days_spei": ser, "cdhe_days_sm": sm_ser}).to_csv(
        os.path.join(OUT, f"annual_spei_vs_sm_{zname.replace(' ', '_')}.csv"), index=False)
tab = pd.DataFrame(rows)
tab.to_csv(os.path.join(OUT, "robustness_spei_vs_sm.csv"), index=False)
print(tab.round(3).to_string(index=False))

# Also: do CHIRPS rainfall and ERA5 Tmax themselves trend? (independent sanity check)
yr_pr = np.stack([data["pr"][yi == y].sum(axis=0) for y in years])
yr_tx = np.stack([data["tmax"][yi == y].mean(axis=0) for y in years])
chk = []
for zname, _, _ in ca.ZONES:
    zm = mask & (zone_map == zname)
    p = mk.hamed_rao_modification_test(np.nanmean(yr_pr[:, zm], axis=1))
    t = mk.hamed_rao_modification_test(np.nanmean(yr_tx[:, zm], axis=1))
    chk.append({"zone": zname, "CHIRPS_rain_trend_mm_per_decade": p.slope * 10, "rain_p": p.p,
                "ERA5_Tmax_trend_C_per_decade": t.slope * 10, "tmax_p": t.p})
chk = pd.DataFrame(chk)
chk.to_csv(os.path.join(OUT, "rain_tmax_trends_by_zone.csv"), index=False)
print(chk.round(3).to_string(index=False))
