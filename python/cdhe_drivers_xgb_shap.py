"""
CDHE Nigeria, Paper 1 part B: what drives compound drought-heatwave days?

Unit of analysis: grid cell x month (1981-2025). Target: number of compound dry-hot days
in the month (from cdhe_analysis.py, SCDHI <= -1.645 events).

Predictors are only things known BEFORE or OUTSIDE the month, so the model does not simply
re-describe the soil moisture and temperature that define the target:
  - land state in the previous month: soil moisture, precipitation, VPD, evaporative fraction,
    NDVI anomalies (NDVI from 2000 onward; missing earlier, which XGBoost handles natively)
  - ocean drivers: detrended monthly SST anomalies of the Atlantic Nino (ATL3), Nino 3.4,
    Tropical North Atlantic (TNA) and Mediterranean (MED), at lags 0, 1 and 3 months
  - context: calendar month (sin/cos), latitude, elevation, cropland fraction, year (trend)

Model: XGBoost with a Poisson objective (counts). Validation:
  (a) temporal hold-out: train 1981-2015, test 2016-2025
  (b) spatial block CV: 5 folds of 2 x 2 degree blocks (all years)
Baseline for comparison: cell-by-calendar-month climatology from the training years.
Explanation: SHAP (TreeExplainer) on the test period; mean |SHAP| by feature and by zone,
plus dependence plots for the leading drivers.
"""
import os
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
import shap
import xgboost as xgb
from sklearn.metrics import mean_poisson_deviance, r2_score

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
RES = os.path.join(HERE, "results")
OUT = os.path.join(RES, "drivers")
os.makedirs(OUT, exist_ok=True)
ZONES = [("Coastal Forest", 0.0, 5.5), ("Derived Savanna", 5.5, 7.0), ("Southern Guinea", 7.0, 8.5),
         ("Northern Guinea", 8.5, 10.5), ("Sudan", 10.5, 12.5), ("Sahel", 12.5, 20.0)]


def zone_of(lat):
    for n, lo, hi in ZONES:
        if lo <= lat < hi:
            return n
    return "Outside"


# ------------------------------------------------------------------ load panel
P = np.load(os.path.join(RES, "monthly_panel.npz"))
months = P["months"]                     # YYYYMM
mask = P["mask"]
T = len(months)
cells = np.argwhere(mask)
yrs, mos = months // 100, months % 100

# NDVI monthly anomalies (Mar 2000 - Dec 2025) on the same grid
with rasterio.open(os.path.join(HERE, "data", "CDHE_ndvi_monthly_2000_2025.tif")) as s:
    nd = s.read().astype("float32")[:, :40, :50]
    nd_m = np.array([int(d[:6]) for d in s.descriptions])
nd[nd <= -9998] = np.nan
ndvi = np.full((T,) + mask.shape, np.nan, dtype="float32")
idx = {m: i for i, m in enumerate(months)}
for k, m in enumerate(nd_m):
    if m in idx:
        ndvi[idx[m]] = nd[k]
clim_years = (yrs >= 2001) & (yrs <= 2020)
for mo in range(1, 13):
    sel = mos == mo
    ndvi[sel] -= np.nanmean(ndvi[sel & clim_years], axis=0)

# SST anomalies: remove 1991-2020 monthly climatology, then linear trend
sst = pd.read_csv(os.path.join(HERE, "data", "CDHE_sst_indices_monthly_1982_2025.csv"))
sst["ym"] = sst["month"].str.replace("-", "").astype(int)
sst = sst.set_index("ym")[["ATL3", "NINO34", "TNA", "MED"]].reindex(months)
sst_mo = sst.index.values % 100
base = (sst.index.values // 100 >= 1991) & (sst.index.values // 100 <= 2020)
for col in sst.columns:
    for mo in range(1, 13):
        sel = sst_mo == mo
        sst.loc[sel, col] -= sst.loc[sel & base, col].mean()
    ok = sst[col].notna().values
    t = np.arange(len(sst))
    b = np.polyfit(t[ok], sst[col].values[ok], 1)
    sst[col] = sst[col] - np.polyval(b, t)


def lag(a, k):
    """Shift along time by k months (value at t is a[t-k])."""
    out = np.full_like(a, np.nan)
    out[k:] = a[:-k] if k else a
    return out


land = {
    "SM anomaly (t-1)": lag(P["sm_anom"], 1),
    "Precip anomaly (t-1)": lag(P["pr_anom"], 1),
    "VPD anomaly (t-1)": lag(P["vpd_anom"], 1),
    "Evap. fraction anomaly (t-1)": lag(P["ef_anom"], 1),
    "NDVI anomaly (t-1)": lag(ndvi, 1),
}
ocean = {}
for col in ["ATL3", "NINO34", "TNA", "MED"]:
    v = sst[col].values.astype("float32")
    for k in (0, 1, 3):
        ocean[f"{col} SST (lag {k})"] = lag(v, k)

rows = []
r_idx, c_idx = cells[:, 0], cells[:, 1]
for ti in range(T):
    d = {
        "ym": np.full(len(cells), months[ti]), "year": np.full(len(cells), yrs[ti]),
        "month_sin": np.full(len(cells), np.sin(2 * np.pi * mos[ti] / 12)),
        "month_cos": np.full(len(cells), np.cos(2 * np.pi * mos[ti] / 12)),
        "lat": P["lat"][r_idx, c_idx], "lon": P["lon"][r_idx, c_idx],
        "elevation": P["elevation"][r_idx, c_idx], "cropland": P["cropland"][r_idx, c_idx],
        "cdhe_days": P["cdhe_days"][ti, r_idx, c_idx],
    }
    for k, a in land.items():
        d[k] = a[ti, r_idx, c_idx]
    for k, v in ocean.items():
        d[k] = np.full(len(cells), v[ti])
    rows.append(pd.DataFrame(d))
df = pd.concat(rows, ignore_index=True)
df = df[df["year"] >= 1982]                      # SST starts 1982; first month has no lag
df = df.dropna(subset=["SM anomaly (t-1)", "ATL3 SST (lag 3)"])
df["zone"] = [zone_of(v) for v in df["lat"]]
df["month"] = df["ym"] % 100
FEATS = (list(land) + list(ocean) +
         ["month_sin", "month_cos", "lat", "elevation", "cropland", "year"])
print("Panel:", df.shape, "rows (cell-months)")

params = dict(objective="count:poisson", n_estimators=600, learning_rate=0.05, max_depth=6,
              subsample=0.8, colsample_bytree=0.8, min_child_weight=20, tree_method="hist",
              n_jobs=2, random_state=42)


def evaluate(y, yhat, ybase):
    return {"R2": r2_score(y, yhat), "Poisson_deviance": mean_poisson_deviance(y, np.clip(yhat, 1e-6, None)),
            "R2_climatology": r2_score(y, ybase),
            "Poisson_dev_climatology": mean_poisson_deviance(y, np.clip(ybase, 1e-6, None))}


# ------------------------------------------------------------------ (a) temporal hold-out
tr, te = df[df["year"] <= 2015], df[df["year"] >= 2016]
clim = tr.groupby([tr["lat"].round(3), tr["lon"].round(3), "month"])["cdhe_days"].mean()
base_te = te.set_index([te["lat"].round(3), te["lon"].round(3), "month"]).index.map(clim).fillna(0).values
model = xgb.XGBRegressor(**params).fit(tr[FEATS], tr["cdhe_days"])
pred = model.predict(te[FEATS])
res = {"temporal_holdout_2016_2025": evaluate(te["cdhe_days"].values, pred, base_te)}

# zone-level monthly series (what matters for early warning)
te = te.assign(pred=pred, base=base_te)
zs = te.groupby(["zone", "ym"])[["cdhe_days", "pred", "base"]].mean().reset_index()
res["temporal_holdout_zone_monthly_R2"] = {
    z: {"model": r2_score(g["cdhe_days"], g["pred"]), "climatology": r2_score(g["cdhe_days"], g["base"])}
    for z, g in zs.groupby("zone")}

# ------------------------------------------------------------------ (b) spatial block CV
blk = (np.floor(df["lat"] / 2).astype(int).astype(str) + "_" + np.floor(df["lon"] / 2).astype(int).astype(str))
ub = np.array(sorted(blk.unique()))
rng = np.random.default_rng(42)
fold_of = dict(zip(ub, rng.permutation(len(ub)) % 5))
folds = blk.map(fold_of).values
sp = []
for f in range(5):
    trm, tem = folds != f, folds == f
    mdl = xgb.XGBRegressor(**{**params, "n_estimators": 400}).fit(df.loc[trm, FEATS], df.loc[trm, "cdhe_days"])
    p_ = mdl.predict(df.loc[tem, FEATS])
    sp.append({"fold": f, "R2": r2_score(df.loc[tem, "cdhe_days"], p_),
               "Poisson_deviance": mean_poisson_deviance(df.loc[tem, "cdhe_days"], np.clip(p_, 1e-6, None))})
res["spatial_block_cv"] = pd.DataFrame(sp).mean().drop("fold").to_dict()
pd.Series({k: str(v) for k, v in res.items()}).to_csv(os.path.join(OUT, "model_performance.csv"))
print(pd.DataFrame(res["temporal_holdout_zone_monthly_R2"]).T.round(3))
print("Temporal hold-out:", {k: round(v, 3) for k, v in res["temporal_holdout_2016_2025"].items()})
print("Spatial block CV:", {k: round(v, 3) for k, v in res["spatial_block_cv"].items()})

# ------------------------------------------------------------------ (c) blocked year CV
year_blocks = [(1982, 1990), (1991, 1999), (2000, 2008), (2009, 2017), (2018, 2025)]
yb = []
oof = np.full(len(df), np.nan)
for a, b in year_blocks:
    tem = ((df["year"] >= a) & (df["year"] <= b)).values
    trd = df.loc[~tem]
    cl = trd.groupby([trd["lat"].round(3), trd["lon"].round(3), "month"])["cdhe_days"].mean()
    ted = df.loc[tem]
    bl = ted.set_index([ted["lat"].round(3), ted["lon"].round(3), "month"]).index.map(cl).fillna(0).values
    mdl = xgb.XGBRegressor(**{**params, "n_estimators": 400}).fit(trd[FEATS], trd["cdhe_days"])
    p_ = mdl.predict(ted[FEATS]); oof[tem] = p_
    yb.append({"years": f"{a}-{b}", **evaluate(ted["cdhe_days"].values, p_, bl)})
yb = pd.DataFrame(yb)
yb.to_csv(os.path.join(OUT, "blocked_year_cv.csv"), index=False)
res["blocked_year_cv_mean"] = yb.drop(columns="years").mean().to_dict()
dfo = df.assign(pred=oof)
zz = dfo.groupby(["zone", "ym"])[["cdhe_days", "pred"]].mean().reset_index()
res["blocked_year_cv_zone_monthly_R2"] = {z: r2_score(g["cdhe_days"], g["pred"]) for z, g in zz.groupby("zone")}
zy = dfo.groupby(["zone", "year"])[["cdhe_days", "pred"]].sum().reset_index()
res["blocked_year_cv_zone_annual_r"] = {z: float(np.corrcoef(g["cdhe_days"], g["pred"])[0, 1]) for z, g in zy.groupby("zone")}
print("\nBlocked year CV by block:\n", yb.round(3).to_string(index=False))
print("Zone-mean monthly R2 (out-of-fold):", {k: round(v, 2) for k, v in res["blocked_year_cv_zone_monthly_R2"].items()})
print("Zone annual totals, correlation obs vs out-of-fold:", {k: round(v, 2) for k, v in res["blocked_year_cv_zone_annual_r"].items()})
pd.Series({k: str(v) for k, v in res.items()}).to_csv(os.path.join(OUT, "model_performance.csv"))

# full model for explanation
model = xgb.XGBRegressor(**params).fit(df[FEATS], df["cdhe_days"])
# ------------------------------------------------------------------ SHAP (full model, all years)
samp = pd.concat([g.sample(min(len(g), 5000), random_state=1) for _, g in df.groupby("zone")])
expl = shap.TreeExplainer(model)
sv = expl.shap_values(samp[FEATS])
imp = pd.DataFrame(np.abs(sv), columns=FEATS).assign(zone=samp["zone"].values)
overall = imp[FEATS].mean().sort_values(ascending=False)
by_zone = imp.groupby("zone")[FEATS].mean().T
by_zone["overall"] = overall
by_zone = by_zone.loc[overall.index]
by_zone.to_csv(os.path.join(OUT, "shap_mean_abs_by_zone.csv"))
print("\nMean |SHAP| (log-rate units), top 12:\n", by_zone.head(12).round(3))

# grouped importance: land state vs ocean vs context
groups = {"Land state (t-1)": list(land), "Ocean SST": list(ocean),
          "Seasonality": ["month_sin", "month_cos"], "Trend (year)": ["year"],
          "Geography": ["lat", "elevation", "cropland"]}
g_imp = pd.DataFrame({g: imp.groupby("zone")[f].mean().sum(axis=1) for g, f in groups.items()})
g_share = g_imp.div(g_imp.sum(axis=1), axis=0)
g_share.to_csv(os.path.join(OUT, "shap_group_share_by_zone.csv"))
print("\nShare of attribution by driver group:\n", g_share.round(2))

# figures
plt.figure()
shap.summary_plot(sv, samp[FEATS], max_display=15, show=False)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "fig_shap_beeswarm.png"), dpi=300); plt.close()
order = ["Coastal Forest", "Derived Savanna", "Southern Guinea", "Northern Guinea", "Sudan", "Sahel"]
ax = g_share.loc[[z for z in order if z in g_share.index]].plot(kind="barh", stacked=True, figsize=(8, 4.5),
                                                               colormap="tab10", width=0.75)
ax.set_xlabel("Share of mean |SHAP|"); ax.set_ylabel(""); ax.invert_yaxis()
ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "fig_shap_groups_by_zone.png"), dpi=300); plt.close()
for f in overall.index[:4]:
    plt.figure()
    shap.dependence_plot(f, sv, samp[FEATS], interaction_index=None, show=False)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT, f"fig_dependence_{f.split(' (')[0].replace(' ', '_').replace('.', '')}.png"), dpi=300)
    plt.close()
print("Done:", OUT)
