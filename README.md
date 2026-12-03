# Compound drought–heatwave events in Nigeria, 1981–2025

Code and data for the paper:

> Waheeb TB. Spatio-temporal dynamics, land–atmosphere coupling and explainable machine-learning drivers of compound drought–heatwave events in Nigeria (1981–2025). Submitted to *Discover Earth Observation*.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24774094.svg)](https://doi.org/10.5281/zenodo.24774094)

The study builds a daily standardised compound drought–heatwave index (SCDHI) for Nigeria on a 0.25° grid. It joins ERA5-Land root-zone soil moisture and maximum temperature through a Frank copula. From the index it detects events, labels them drought-led, heat-led or concurrent, tests trends (Hamed–Rao Mann–Kendall, Sen's slope, Benjamini–Hochberg FDR), measures land–atmosphere coupling, explains monthly compound days with XGBoost and SHAP, and checks the result against an independent SPEI-30 definition from CHIRPS rainfall.

## Contents

| Folder | What it holds |
|---|---|
| `gee/` | Google Earth Engine scripts that reduce ERA5-Land, CHIRPS, MODIS, OISST, Copernicus land cover and GMTED2010 to the 0.25° Nigeria grid and export them as GeoTIFFs |
| `python/` | `cdhe_analysis.py` (index, events, trends, coupling, exposure), `cdhe_drivers_xgb_shap.py` (XGBoost–SHAP drivers) and `cdhe_robustness_spei.py` (SPEI-30 check) |
| `qgis/` | PyQGIS scripts that draw the study-area map (Fig. 1) and the result maps (Figs 3–6), with the boundary layers they use |
| `results/` | Outputs: tables (CSV), gridded maps (`maps_for_arcgis/`, GeoTIFF, EPSG:4326), driver and robustness results. The intermediate monthly panel used by the drivers model (`monthly_panel.npz`, 27 MB) is not stored here; `cdhe_analysis.py` re-creates it |
| `figures/` | The eight figures of the paper at 600 dpi |

## Reproducing the analysis

1. **Export the inputs.** Open `gee/gee_export_cdhe_nigeria.js` in the Earth Engine Code Editor, run it and start each export task. The GeoTIFFs land in a Google Drive folder named `CDHE_Nigeria`. `gee_datacheck_cdhe_nigeria.js` checks date coverage; `gee_export_static_fix.js` and `gee_rerun_td_2011_2020.js` re-export two layers that needed fixing.
2. **Put the exports in `data/`** at the root of this repository.
3. **Install Python 3.10 or later** and the packages: `pip install -r requirements.txt`
4. **Run the scripts in order** from the repository root:

```bash
python python/cdhe_analysis.py --data data --out results
python python/cdhe_drivers_xgb_shap.py
python python/cdhe_robustness_spei.py
```

5. **Maps:** in QGIS 3.x or 4.x, set `REPO` at the top of each script in `qgis/` to the folder where this repository sits, then run in the Python console:

```python
exec(open(r"C:\path\to\cdhe-nigeria\qgis\qgis_study_area_map.py", encoding="utf-8").read())
exec(open(r"C:\path\to\cdhe-nigeria\qgis\qgis_result_maps.py", encoding="utf-8").read())
```

## Data sources

ERA5-Land (Copernicus Climate Change Service), CHIRPS v2.0 (Climate Hazards Center, UC Santa Barbara), MODIS MOD13A2 v061 (NASA LP DAAC), NOAA OISST v2.1, Copernicus Global Land Cover (epoch 2019) and GMTED2010 (USGS), all accessed through Google Earth Engine. Boundary layers come from Natural Earth. The raw inputs are not redistributed here; the scripts in `gee/` re-create them.

## Licence

Code: MIT (see `LICENSE`). Derived data in `results/` and the figures in `figures/`: CC BY 4.0.

## Citation

Please cite the paper and this archive (see `CITATION.cff`).

## Contact

Temitope Benedict Waheeb, Department of Geography, University of Ibadan, Nigeria. waheebtemitope@gmail.com · ORCID [0009-0009-2401-6481](https://orcid.org/0009-0009-2401-6481)
