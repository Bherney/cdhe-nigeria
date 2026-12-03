/**************************************************************************
 * Compound drought–heatwave events (CDHE) in Nigeria, 1981–2025
 * Paper 1 data export (Google Earth Engine Code Editor)
 *
 * Reduces daily data inside Earth Engine before export:
 *   - 0.25° grid (50 x 40 cells, lon 2.5–15.0 E, lat 4.0–14.0 N)
 *   - only the 7 daily variables the analysis needs
 *   - one multi-band GeoTIFF per variable per period (band = one day)
 *
 * Exports go to Google Drive folder "CDHE_Nigeria".
 * After clicking Run, open the Tasks tab and Run each task.
 **************************************************************************/

// ---------------- Settings ----------------
var FOLDER = 'CDHE_Nigeria';
var CRS = 'EPSG:4326';
var TRANSFORM = [0.25, 0, 2.5, 0, -0.25, 14.0];   // 0.25° grid, top-left at 2.5E, 14N
var REGION = ee.Geometry.Rectangle([2.5, 4.0, 15.0, 14.0], null, false);
var NODATA = -9999;

// Daily periods (end date is exclusive)
var PERIODS = [
  ['1981-01-01', '1991-01-01'],
  ['1991-01-01', '2001-01-01'],
  ['2001-01-01', '2011-01-01'],
  ['2011-01-01', '2021-01-01'],
  ['2021-01-01', '2026-01-01']
];

// Nigeria boundary (for display and the static mask)
var nigeria = ee.FeatureCollection('FAO/GAUL/2015/level0')
  .filter(ee.Filter.eq('ADM0_NAME', 'Nigeria'));
Map.centerObject(nigeria, 6);
Map.addLayer(nigeria.style({color: 'black', fillColor: '00000000'}), {}, 'Nigeria');

// Aggregate any image to the 0.25° grid by area-weighted mean
function toGrid(img) {
  return img.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 1024})
            .reproject({crs: CRS, crsTransform: TRANSFORM});
}

// ---------------- Static layers: Nigeria mask, cropland fraction, elevation ----------------
// Aggregated straight to the 0.25 deg grid; bestEffort lets Earth Engine read a coarser
// pyramid level when the full-resolution input would be too large (avoids pixel-limit errors).
function toGridBE(img) {
  return img.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 65535, bestEffort: true})
            .reproject({crs: CRS, crsTransform: TRANSFORM});
}
var nigMask = ee.Image.constant(0).paint(nigeria, 1).rename('nigeria')
  .setDefaultProjection({crs: CRS, scale: 500});
// Cropland fraction (0-1) from Copernicus Global Land Cover 100 m (2019), crops cover fraction.
var crop = ee.Image('COPERNICUS/Landcover/100m/Proba-V-C3/Global/2019')
  .select('crops-coverfraction').divide(100).rename('cropland');
// Elevation from GMTED2010 (7.5 arc-second, ~250 m, mean elevation); light enough for a 0.25 deg grid.
var elev = ee.Image('USGS/GMTED2010_FULL').select('mea').rename('elevation');
var staticImg = toGridBE(nigMask).addBands(toGridBE(crop)).addBands(toGridBE(elev)).toFloat();
Export.image.toDrive({
  image: staticImg.unmask(NODATA),
  description: 'CDHE_static_mask_cropland_elev',
  folder: FOLDER,
  fileNamePrefix: 'CDHE_static_mask_cropland_elev',
  region: REGION, crs: CRS, crsTransform: TRANSFORM, maxPixels: 1e10
});

