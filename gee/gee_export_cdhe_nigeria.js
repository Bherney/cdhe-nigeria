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

// ---------------- ERA5-Land daily variables ----------------
var era5 = ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR');

function era5Daily(d) {
  var tmax = d.select('temperature_2m_max').subtract(273.15);          // °C
  var tmin = d.select('temperature_2m_min').subtract(273.15);          // °C
  var td   = d.select('dewpoint_temperature_2m').subtract(273.15);     // °C (daily mean)
  // Root-zone soil moisture 0–28 cm, thickness-weighted (m3/m3)
  var smrz = d.select('volumetric_soil_water_layer_1').multiply(7)
    .add(d.select('volumetric_soil_water_layer_2').multiply(21)).divide(28);
  // Evaporative fraction LE/(LE+H); ECMWF fluxes are positive downward, so flip sign
  var le = d.select('surface_latent_heat_flux_sum').multiply(-1);
  var h  = d.select('surface_sensible_heat_flux_sum').multiply(-1);
  var denom = le.add(h);
  var ef = le.divide(denom).updateMask(denom.gt(1e5)).clamp(0, 1.2); // mask near-zero available energy
  // Potential evaporation, mm/day (ERA5 stores evaporation as negative metres)
  var pet = d.select('potential_evaporation_sum').multiply(-1000);
  return {tmax: tmax, tmin: tmin, td: td, smrz: smrz, ef: ef, pet: pet};
}

var ERA5_VARS = ['tmax', 'tmin', 'td', 'smrz', 'ef', 'pet'];

function exportStack(col, name, start, end) {
  var stack = col.toBands().unmask(NODATA).toFloat();
  var tag = start.slice(0, 4) + '_' + (parseInt(end.slice(0, 4), 10) - 1);
  Export.image.toDrive({
    image: stack,
    description: 'CDHE_' + name + '_' + tag,
    folder: FOLDER,
    fileNamePrefix: 'CDHE_' + name + '_' + tag,
    region: REGION,
    crs: CRS,
    crsTransform: TRANSFORM,
    maxPixels: 1e10,
    fileFormat: 'GeoTIFF'
  });
}

PERIODS.forEach(function (p) {
  var col = era5.filterDate(p[0], p[1]);
  ERA5_VARS.forEach(function (v) {
    var vc = col.map(function (d) {
      var img = era5Daily(d)[v];
      return toGrid(img).rename(v)
        .set('system:time_start', d.get('system:time_start'));
    });
    exportStack(vc, v, p[0], p[1]);
  });
});

// ---------------- CHIRPS daily precipitation ----------------
var chirps = ee.ImageCollection('UCSB-CHG/CHIRPS/DAILY');
PERIODS.forEach(function (p) {
  var pc = chirps.filterDate(p[0], p[1]).map(function (d) {
    return toGrid(d.select('precipitation')).rename('pr')
      .set('system:time_start', d.get('system:time_start'));
  });
  exportStack(pc, 'pr', p[0], p[1]);
});

// ---------------- MODIS NDVI, monthly means 2000-03 to 2025-12 ----------------
var modis = ee.ImageCollection('MODIS/061/MOD13A2').select('NDVI');
var months = ee.List.sequence(0, (2025 - 2000) * 12 + 9);   // Mar 2000 .. Dec 2025
var ndviMonthly = ee.ImageCollection(months.map(function (m) {
  var start = ee.Date('2000-03-01').advance(m, 'month');
  var img = modis.filterDate(start, start.advance(1, 'month')).mean().multiply(0.0001);
  return toGrid(img.reproject({crs: CRS, scale: 1000})).rename('ndvi')
    .set('system:time_start', start.millis(), 'system:index', start.format('YYYYMM'));
}));
Export.image.toDrive({
  image: ndviMonthly.toBands().unmask(NODATA).toFloat(),
  description: 'CDHE_ndvi_monthly_2000_2025',
  folder: FOLDER,
  fileNamePrefix: 'CDHE_ndvi_monthly_2000_2025',
  region: REGION, crs: CRS, crsTransform: TRANSFORM, maxPixels: 1e10
});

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

// ---------------- Monthly SST indices (driver variables), 1982–2025 ----------------
var oisst = ee.ImageCollection('NOAA/CDR/OISST/V2_1').select('sst');
var boxes = {
  ATL3:  ee.Geometry.Rectangle([-20, -3, 0, 3], null, false),        // Atlantic Niño
  NINO34: ee.Geometry.Rectangle([-170, -5, -120, 5], null, false),   // Niño 3.4
  TNA:   ee.Geometry.Rectangle([-55, 5.5, -15, 23.5], null, false),  // Tropical North Atlantic
  MED:   ee.Geometry.Rectangle([0, 32, 30, 42], null, false)         // Mediterranean
};
var sstMonths = ee.List.sequence(0, (2025 - 1982 + 1) * 12 - 1);
var sstTable = ee.FeatureCollection(sstMonths.map(function (m) {
  var start = ee.Date('1982-01-01').advance(m, 'month');
  var img = oisst.filterDate(start, start.advance(1, 'month')).mean().multiply(0.01); // °C
  var props = {month: start.format('YYYY-MM')};
  var f = ee.Feature(null, props);
  Object.keys(boxes).forEach(function (k) {
    var val = img.reduceRegion({reducer: ee.Reducer.mean(), geometry: boxes[k],
                                scale: 27830, maxPixels: 1e9}).get('sst');
    f = f.set(k, val);
  });
  return f;
}));
Export.table.toDrive({
  collection: sstTable,
  description: 'CDHE_sst_indices_monthly_1982_2025',
  folder: FOLDER,
  fileNamePrefix: 'CDHE_sst_indices_monthly_1982_2025',
  fileFormat: 'CSV'
});

print('Tasks created: 6 ERA5-Land variables x 5 periods, CHIRPS x 5 periods, ' +
      'NDVI monthly, static layers, SST indices = 38 exports.');
print('Grid: 0.25 deg, 50 columns x 40 rows. NoData = -9999.');
