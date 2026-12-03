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
var PERIODS = [['2011-01-01', '2021-01-01']];   // rerun: dew point 2011-2020 only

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

var ERA5_VARS = ['td'];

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

