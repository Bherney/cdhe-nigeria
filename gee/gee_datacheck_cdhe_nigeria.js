/**************************************************************************
 * CDHE Nigeria: DATA CHECK before export
 * 1) Days present per period vs days expected (missing dates)
 * 2) Per-pixel valid-day counts over Nigeria (gaps/voids in time)
 * 3) Spatial coverage of the 0.25° grid over Nigeria (voids in space)
 **************************************************************************/
var CRS = 'EPSG:4326';
var TRANSFORM = [0.25, 0, 2.5, 0, -0.25, 14.0];
var START = '1981-01-01', END = '2026-01-01';
var nigeria = ee.FeatureCollection('FAO/GAUL/2015/level0')
  .filter(ee.Filter.eq('ADM0_NAME', 'Nigeria'));
var geom = nigeria.geometry();
var expectedDays = ee.Date(END).difference(ee.Date(START), 'day');

var era5 = ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR').filterDate(START, END);
var chirps = ee.ImageCollection('UCSB-CHG/CHIRPS/DAILY').filterDate(START, END);

// ---------- 1) Dates present ----------
print('Expected days 1981-2025:', expectedDays);
print('ERA5-Land days present:', era5.size());
print('CHIRPS days present:', chirps.size());
print('ERA5-Land first / last date:',
  ee.Date(era5.aggregate_min('system:time_start')).format('YYYY-MM-dd'),
  ee.Date(era5.aggregate_max('system:time_start')).format('YYYY-MM-dd'));
print('CHIRPS first / last date:',
  ee.Date(chirps.aggregate_min('system:time_start')).format('YYYY-MM-dd'),
  ee.Date(chirps.aggregate_max('system:time_start')).format('YYYY-MM-dd'));

// Days per year (catches missing days inside the record)
var years = ee.List.sequence(1981, 2025);
var perYear = ee.FeatureCollection(years.map(function (y) {
  var s = ee.Date.fromYMD(y, 1, 1), e = s.advance(1, 'year');
  return ee.Feature(null, {
    year: y,
    expected: e.difference(s, 'day'),
    era5: era5.filterDate(s, e).size(),
    chirps: chirps.filterDate(s, e).size()
  });
}));
var badYears = perYear.map(function (f) {
    return f.set('era5_missing', ee.Number(f.get('expected')).subtract(f.get('era5')),
                 'chirps_missing', ee.Number(f.get('expected')).subtract(f.get('chirps')));
  })
  .filter(ee.Filter.or(ee.Filter.gt('era5_missing', 0), ee.Filter.gt('chirps_missing', 0)));
print('Years with missing days (empty list = none missing):', badYears);

// ---------- 2) Per-pixel valid-day counts over Nigeria ----------
function derived(d) {
  var le = d.select('surface_latent_heat_flux_sum').multiply(-1);
  var h  = d.select('surface_sensible_heat_flux_sum').multiply(-1);
  var denom = le.add(h);
  var ef = le.divide(denom).updateMask(denom.gt(1e5)).rename('ef');
  var smrz = d.select('volumetric_soil_water_layer_1').multiply(7)
    .add(d.select('volumetric_soil_water_layer_2').multiply(21)).divide(28).rename('smrz');
  return d.select(['temperature_2m_max', 'temperature_2m_min', 'dewpoint_temperature_2m',
                   'potential_evaporation_sum'], ['tmax', 'tmin', 'td', 'pet'])
          .addBands(smrz).addBands(ef);
}
var era5Count = era5.map(derived).count();           // valid days per pixel, per variable
var chirpsCount = chirps.select('precipitation').count().rename('pr');

function summarise(img, scale, label) {
  var stats = img.reduceRegion({
    reducer: ee.Reducer.min().combine(ee.Reducer.mean(), null, true),
    geometry: geom, scale: scale, maxPixels: 1e10, bestEffort: true});
  print(label + ' valid days per pixel over Nigeria (min / mean):', stats);
}
summarise(era5Count, 11132, 'ERA5-Land');
summarise(chirpsCount, 5566, 'CHIRPS');

// Pixels with ANY missing day, per variable
var gapPix = era5Count.lt(ee.Image.constant(expectedDays)).selfMask();
print('ERA5-Land pixels with gaps (count per variable):',
  gapPix.reduceRegion({reducer: ee.Reducer.count(), geometry: geom, scale: 11132,
                       maxPixels: 1e10}));
print('CHIRPS pixels with gaps:',
  chirpsCount.lt(ee.Image.constant(expectedDays)).selfMask()
    .reduceRegion({reducer: ee.Reducer.count(), geometry: geom, scale: 5566, maxPixels: 1e10}));

// Map the gaps so they can be seen
Map.centerObject(nigeria, 6);
Map.addLayer(era5Count.select('ef'), {min: 0, max: expectedDays.getInfo(), palette: ['red', 'yellow', 'green']},
  'EF valid days');
Map.addLayer(era5Count.select('tmax'), {min: 0, max: expectedDays.getInfo(), palette: ['red', 'yellow', 'green']},
  'Tmax valid days', false);
Map.addLayer(nigeria.style({color: 'black', fillColor: '00000000'}), {}, 'Nigeria');

// ---------- 3) Spatial coverage of the 0.25° grid ----------
function toGrid(img) {
  return img.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 1024})
            .reproject({crs: CRS, crsTransform: TRANSFORM});
}
var nigCells = ee.Image.constant(0).paint(nigeria, 1).reproject({crs: CRS, scale: 1000});
nigCells = toGrid(nigCells).gt(0).selfMask().rename('nigeria');
var day1 = derived(era5.first());
var gridTmax = toGrid(day1.select('tmax')).mask().gt(0).rename('tmax_has_data');
var gridPr = toGrid(chirps.first().select('precipitation')).mask().gt(0).rename('pr_has_data');
var cov = nigCells.addBands(gridTmax.updateMask(nigCells)).addBands(gridPr.updateMask(nigCells));
print('0.25° cells touching Nigeria / with ERA5 data / with CHIRPS data:',
  cov.reduceRegion({reducer: ee.Reducer.sum(), crs: CRS, crsTransform: TRANSFORM,
                    geometry: ee.Geometry.Rectangle([2.5, 4.0, 15.0, 14.0], null, false),
                    maxPixels: 1e9}));
Map.addLayer(gridTmax.updateMask(nigCells), {min: 0, max: 1, palette: ['red', 'blue']},
  '0.25° cells with ERA5 data (red = void)', false);
