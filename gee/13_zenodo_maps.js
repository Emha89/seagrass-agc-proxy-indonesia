// =============================================================================
// 13_zenodo_maps.js
// Map files for the Zenodo data package: one GeoTIFF per region with
//   AGC_2017 ... AGC_2024  AGC (gC m-2) of 10_agc_model.js (agc_YYYY)
//   dist_class             distance from the pixel to the nearest AGC sample
//                          of any survey year:
//                            1  <= 1 km
//                            2  1-2 km
//                            3  2-5 km
//                            4  > 5 km
// The classes are coarse on purpose: the package holds no sample coordinates.
// Mapped extent, AGC samples and distance as in 11_distance_to_field_samples.js
// (presence probability >= 0.8 in any year 2017-2024; samples with
// 0 < AGC_pred <= 2000 from training_gse_2018 ... 2023).
//
// Output (Google Drive, folder Zenodo_Paper3):
//   AGC_<REGION>_2017_2024.tif   10 m, UTM zone of the region, no data = -9999
// Copy the files to result/zenodo_maps/ and run R/zenodo/export_zenodo_data.R.
// A large region may be split into several tiles; keep all of them.
// =============================================================================

// -----------------------------------------------------------------------------
// CONFIGURATION
// -----------------------------------------------------------------------------
var ASSET_ROOT = 'projects/YOUR-GEE-PROJECT/assets/YOUR-FOLDER';   // your own GEE asset folder
var REGIONS    = ['Bintan', 'Karimunjawa', 'Komodo', 'Rote', 'Manado', 'Ayau'];

var RESPONSE      = 'AGC_pred';
var TRAIN_YEARS   = [2018, 2019, 2020, 2021, 2022, 2023];
var MAP_YEARS     = [2017, 2018, 2019, 2020, 2021, 2022, 2023, 2024];
var EXTENT_YEARS  = MAP_YEARS;
var PROB_THRESHOLD = 0.8;
var CLASS_LIMITS  = [1000, 2000, 5000];   // upper limits (m) of classes 1-3
var SEARCH_RADIUS = 50000;
var SCALE  = 10;
var FOLDER = 'Zenodo_Paper3';

var TRAIN_PREFIX   = ASSET_ROOT + '/training_gse_';
var PA_PROB_PREFIX = ASSET_ROOT + '/presence_prob_';
var AGC_PREFIX     = ASSET_ROOT + '/agc_';
var regionsFc = ee.FeatureCollection(ASSET_ROOT + '/study_regions');
print('Region names in study_regions (must match REGIONS)', regionsFc.aggregate_array('loc'));

// -----------------------------------------------------------------------------
// 1. Seagrass extent, AGC samples and distance classes
// -----------------------------------------------------------------------------
var extent = ee.ImageCollection(EXTENT_YEARS.map(function (y) {
  return ee.Image(PA_PROB_PREFIX + y).rename('PA_prob');
})).max().gte(PROB_THRESHOLD).selfMask();

function cleanAGC(f) {
  var val = f.get(RESPONSE);
  var safeVal = ee.Algorithms.If(ee.Algorithms.IsEqual(val, 'NA'), -9999, val);
  return f.set(RESPONSE, ee.Number.parse(safeVal));
}
var samples = ee.FeatureCollection(TRAIN_YEARS.map(function (y) {
  return ee.FeatureCollection(TRAIN_PREFIX + y).map(cleanAGC);
})).flatten()
  .filter(ee.Filter.gt(RESPONSE, 0))
  .filter(ee.Filter.lte(RESPONSE, 2000));
print('AGC samples, all years (paper: 3,676)', samples.size());

var dist = samples.distance(SEARCH_RADIUS, 5).unmask(SEARCH_RADIUS);
var distClass = ee.Image(CLASS_LIMITS.length + 1);
for (var k = CLASS_LIMITS.length - 1; k >= 0; k--) {
  distClass = distClass.where(dist.lte(CLASS_LIMITS[k]), k + 1);
}
distClass = distClass.rename('dist_class');

// -----------------------------------------------------------------------------
// 2. AGC stack (one band per year) with the distance class, inside the extent
// -----------------------------------------------------------------------------
var missing = MAP_YEARS.filter(function (y) {
  try { ee.data.getAsset(AGC_PREFIX + y); return false; } catch (e) { return true; }
});
if (missing.length > 0) {
  throw new Error('AGC assets not found for years ' + missing.join(', ') + ' (' + AGC_PREFIX + 'YYYY)');
}

var agcStack = ee.Image.cat(MAP_YEARS.map(function (y) {
  return ee.Image(AGC_PREFIX + y).rename('AGC_' + y);
}));
var stack = agcStack.addBands(distClass).updateMask(extent).toFloat();

// -----------------------------------------------------------------------------
// 3. One export per region, in the UTM zone of the region centre
// -----------------------------------------------------------------------------
function utmCrs(geom) {
  var c = geom.centroid(100).coordinates().getInfo();
  var zone = Math.floor((c[0] + 180) / 6) + 1;
  var epsg = (c[1] >= 0 ? 32600 : 32700) + zone;
  return 'EPSG:' + epsg;
}

REGIONS.forEach(function (name) {
  var aoi = regionsFc.filter(ee.Filter.eq('loc', name)).geometry();
  var crs = utmCrs(aoi);
  print(name + ': export in ' + crs);
  Export.image.toDrive({
    image: stack.clip(aoi),
    description: 'AGC_' + name + '_2017_2024',
    fileNamePrefix: 'AGC_' + name + '_2017_2024',
    folder: FOLDER,
    region: aoi,
    scale: SCALE,
    crs: crs,
    maxPixels: 1e13,
    fileFormat: 'GeoTIFF',
    formatOptions: {cloudOptimized: true, noData: -9999}
  });
});

// -----------------------------------------------------------------------------
// 4. Preview
// -----------------------------------------------------------------------------
Map.centerObject(regionsFc, 5);
Map.addLayer(stack.select('AGC_2021'), {min: 0, max: 80,
  palette: ['f7fcf5', 'a1d99b', '31a354', '00441b']}, 'AGC 2021');
Map.addLayer(stack.select('dist_class'), {min: 1, max: 4,
  palette: ['08306b', '4a90c8', 'fdae6b', 'd9711c']}, 'distance class', false);
