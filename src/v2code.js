
/*
 EHB466E | Sazlidere 2018–2025 | Interim demonstration
 RUN: paste all into https://code.earthengine.google.com/ and Run.
 All results are newly computed; do NOT copy values from old code into new tables.
 Published baseline: Zha, Gao & Ni (2003), NDBI/NDVI binary recoding
 with 5x5 median spatial filtering, adapted from Landsat TM to Sentinel-2.
 Original 2003 paper: https://doi.org/10.1080/01431160210144570
 Proposed: NDVI vegetation-loss filter + NDBI gain and 2025 built signature.
 NOTE: Dynamic World is a supplementary satellite-derived reference, NOT ground truth.
*/

// 1 | Fixed pilot region: NOT an administrative or watershed boundary.
var region = ee.Geometry.Rectangle([28.62, 41.10, 28.78, 41.20]);
var SCALE = 20;

// 2 | Same season, same processing, both years.
function clearSky(img) {
  var s = img.select('SCL');
  var good = s.neq(0).and(s.neq(1)).and(s.neq(3))
    .and(s.neq(8)).and(s.neq(9)).and(s.neq(10)).and(s.neq(11));
  return img.updateMask(good);
}
function composite(year) {
  var col = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(region)
    .filterDate(year + '-06-01', year + '-10-01')
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 70))
    .map(clearSky)
    .select(['B2','B3','B4','B8','B11']);
  print('Sentinel-2 scenes ' + year, col.size());
  return col.median().clip(region);
}
function withIndices(im) {
  return im.addBands(im.normalizedDifference(['B8','B4']).rename('NDVI'))
    .addBands(im.normalizedDifference(['B11','B8']).rename('NDBI'));
}
var a = withIndices(composite(2018));
var b = withIndices(composite(2025));
var valid = a.select('NDVI').mask().and(b.select('NDVI').mask())
  .and(a.select('NDBI').mask()).and(b.select('NDBI').mask());

// 3 | A rule-based translation of the Zha et al. binary logic:
// NDBI > 0 and NDVI <= 0, followed by 5-pixel median filtering.
// The original method maps built-up vs other, NOT direct change.
// Here we apply it to both years and compare built-state transitions.
function zhaBuilt(im) {
  var codeNDVI = im.select('NDVI').gt(0);
  var codeNDBI = im.select('NDBI').gt(0);
  return codeNDBI.and(codeNDVI.not())
    .focal_median({radius: 2, kernelType: 'square', units: 'pixels'})
    .rename('built').updateMask(valid).toByte();
}
var zha2018 = zhaBuilt(a);
var zha2025 = zhaBuilt(b);
var benchmark = zha2018.not().and(zha2025).rename('benchmark')
  .updateMask(valid).toByte();

// 4 | Proposed conservative vegetation-to-built transition rule.
// These thresholds are exploratory, NOT tuned/validated ground truth.
var veg2018 = a.select('NDVI').gt(0.35);
var vegetationLoss = veg2018.and(b.select('NDVI').lte(0.35));
var ndbiGain = b.select('NDBI').subtract(a.select('NDBI'));
var proposed = veg2018
  .and(b.select('NDVI').lt(0.25))
  .and(b.select('NDBI').gt(0))
  .and(ndbiGain.gt(0.10))
  .rename('proposed').updateMask(valid).toByte();

// Ablation: remove NDBI evidence but keep identical vegetation gates.
var ablation = veg2018.and(b.select('NDVI').lt(0.25))
  .rename('ablation').updateMask(valid).toByte();

// 5 | Satellite-derived secondary check (not independent labels).
function dynamicWorld(year) {
  var col = ee.ImageCollection('GOOGLE/DYNAMICWORLD/V1')
    .filterBounds(region).filterDate(year + '-06-01', year + '-10-01');
  print('DW scenes ' + year, col.size());
  return col.select('label').mode().clip(region);
}
var dwA = dynamicWorld(2018), dwB = dynamicWorld(2025);
var dwValid = valid.and(dwA.mask()).and(dwB.mask());
var dwVegA = dwA.gte(1).and(dwA.lte(5));
var dwChange = dwVegA.and(dwB.eq(6)).rename('dw_change').updateMask(dwValid);
var agreement = proposed.and(dwChange).rename('agreement').updateMask(dwValid);

// 6 | Area metrics for all masks, all on consistent 20-m grid.
function km2(mask) {
  var val = ee.Image.pixelArea().divide(1e6).rename('km2')
    .updateMask(mask).reduceRegion({
      reducer: ee.Reducer.sum(), geometry: region,
      scale: SCALE, maxPixels: 1e9, tileScale: 4
    }).get('km2');
  return ee.Number(ee.Algorithms.If(val, val, 0));
}

print('========= INTERIM COMPARISON (km2) =========');
print('Study area', region.area().divide(1e6));
print('NDVI vegetation 2018', km2(veg2018.updateMask(valid)));
print('NDVI vegetation 2025', km2(b.select('NDVI').gt(0.35).updateMask(valid)));
print('NDVI vegetation loss', km2(vegetationLoss.updateMask(valid)));
print('Zha-adapted built transition', km2(benchmark));
print('Proposed NDVI + NDBI conversion', km2(proposed));
print('Ablation (without NDBI)', km2(ablation));
print('DW vegetation-to-built transition', km2(dwChange));
print('Proposed vs DW overlap', km2(agreement));
print('OVERLAP/PROPOSED % (not accuracy)', ee.Algorithms.If(
  km2(proposed).gt(0), km2(agreement).divide(km2(proposed)).multiply(100), 0));

// 7 | Diagnostic zones: useful for selecting independent reference points.
// 0=neither, 1=both, 2=proposed-only, 3=DW-only.
var zone = ee.Image(0).where(proposed.and(dwChange),1)
  .where(proposed.and(dwChange.not()),2)
  .where(proposed.not().and(dwChange),3)
  .rename('zone').updateMask(dwValid).toByte();

// 8 | Export candidate locations, not self-labeled ground truth.
// Inspect independently dated imagery and label:
// 1=real vegetation->built, 0=not, blank=uncertain.
// Do not optimize on test labels.
var refs = zone.stratifiedSample({
  numPoints: 20,
  classBand: 'zone',
  classValues: [0,1,2,3],
  classPoints: [30,20,30,30],
  region: region, scale: SCALE, seed: 466,
  geometries: true, tileScale: 4
});

var sampled = proposed.addBands(benchmark).addBands(ablation)
  .addBands(dwChange.toByte()).addBands(a.select('NDVI').rename('ndvi18'))
  .addBands(b.select('NDVI').rename('ndvi25'))
  .addBands(b.select('NDBI').rename('ndbi25'));

var referenceTemplate = sampled.sampleRegions({
  collection: refs, properties: ['zone'], scale: SCALE, geometries: true
}).map(function(f) {
  var xy = f.geometry().coordinates();
  return f.set({longitude: xy.get(0), latitude: xy.get(1),
    reference_label: '', reference_source: '', reference_date_2018: '',
    reference_date_2025: '', notes: ''});
});

print('Reference candidates generated', referenceTemplate.size());

Export.table.toDrive({
  collection: referenceTemplate,
  description: 'Sazlidere_reference_candidates',
  fileFormat: 'CSV'
});

// 9 | Demo maps. Toggle one layer at a time for clarity.
var rgb = {bands:['B4','B3','B2'],min:0,max:3000};

Map.addLayer(a,rgb,'RGB 2018',false);
Map.addLayer(b,rgb,'RGB 2025',true);

Map.addLayer(
  a.select('NDVI'),
  {min:0,max:.8,palette:['7f5539','fef08a','15803d']},
  'NDVI 2018',false
);

Map.addLayer(
  b.select('NDVI'),
  {min:0,max:.8,palette:['7f5539','fef08a','15803d']},
  'NDVI 2025',false
);

Map.addLayer(
  b.select('NDBI'),
  {min:-.4,max:.4,palette:['1d4ed8','ffffff','b91c1c']},
  'NDBI 2025',false
);

Map.addLayer(
  vegetationLoss.selfMask(),
  {palette:['f97316']},
  'NDVI vegetation loss',false
);

Map.addLayer(
  benchmark.selfMask(),
  {palette:['22d3ee']},
  'Zha-adapted transition',false
);

Map.addLayer(
  proposed.selfMask(),
  {palette:['e879f9']},
  'Proposed conversion',true
);

Map.addLayer(
  dwChange.selfMask(),
  {palette:['14b8a6']},
  'Dynamic World conversion',false
);

Map.addLayer(
  zone.selfMask(),
  {min:1,max:3,palette:['16a34a','ef4444','2563eb']},
  'Diagnostic zones',false
);

Map.addLayer(
  ee.Image().byte().paint(region,1,2),
  {palette:['f8fafc']},
  'Pilot boundary',true
);

Map.centerObject(region,11);

print('Ready. For CSV: open Tasks > RUN > Export to Google Drive.');


/*
 =========================================
 10. ANNUAL ANALYSIS: 2018-2025
 =========================================
 Uses existing composite(), withIndices(),
 a, region and km2() from the previous code.
*/

var years = [
  2018, 2019, 2020, 2021,
  2022, 2023, 2024, 2025
];

var annualResults = [];
var baseVegetation = a.select('NDVI').gt(0.35);

// Process each year
years.forEach(function(year) {

  // Reuse existing image for 2018 and 2025
  var img;

  if (year === 2018) {
    img = a;
  } else if (year === 2025) {
    img = b;
  } else {
    img = withIndices(composite(year));
  }

  var ndvi = img.select('NDVI');
  var ndbi = img.select('NDBI');

  // Pixels observed in both 2018 and this year
  var pairValid = a.select('NDVI').mask()
    .and(a.select('NDBI').mask())
    .and(ndvi.mask())
    .and(ndbi.mask());

  // Vegetation in the selected year
  var vegetation = ndvi.gt(0.35)
    .updateMask(pairValid);

  // Vegetation change relative to 2018
  var loss = baseVegetation
    .and(ndvi.lte(0.35))
    .updateMask(pairValid);

  // NDBI change relative to 2018
  var ndbiChange = ndbi.subtract(
    a.select('NDBI')
  );

  // Candidate conversion since 2018
  var conversionAnnual = baseVegetation
    .and(ndvi.lt(0.25))
    .and(ndbi.gt(0))
    .and(ndbiChange.gt(0.10))
    .updateMask(pairValid);

  var vegArea = km2(vegetation);
  var lossArea = km2(loss);
  var conversionArea = km2(conversionAnnual);

  annualResults.push(ee.Feature(null, {
    year: year,
    vegetation_km2: vegArea,
    loss_from_2018_km2: lossArea,
    candidate_from_2018_km2: conversionArea
  }));

  // Add annual conversion map (hidden)
  Map.addLayer(
    conversionAnnual.selfMask(),
    {palette: ['ff00ff']},
    'Candidate conversion ' + year,
    false
  );
});

// Results table
var annualTable = ee.FeatureCollection(
  annualResults
).sort('year');

print('====== ANNUAL RESULTS ======');
print(annualTable);

// Chart 1: Vegetation area
var vegetationChart = ui.Chart.feature.byFeature(
  annualTable,
  'year',
  ['vegetation_km2']
).setOptions({
  title: 'Vegetation Area (2018-2025)',
  hAxis: {title: 'Year', format: '####'},
  vAxis: {title: 'Area (km2)'},
  lineWidth: 2,
  pointSize: 5
});

print(vegetationChart);

// Chart 2: Candidate conversion since 2018
var conversionChart = ui.Chart.feature.byFeature(
  annualTable,
  'year',
  ['candidate_from_2018_km2']
).setOptions({
  title: 'Candidate Built-Up Conversion Relative to 2018',
  hAxis: {title: 'Year', format: '####'},
  vAxis: {title: 'Area (km2)'},
  lineWidth: 2,
  pointSize: 5
});

print(conversionChart);

// Export table
Export.table.toDrive({
  collection: annualTable,
  description: 'Sazlidere_Annual_Results_2018_2025',
  fileFormat: 'CSV'
});

print('Annual analysis completed.');

