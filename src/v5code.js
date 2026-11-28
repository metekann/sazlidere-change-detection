/*
 v5 - VALIDATION MODULE (Member 3: Umut)
 Responsible member: Umut - reference point design, labelling,
 accuracy assessment and presentation of validation results.
 Adds to v4: section 12 (250 stratified reference points,
 exported as CSV for manual labelling) and section 13
 (precision, recall, F1 and IoU for each method).
 Sections 1-11 are unchanged from v4.
*/

/*
 EHB 466E - Sazlidere Project
 Annual Monitoring of Vegetation-to-Built-Up
 Land Conversion (2018-2025)

 Google Earth Engine - v3

 Study area: Sazlidere, Istanbul
 Note: The study boundary is an approximate
 rectangle, not an official watershed boundary.

 Results are preliminary and not yet validated
 against independent reference data.
*/

// ========================================
// 1. STUDY AREA AND SETTINGS
// ========================================

var region = ee.Geometry.Rectangle([
  28.62, 41.10, 28.78, 41.20
]);

var YEARS = [
  2018, 2019, 2020, 2021,
  2022, 2023, 2024, 2025
];

var SCALE = 20;
var CRS = 'EPSG:32635';
var GRID = ee.Projection(CRS).atScale(SCALE);
var VEG_2018 = 0.35;
var VEG_NOW = 0.25;
var NDBI_NOW = 0.0;
var NDBI_GAIN = 0.10;

// ========================================
// 2. SENTINEL-2 DATA
// ========================================

function clearSky(image) {

  var scl = image.select('SCL');

  var mask = scl.neq(0)
    .and(scl.neq(1))
    .and(scl.neq(3))
    .and(scl.neq(8))
    .and(scl.neq(9))
    .and(scl.neq(10))
    .and(scl.neq(11));

  return image.updateMask(mask);
}

// Align Sentinel-2 bands to a common 20 m grid
function alignBands(image) {

  // Aggregate 10 m bands to 20 m
  var bands10m = image
    .select(['B2', 'B3', 'B4', 'B8'])
    .reduceResolution({
      reducer: ee.Reducer.mean(),
      maxPixels: 64
    })
    .reproject(GRID);

  // Align native 20 m SWIR band
  var bands20m = image
    .select('B11')
    .reproject(GRID);

  return bands10m
    .addBands(bands20m)
    .copyProperties(image, ['system:time_start']);
}

function loadYear(year) {

  var collection = ee.ImageCollection(
    'COPERNICUS/S2_SR_HARMONIZED'
  )
    .filterBounds(region)
    .filterDate(
      year + '-06-01',
      year + '-10-01'
    )
    .filter(
      ee.Filter.lt(
        'CLOUDY_PIXEL_PERCENTAGE', 70
      )
    )
    .map(clearSky)
    .map(alignBands);

  print(
    'Sentinel-2 images - ' + year,
    collection.size()
  );

  var image = collection.median()
  .setDefaultProjection(GRID)
  .clip(region);

  var ndvi = image.normalizedDifference([
    'B8', 'B4'
  ]).rename('NDVI');

  var ndbi = image.normalizedDifference([
    'B11', 'B8'
  ]).rename('NDBI');

  var dw = ee.ImageCollection(
    'GOOGLE/DYNAMICWORLD/V1'
  )
    .filterBounds(region)
    .filterDate(
      year + '-06-01',
      year + '-10-01'
    )
    .select('label')
    .mode()
    .rename('DW')
    .reproject(GRID)
    .clip(region);

  return {
    year: year,
    rgb: image,
    ndvi: ndvi,
    ndbi: ndbi,
    dw: dw
  };
}

// Load all eight years
var annual = YEARS.map(loadYear);

var first = annual[0];

// ========================================
// 3. COMMON VALID AREA
// ========================================

// Use only pixels with valid NDVI and NDBI
// in every year.

var commonMask = ee.Image.constant(1)
  .clip(region);

annual.forEach(function(x) {

  commonMask = commonMask
    .and(x.ndvi.mask())
    .and(x.ndbi.mask());

});

commonMask = commonMask
  .rename('valid')
  .selfMask();

// Vegetation in 2018
var initialVegetation = first.ndvi
  .gt(VEG_2018)
  .updateMask(commonMask);

// ========================================
// 4. PUBLISHED METHOD ADAPTATION
// ========================================

/*
 Zha, Gao & Ni (2003)

 NDBI / NDVI binary classification
 with spatial filtering.

 This is an adaptation to Sentinel-2,
 not an exact reproduction of the
 original Landsat methodology.
*/

function zhaInspiredBuilt(x) {

  var candidate = x.ndbi.gt(0)
    .and(x.ndvi.lte(0));

  return candidate
    .focal_median({
      radius: 2,
      kernelType: 'square',
      units: 'pixels'
    })
    .updateMask(commonMask);
}

var benchmark2018 = zhaInspiredBuilt(first);

// ========================================
// 5. ANNUAL CLASSIFICATION
// ========================================

annual.forEach(function(x) {

  // Vegetation in the current year
  x.vegetation = x.ndvi.gt(VEG_2018)
    .updateMask(commonMask);

  // Vegetation loss relative to 2018
  x.vegetationLoss = initialVegetation
    .and(x.ndvi.lte(VEG_2018))
    .updateMask(commonMask);

  // Change in NDBI relative to 2018
  x.ndbiChange = x.ndbi.subtract(
    first.ndbi
  );

  // Method without NDBI (ablation)
  x.ablation = initialVegetation
    .and(x.ndvi.lt(VEG_NOW))
    .updateMask(commonMask);

  // Our NDVI + NDBI method
  x.candidate = x.ablation
    .and(x.ndbi.gt(NDBI_NOW))
    .and(x.ndbiChange.gt(NDBI_GAIN))
    .updateMask(commonMask);

  // Published benchmark adaptation
  x.benchmarkBuilt = zhaInspiredBuilt(x);

  x.benchmarkChange = benchmark2018.not()
    .and(x.benchmarkBuilt)
    .updateMask(commonMask);

  // Dynamic World built-up class
  x.dwBuilt = x.dw.eq(6)
    .updateMask(commonMask)
    .updateMask(x.dw.mask());

});

// ========================================
// 6. TWO-YEAR PERSISTENCE
// ========================================

/*
 If a pixel satisfies our conversion rules
 in two consecutive years, it becomes a
 stronger candidate for persistent change.

 Example:
 2023 = candidate
 2024 = candidate
 -> confirmed by our two-year rule

 This is NOT independent proof of a building.
*/

var cumulative = ee.Image.constant(0)
  .clip(region)
  .updateMask(commonMask)
  .eq(1);

annual.forEach(function(x, index) {

  if (index === 0) {

    x.twoYear = cumulative;

  } else {

    x.twoYear = annual[index - 1]
      .candidate
      .and(x.candidate)
      .updateMask(commonMask);

    cumulative = cumulative
      .or(x.twoYear)
      .updateMask(commonMask);
  }

  x.cumulative = cumulative;
});

// ========================================
// 6.1. YEAR-TO-YEAR CHANGE ANALYSIS
// ========================================

annual.forEach(function(x, index) {

  // No previous year for 2018
  if (index === 0) {

    x.yearlyConversion = ee.Image.constant(0)
      .setDefaultProjection(GRID)
      .clip(region)
      .updateMask(commonMask)
      .rename('yearly_conversion');

  } else {

    var previous = annual[index - 1];

    // Vegetation in the previous year
    var previousVegetation = previous.ndvi
      .gt(VEG_2018);

    // NDBI increase compared to previous year
    var yearlyNdbiGain = x.ndbi
      .subtract(previous.ndbi);

    // Potential conversion between consecutive years
    x.yearlyConversion = previousVegetation
      .and(x.ndvi.lt(VEG_NOW))
      .and(x.ndbi.gt(NDBI_NOW))
      .and(yearlyNdbiGain.gt(NDBI_GAIN))
      .updateMask(commonMask)
      .rename('yearly_conversion');

  }

});

// ========================================
// 6.2. ANNUAL DYNAMIC WORLD COMPARISON
// ========================================

annual.forEach(function(x, index) {

  if (index === 0) {

    x.dwYearlyConversion = ee.Image.constant(0)
      .setDefaultProjection(GRID)
      .clip(region)
      .updateMask(commonMask);

    x.comparisonMask = commonMask
      .and(x.dw.mask())
      .selfMask();

  } else {

    var previous = annual[index - 1];

    // Common valid pixels
    x.comparisonMask = commonMask
      .and(previous.dw.mask())
      .and(x.dw.mask())
      .selfMask();

    // Vegetation classes in previous year
    var previousVegetation = previous.dw
      .gte(1)
      .and(previous.dw.lte(5));

    // Vegetation-to-built transition
    x.dwYearlyConversion = previousVegetation
      .and(x.dw.eq(6))
      .updateMask(x.comparisonMask);

  }

  // Our method on the same valid area
  x.comparableConversion = x.yearlyConversion
    .updateMask(x.comparisonMask);

  // Areas detected by both methods
  x.yearlyOverlap = x.comparableConversion
    .and(x.dwYearlyConversion)
    .updateMask(x.comparisonMask);

});

// ========================================
// 7. AREA CALCULATIONS
// ========================================

function summaryRow(x) {

  var dwValid = commonMask
    .and(x.dw.mask())
    .selfMask();

  var pixelArea = ee.Image.pixelArea()
    .divide(1e6);

  var layers = ee.Image.cat([

    pixelArea.updateMask(commonMask)
      .rename('valid_km2'),

    pixelArea.updateMask(x.vegetation)
      .rename('vegetation_km2'),

    pixelArea.updateMask(x.vegetationLoss)
      .rename('ndvi_loss_vs_2018_km2'),

    pixelArea.updateMask(x.ablation)
      .rename('ablation_km2'),

    pixelArea.updateMask(x.candidate)
      .rename('candidate_km2'),
    
    pixelArea.multiply(x.yearlyConversion)
      .updateMask(commonMask)
      .rename('yearly_conversion_km2'),
      
    pixelArea.multiply(x.dwYearlyConversion)
      .updateMask(x.comparisonMask)
      .rename('dw_yearly_conversion_km2'),

    pixelArea.multiply(x.comparableConversion)
      .updateMask(x.comparisonMask)
      .rename('comparable_conversion_km2'),

    pixelArea.multiply(x.yearlyOverlap)
      .updateMask(x.comparisonMask)
      .rename('yearly_overlap_km2'),
   
    pixelArea.updateMask(x.twoYear)
      .rename('two_year_km2'),

    pixelArea.updateMask(x.cumulative)
      .rename('cumulative_km2'),

    pixelArea.updateMask(x.benchmarkChange)
      .rename('zha_adapted_km2'),

    pixelArea.updateMask(dwValid)
      .rename('dw_valid_km2'),

    pixelArea.updateMask(x.dwBuilt)
      .rename('dw_built_km2')

  ]);

  var values = layers.reduceRegion({
  reducer: ee.Reducer.sum(),
  geometry: region,
  crs: GRID,
  scale: SCALE,
  maxPixels: 1e9,
  tileScale: 4
});

  return ee.Feature(null, values)
    .set('year', x.year);
}

var results = ee.FeatureCollection(
  annual.map(summaryRow)
).sort('year');


 // ========================================
 // 8. CONSOLE RESULTS
 // ========================================

print('================================');
print('SAZLIDERE - ANNUAL RESULTS');
print('================================');

// ADIM 3 - START


// ADIM 3 - START

var pixelArea = ee.Image.pixelArea()
  .divide(1e6);

// Calculate both areas on the same pixel grid
var areaStats = ee.Image.cat([
  pixelArea.rename('total'),
  pixelArea.multiply(commonMask.unmask(0))
    .rename('valid')
]).reduceRegion({
  reducer: ee.Reducer.sum(),
  geometry: region,
  crs: GRID,
  scale: SCALE,
  maxPixels: 1e9,
  tileScale: 4
});

var totalArea = ee.Number(areaStats.get('total'));
var validKm2 = ee.Number(areaStats.get('valid'));

print('Total study area (km2)', totalArea);

print('Common valid area (km2)', validKm2);

print(
  'Valid coverage (%)',
  validKm2.divide(totalArea).multiply(100)
);

// ADIM 3 - END


// ADIM 3 - END

print(
  'Annual results table',
  results
);


// Projection and resolution checks

print('========== GRID CHECK ==========');

print('Target projection', GRID);

print('NDVI 2018 projection',
  annual[0].ndvi.projection());

print('NDVI 2025 projection',
  annual[7].ndvi.projection());

print('NDBI 2018 projection',
  annual[0].ndbi.projection());

print('NDBI 2025 projection',
  annual[7].ndbi.projection());

print('NDVI resolution (m)',
  annual[0].ndvi.projection().nominalScale());

print('NDBI resolution (m)',
  annual[0].ndbi.projection().nominalScale());

print('Dynamic World resolution (m)',
  annual[0].dw.projection().nominalScale());

// Annual spatial agreement statistics

var agreementResults = results
  .filter(ee.Filter.gt('year', 2018))
  .map(function(f) {

    var proposed = ee.Number(
      f.get('comparable_conversion_km2')
    );

    var dw = ee.Number(
      f.get('dw_yearly_conversion_km2')
    );

    var overlap = ee.Number(
      f.get('yearly_overlap_km2')
    );

    var union = proposed.add(dw)
      .subtract(overlap);

    return f.set({

      proposed_overlap_pct: ee.Algorithms.If(
        proposed.gt(0),
        overlap.divide(proposed).multiply(100),
        null
      ),

      dw_overlap_pct: ee.Algorithms.If(
        dw.gt(0),
        overlap.divide(dw).multiply(100),
        null
      ),

      spatial_iou_pct: ee.Algorithms.If(
        union.gt(0),
        overlap.divide(union).multiply(100),
        null
      )

    });

  });

print('Annual spatial agreement',
  agreementResults);

// ========================================
// 9. TIME SERIES CHARTS
// ========================================

// Chart 1: Annual vegetation area

var vegetationChart =
  ui.Chart.feature.byFeature(
    results,
    'year',
    ['vegetation_km2']
  )
  .setChartType('LineChart')
  .setOptions({

    title: 'Vegetation Area (2018-2025)',

    hAxis: {
      title: 'Year',
      format: '####'
    },

    vAxis: {
      title: 'Area (km2)'
    },

    lineWidth: 3,
    pointSize: 5,
    legend: {position: 'none'}

  });

print(vegetationChart);

// Chart 2: Conversion candidates

var conversionChart =
  ui.Chart.feature.byFeature(

    results,
    'year',

    [
      'candidate_km2',
      'two_year_km2',
      'cumulative_km2'
    ]

  )
  .setChartType('LineChart')
  .setOptions({

    title:
      'Candidate Conversion and Persistence',

    hAxis: {
      title: 'Year',
      format: '####'
    },

    vAxis: {
      title: 'Area (km2)'
    },

    lineWidth: 2,
    pointSize: 5

  });

print(conversionChart);

// Chart 3: Dynamic World built-up area

var dynamicWorldChart =
  ui.Chart.feature.byFeature(

    results,
    'year',
    ['dw_built_km2']

  )
  .setChartType('LineChart')
  .setOptions({

    title: 'Dynamic World Built-Up Area',

    hAxis: {
      title: 'Year',
      format: '####'
    },

    vAxis: {
      title: 'Area (km2)'
    },

    lineWidth: 2,
    pointSize: 5,
    legend: {position: 'none'}

  });

print(dynamicWorldChart);

// Chart 4: Year-to-year conversion

var yearlyConversionChart =
  ui.Chart.feature.byFeature(
    results.filter(ee.Filter.gt('year', 2018)),
    'year',
    ['yearly_conversion_km2']
  )
  .setChartType('ColumnChart')
  .setOptions({
    title: 'Year-to-Year Potential Conversion',
    hAxis: {
      title: 'End Year of Comparison',
      format: '####'
    },
    vAxis: {
      title: 'Area (km2)',
      minValue: 0
    },
    colors: ['#c026d3'],
    legend: {position: 'none'}
  });

print(yearlyConversionChart);

// Chart 5: Annual method comparison

var comparisonChart =
  ui.Chart.feature.byFeature(
    results.filter(ee.Filter.gt('year', 2018)),
    'year',
    [
      'comparable_conversion_km2',
      'dw_yearly_conversion_km2',
      'yearly_overlap_km2'
    ]
  )
  .setChartType('ColumnChart')
  .setOptions({
    title: 'Annual Conversion Comparison',
    hAxis: {
      title: 'End Year',
      format: '####'
    },
    vAxis: {
      title: 'Area (km2)',
      minValue: 0
    },
    colors: ['#c026d3', '#2563eb', '#16a34a'],
    series: {
      0: {labelInLegend: 'Proposed Method'},
      1: {labelInLegend: 'Dynamic World'},
      2: {labelInLegend: 'Spatial Overlap'}
    },
    legend: {position: 'bottom'}
  });

print(comparisonChart);

// ========================================
// 10. MAP LAYERS
// ========================================

var rgbVis = {
  bands: ['B4', 'B3', 'B2'],
  min: 0,
  max: 3000
};
// Annual RGB satellite images
annual.forEach(function(x) {

  Map.addLayer(
    x.rgb,
    rgbVis,
    'Satellite RGB ' + x.year,
    false
  );

});

Map.addLayer(
  annual[7].vegetationLoss.selfMask(),
  {palette: ['ff9830']},
  'Vegetation Loss (orange)',
  false
);

Map.addLayer(
  annual[7].candidate.selfMask(),
  {palette: ['ff00ff']},
  'Candidate Conversion 2025 (pink)',
  false
);

Map.addLayer(
  annual[7].cumulative.selfMask(),
  {palette: ['18b56b']},
  'Persistent Candidates to 2025 (green)',
  true
);

Map.addLayer(
  annual[7].dwBuilt.selfMask(),
  {palette: ['d63d34']},
  'Dynamic World Built-Up 2025 (red)',
  false
);

// Annual candidate maps
YEARS.forEach(function(year, index) {

  if (index > 0) {

    Map.addLayer(
      annual[index].candidate.selfMask(),
      {palette: ['ff00ff']},
      'Candidate Conversion ' + year,
      false
    );
  }

});

// Study area outline
Map.addLayer(

  ee.Image().byte().paint(region, 1, 2),

  {palette: ['ffff00']},

  'Study Area Boundary',
  true

);

// Consecutive-year conversion maps

annual.forEach(function(x, index) {

  if (index > 0) {

    Map.addLayer(
      x.yearlyConversion.selfMask(),
      {palette: ['c026d3']},
      'Year-to-Year ' +
        annual[index - 1].year +
        '-' + x.year,
      false
    );

  }

});

// Annual spatial comparison maps

annual.forEach(function(x, index) {

  if (index > 0) {

    var diagnostic = ee.Image.constant(0)
      .setDefaultProjection(GRID)
      .where(
        x.comparableConversion
          .and(x.dwYearlyConversion.not()), 1
      )
      .where(
        x.dwYearlyConversion
          .and(x.comparableConversion.not()), 2
      )
      .where(x.yearlyOverlap, 3)
      .updateMask(x.comparisonMask)
      .rename('diagnostic');

    Map.addLayer(
      diagnostic.selfMask(),
      {
        min: 1,
        max: 3,
        palette: ['ff00ff', '2563eb', '16a34a']
      },
      'Diagnostic ' +
        annual[index - 1].year +
        '-' + x.year,
      false
    );

  }

});

// ========================================
// Pixel-level diagnostic analysis 2024-2025
// ========================================

var prev = annual[6]; // 2024
var curr = annual[7]; // 2025

var pixelDiagnostic = ee.Image.cat([

  prev.ndvi.rename('NDVI_2024'),

  curr.ndvi.rename('NDVI_2025'),

  prev.ndbi.rename('NDBI_2024'),

  curr.ndbi.rename('NDBI_2025'),

  curr.ndvi.subtract(prev.ndvi)
    .rename('NDVI_Change'),

  curr.ndbi.subtract(prev.ndbi)
    .rename('NDBI_Change'),

  prev.dw.rename('DW_Class_2024'),

  curr.dw.rename('DW_Class_2025'),

  curr.yearlyConversion
    .rename('Proposed_Prediction'),

  curr.dwYearlyConversion
    .rename('DW_Prediction')

]).updateMask(curr.comparisonMask);

Map.addLayer(
  pixelDiagnostic,
  {},
  'Pixel Diagnostic 2024-2025',
  false
);

Map.centerObject(region, 11);

// ========================================
// 11. EXPORT RESULTS TO GOOGLE DRIVE
// ========================================

Export.table.toDrive({

  collection: results,

  description:
     'Sazlidere_Annual_v4_2018_2025',

  fileFormat: 'CSV',

  selectors: [
    'year',
    'valid_km2',
    'vegetation_km2',
    'ndvi_loss_vs_2018_km2',
    'ablation_km2',
    'candidate_km2',
    'yearly_conversion_km2',
    'dw_yearly_conversion_km2',
    'comparable_conversion_km2',
    'yearly_overlap_km2',
    'two_year_km2',
    'cumulative_km2',
    'zha_adapted_km2',
    'dw_valid_km2',
    'dw_built_km2'
  ]

});

print('Analysis completed.');
print('Export: Tasks > RUN > Google Drive');

// ========================================
// 12. REFERENCE POINTS FOR MANUAL LABELING (v5)
// ========================================

/*
 Goal: measure how accurate each method is.

 Step A (now): this section picks 250 random points
 in 5 groups and exports them as a CSV to Google Drive.

 Step B (labelling): open the CSV in Google Sheets.
 For each point, look at the location in 2018 and 2025
 (Google Earth Pro history slider, or the RGB layers here)
 and write in the 'label' column:
   1 = green area in 2018 became built-up by 2025
   0 = no such change
   2 = uncertain (cannot decide)

 Step C: upload the labeled CSV as a table asset
 (Assets > NEW > CSV file) and put its path in
 LABELS_ASSET below. Then Run again: precision,
 recall, F1 and IoU are printed for every method.

 Note: sampling is stratified (50 points in each of the 5 groups),
 so the metrics are for comparing methods,
 not exact map-wide accuracy.
*/

var LABELS_ASSET = null;  // e.g. 'projects/sazlidere-umutcan/assets/reference_labels'

var last = annual[annual.length - 1];   // 2025

// Dynamic World: vegetation in 2018 -> built-up in 2025
var dwChange1825 = first.dw.gte(1)
  .and(first.dw.lte(5))
  .and(last.dw.eq(6));

// Groups (strata):
// 1 = persistent candidate (our method, two years in a row)
// 2 = candidate in 2025 only
// 3 = Dynamic World says change, our method does not
// 4 = stable vegetation (green in both 2018 and 2025)
// 5 = everything else
var stratum = ee.Image.constant(5)
  .where(first.vegetation.and(last.vegetation), 4)
  .where(dwChange1825.and(last.candidate.not())
    .and(last.cumulative.not()), 3)
  .where(last.candidate.and(last.cumulative.not()), 2)
  .where(last.cumulative, 1)
  .updateMask(commonMask)
  .rename('stratum')
  .toInt();

var sampleBands = stratum.addBands([
  last.cumulative.unmask(0).rename('pred_proposed_persistent'),
  last.candidate.unmask(0).rename('pred_proposed_2025'),
  last.ablation.unmask(0).rename('pred_ablation_2025'),
  last.benchmarkChange.unmask(0).rename('pred_zha_2025'),
  dwChange1825.unmask(0).rename('pred_dw_2025'),
  first.ndvi.rename('ndvi_2018'),
  last.ndvi.rename('ndvi_2025'),
  first.ndbi.rename('ndbi_2018'),
  last.ndbi.rename('ndbi_2025')
]);

var referencePoints = sampleBands.stratifiedSample({
  numPoints: 50,
  classBand: 'stratum',
  classValues: [1, 2, 3, 4, 5],
  classPoints: [50, 50, 50, 50, 50],
  region: region,
  scale: SCALE,
  projection: GRID,
  seed: 466,
  geometries: true,
  tileScale: 4
}).map(function(f) {
  var xy = f.geometry().coordinates();
  return f.set({
    longitude: xy.get(0),
    latitude: xy.get(1),
    label: '',
    notes: ''
  });
});

print('========== REFERENCE POINTS ==========');
print('Points per group (1-5)',
  referencePoints.aggregate_histogram('stratum'));

Export.table.toDrive({
  collection: referencePoints,
  description: 'Sazlidere_reference_points_v5',
  fileFormat: 'CSV',
  selectors: [
    'system:index', 'longitude', 'latitude', 'stratum',
    'label', 'notes',
    'pred_proposed_persistent', 'pred_proposed_2025',
    'pred_ablation_2025', 'pred_zha_2025', 'pred_dw_2025',
    'ndvi_2018', 'ndvi_2025', 'ndbi_2018', 'ndbi_2025'
  ]
});

Map.addLayer(
  referencePoints.style({color: 'yellow', pointSize: 4}),
  {},
  'Reference points (to label)',
  false
);

// ========================================
// 13. ACCURACY METRICS (after labeling)
// ========================================

function safeDivide(a, b) {
  return ee.Number(ee.Algorithms.If(
    ee.Number(b).gt(0), ee.Number(a).divide(b), null));
}

function metrics(fc, predField) {
  var pred1 = ee.Filter.eq(predField, 1);
  var pred0 = ee.Filter.neq(predField, 1);
  var true1 = ee.Filter.eq('label', 1);
  var true0 = ee.Filter.eq('label', 0);

  var tp = fc.filter(ee.Filter.and(pred1, true1)).size();
  var fp = fc.filter(ee.Filter.and(pred1, true0)).size();
  var fn = fc.filter(ee.Filter.and(pred0, true1)).size();
  var tn = fc.filter(ee.Filter.and(pred0, true0)).size();

  var precision = safeDivide(tp, tp.add(fp));
  var recall = safeDivide(tp, tp.add(fn));
  var f1 = safeDivide(
    ee.Number(2).multiply(tp),
    ee.Number(2).multiply(tp).add(fp).add(fn));
  var iou = safeDivide(tp, tp.add(fp).add(fn));

  return ee.Feature(null, {
    method: predField,
    TP: tp, FP: fp, FN: fn, TN: tn,
    precision: precision,
    recall: recall,
    F1: f1,
    IoU: iou
  });
}

if (LABELS_ASSET) {
  // Uncertain points (label = 2) are left out.
  // Labels may load as text or numbers: convert to numbers first.
  var labeled = ee.FeatureCollection(LABELS_ASSET)
    .filter(ee.Filter.neq('label', ''))
    .map(function(f) {
      return f.set('label', ee.Number.parse(ee.Algorithms.String(f.get('label'))));
    })
    .filter(ee.Filter.inList('label', [0, 1]));

  print('Labeled points used', labeled.size());
  print('Uncertain points left out',
    ee.FeatureCollection(LABELS_ASSET)
      .filter(ee.Filter.inList('label', [2, '2'])).size());

  var accuracy = ee.FeatureCollection([
    metrics(labeled, 'pred_proposed_persistent'),
    metrics(labeled, 'pred_proposed_2025'),
    metrics(labeled, 'pred_ablation_2025'),
    metrics(labeled, 'pred_zha_2025'),
    metrics(labeled, 'pred_dw_2025')
  ]);

  print('========== ACCURACY ==========');
  print(accuracy);
} else {
  print('Accuracy: label the CSV, upload it, set LABELS_ASSET.');
}
