
/*
 EHB 466E - SAZLIDERE - V6
 Annual Monitoring of Vegetation-to-Built-Up
 Land Conversion (2018-2025)
 
 V6 - IMPROVED RULE + VALIDATION

 Built on V5.1, preserving the annual analysis and 250 reference points.

 Progress:
 1) Fixed temporal persistence to require conversion conditions
    in both 2024 and 2025, instead of any two years in the past.
 2) Added spring NDVI analysis to distinguish seasonal vegetation
    changes from potential permanent land conversion.
 3) Removed NDBI from the new V6 rule due to poor validation results.
 4) Added tune/test split (even/odd point IDs) to evaluate
    the improved method without using the same points for tuning.
 5) Added precision, recall, F1 and IoU comparisons for V6,
    previous methods and Dynamic World.
 6) Combined latitude and longitude into a single coordinates
    column for easier Google Earth Pro inspection.

 Existing reference labels remain usable after point matching.

 Study area is a pilot rectangle, not the
 official Sazlidere watershed boundary.
*/

// ========================================
// 1. SETTINGS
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
var NDBI_NOW = 0;
var NDBI_GAIN = 0.10;

var V6_SPRING_2018_MIN = 0.60;
var V6_SPRING_MAX = 0.30;

// Fill after uploading manually labeled CSV as asset.
var LABELS_ASSET = null;

// ========================================
// 2. SENTINEL-2 PREPROCESSING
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

function alignBands(image) {

  var bands10m = image
    .select(['B2', 'B3', 'B4', 'B8'])
    .reduceResolution({
      reducer: ee.Reducer.mean(),
      maxPixels: 64
    })
    .reproject(GRID);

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

var annual = YEARS.map(loadYear);
var first = annual[0];
var last = annual[7];

// ========================================
// 3. COMMON VALID AREA
// ========================================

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

var initialVegetation = first.ndvi
  .gt(VEG_2018)
  .updateMask(commonMask);

// ========================================
// 4. ZHA-INSPIRED BENCHMARK
// ========================================

// Sentinel-2 adaptation, not an exact
// reproduction of Zha et al. (2003).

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

  x.vegetation = x.ndvi
    .gt(VEG_2018)
    .updateMask(commonMask);

  x.vegetationLoss = initialVegetation
    .and(x.ndvi.lte(VEG_2018))
    .updateMask(commonMask);

  x.ndbiChange = x.ndbi.subtract(
    first.ndbi
  );

  // NDVI only - ablation
  x.ablation = initialVegetation
    .and(x.ndvi.lt(VEG_NOW))
    .updateMask(commonMask);

  // NDVI + NDBI
  x.candidate = x.ablation
    .and(x.ndbi.gt(NDBI_NOW))
    .and(x.ndbiChange.gt(NDBI_GAIN))
    .updateMask(commonMask);

  // Benchmark
  x.benchmarkBuilt = zhaInspiredBuilt(x);

  x.benchmarkChange = benchmark2018
    .not()
    .and(x.benchmarkBuilt)
    .updateMask(commonMask);

  // Dynamic World
  x.dwBuilt = x.dw.eq(6)
    .updateMask(commonMask)
    .updateMask(x.dw.mask());

});

// ========================================
// 6. TEMPORAL PERSISTENCE
// ========================================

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

  // Ever persistent at some point in history
  x.cumulative = cumulative;
});

// Persistence ending in current year.
// For 2025, both 2024 and 2025 must satisfy
// the candidate rule.

annual.forEach(function(x, index) {

  x.persistentNow = (index === 0)
    ? ee.Image.constant(0)
        .clip(region)
        .updateMask(commonMask)
        .eq(1)
    : x.twoYear;

});

// ========================================
// 7. YEAR-TO-YEAR CONVERSION
// ========================================

annual.forEach(function(x, index) {

  if (index === 0) {

    x.yearlyConversion = ee.Image.constant(0)
      .setDefaultProjection(GRID)
      .clip(region)
      .updateMask(commonMask)
      .rename('yearly_conversion');

  } else {

    var previous = annual[index - 1];

    var previousVegetation = previous.ndvi
      .gt(VEG_2018);

    var yearlyNdbiGain = x.ndbi
      .subtract(previous.ndbi);

    x.yearlyConversion = previousVegetation
      .and(x.ndvi.lt(VEG_NOW))
      .and(x.ndbi.gt(NDBI_NOW))
      .and(yearlyNdbiGain.gt(NDBI_GAIN))
      .updateMask(commonMask)
      .rename('yearly_conversion');
  }

});

// ========================================
// 8. ANNUAL DYNAMIC WORLD COMPARISON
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

    x.comparisonMask = commonMask
      .and(previous.dw.mask())
      .and(x.dw.mask())
      .selfMask();

    var previousVegetation = previous.dw
      .gte(1)
      .and(previous.dw.lte(5));

    x.dwYearlyConversion = previousVegetation
      .and(x.dw.eq(6))
      .updateMask(x.comparisonMask);
  }

  x.comparableConversion = x.yearlyConversion
    .updateMask(x.comparisonMask);

  x.yearlyOverlap = x.comparableConversion
    .and(x.dwYearlyConversion)
    .updateMask(x.comparisonMask);

});

// ========================================
// 9. AREA CALCULATIONS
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
// 10. CONSOLE RESULTS
// ========================================

print('========== SAZLIDERE ==========');
print('ANNUAL RESULTS 2018-2025');

var pixelArea = ee.Image.pixelArea()
  .divide(1e6);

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

print('Annual results table', results);

// Grid checks
print('========== GRID CHECK ==========');
print('Target projection', GRID);

print(
  'NDVI 2018 projection',
  annual[0].ndvi.projection()
);

print(
  'NDVI 2025 projection',
  annual[7].ndvi.projection()
);

print(
  'NDBI 2018 projection',
  annual[0].ndbi.projection()
);

print(
  'NDBI 2025 projection',
  annual[7].ndbi.projection()
);

print(
  'NDVI resolution (m)',
  annual[0].ndvi.projection().nominalScale()
);

print(
  'NDBI resolution (m)',
  annual[0].ndbi.projection().nominalScale()
);

print(
  'Dynamic World resolution (m)',
  annual[0].dw.projection().nominalScale()
);

// Annual agreement with Dynamic World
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

print(
  'Annual spatial agreement',
  agreementResults
);

// ========================================
// 11. GRAPHS
// ========================================

var vegetationChart = ui.Chart.feature.byFeature(
  results,
  'year',
  ['vegetation_km2']
)
.setChartType('LineChart')
.setOptions({
  title: 'Vegetation Area (2018-2025)',
  hAxis: {title: 'Year', format: '####'},
  vAxis: {title: 'Area (km2)'},
  lineWidth: 3,
  pointSize: 5,
  legend: {position: 'none'}
});

print(vegetationChart);

var conversionChart = ui.Chart.feature.byFeature(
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
  title: 'Candidate Conversion and Persistence',
  hAxis: {title: 'Year', format: '####'},
  vAxis: {title: 'Area (km2)'},
  lineWidth: 2,
  pointSize: 5
});

print(conversionChart);

var dynamicWorldChart = ui.Chart.feature.byFeature(
  results,
  'year',
  ['dw_built_km2']
)
.setChartType('LineChart')
.setOptions({
  title: 'Dynamic World Built-Up Area',
  hAxis: {title: 'Year', format: '####'},
  vAxis: {title: 'Area (km2)'},
  lineWidth: 2,
  pointSize: 5,
  legend: {position: 'none'}
});

print(dynamicWorldChart);

var yearlyConversionChart = ui.Chart.feature.byFeature(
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

var comparisonChart = ui.Chart.feature.byFeature(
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
  hAxis: {title: 'End Year', format: '####'},
  vAxis: {title: 'Area (km2)', minValue: 0},
  colors: ['#c026d3', '#2563eb', '#16a34a'],
  legend: {position: 'bottom'}
});

print(comparisonChart);

// ========================================
// 12. MAP LAYERS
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
  'Vegetation Loss',
  false
);

Map.addLayer(
  annual[7].candidate.selfMask(),
  {palette: ['ff00ff']},
  'Candidate Conversion 2025',
  false
);

Map.addLayer(
  annual[7].cumulative.selfMask(),
  {palette: ['18b56b']},
  'Ever Persistent Candidates',
  false
);

Map.addLayer(
  annual[7].persistentNow.selfMask(),
  {palette: ['11c77b']},
  'Persistent in 2024 AND 2025',
  true
);

Map.addLayer(
  annual[7].dwBuilt.selfMask(),
  {palette: ['d63d34']},
  'Dynamic World Built-Up 2025',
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

// Annual method comparison maps
annual.forEach(function(x, index) {

  if (index > 0) {

    var diagnostic = ee.Image.constant(0)
      .setDefaultProjection(GRID)
      .where(
        x.comparableConversion
          .and(x.dwYearlyConversion.not()),
        1
      )
      .where(
        x.dwYearlyConversion
          .and(x.comparableConversion.not()),
        2
      )
      .where(x.yearlyOverlap, 3)
      .updateMask(x.comparisonMask)
      .rename('diagnostic');

    Map.addLayer(
      diagnostic.selfMask(),
      {
        min: 1,
        max: 3,
        palette: [
          'ff00ff',
          '2563eb',
          '16a34a'
        ]
      },
      'Diagnostic ' +
        annual[index - 1].year +
        '-' + x.year,
      false
    );
  }
});

// Pixel diagnostics: 2024-2025
var prev = annual[6];
var curr = annual[7];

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
// 13. ANNUAL CSV EXPORT
// ========================================

Export.table.toDrive({
  collection: results,
  description: 'Sazlidere_Annual_v6_2018_2025',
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

// ========================================
// 14. V6 RULE - SPRING CHECK
// ========================================

// Summer NDVI alone may confuse harvested
// fields with persistent land conversion.
// Spring NDVI provides an additional check.
//
// Green in 2018:
//   summer NDVI > 0.35
//   OR spring NDVI > 0.60
//
// Low vegetation in 2025:
//   summer NDVI < 0.25
//   AND spring NDVI < 0.30
//
// This identifies candidate vegetation loss;
// it does not prove that a building exists.

function springNdvi(year) {

  var c = ee.ImageCollection(
    'COPERNICUS/S2_SR_HARMONIZED'
  )
    .filterBounds(region)
    .filterDate(
      year + '-04-01',
      year + '-06-01'
    )
    .filter(
      ee.Filter.lt(
        'CLOUDY_PIXEL_PERCENTAGE', 70
      )
    )
    .map(clearSky)
    .map(alignBands);

  print(
    'Sentinel-2 spring images - ' + year,
    c.size()
  );

  return c.median()
    .setDefaultProjection(GRID)
    .clip(region)
    .normalizedDifference(['B8', 'B4'])
    .rename('NDVI_spring');
}

var spring2018 = springNdvi(2018);
var spring2025 = springNdvi(2025);

var last2025 = annual[7];

var v6Green2018 = initialVegetation
  .or(
    spring2018.unmask(-1)
      .gt(V6_SPRING_2018_MIN)
  )
  .updateMask(commonMask);

var v6Change = v6Green2018
  .and(last2025.ndvi.lt(VEG_NOW))
  .and(
    spring2025.unmask(1)
      .lt(V6_SPRING_MAX)
  )
  .updateMask(commonMask);

var v6Area = ee.Image.pixelArea()
  .divide(1e6)
  .updateMask(v6Change.selfMask())
  .reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: region,
    crs: CRS,
    scale: SCALE,
    maxPixels: 1e9,
    tileScale: 4
  });

print(
  'V6 change area 2025 (km2)',
  v6Area.values().get(0)
);

var persistentArea = ee.Image.pixelArea()
  .divide(1e6)
  .updateMask(last2025.persistentNow.selfMask())
  .reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: region,
    crs: CRS,
    scale: SCALE,
    maxPixels: 1e9,
    tileScale: 4
  });

print(
  'Persistent 2024 AND 2025 (km2)',
  persistentArea.values().get(0)
);

Map.addLayer(
  v6Change.selfMask(),
  {palette: ['00e5ff']},
  'V6 | Spring Check 2018-2025',
  false
);

Map.addLayer(
  last2025.persistentNow.selfMask(),
  {palette: ['11c77b']},
  'V6 | Persistent 2024 AND 2025',
  false
);

// ========================================
// 15. REFERENCE POINTS
// ========================================

// Same sampling groups as V5.
// 50 requested points in each group.
//
// group 1: ever persistent candidate
// group 2: candidate 2025 only
// group 3: DW detects change, proposed does not
// group 4: vegetation in both 2018 and 2025
// group 5: other pixels
//
// Sampling groups are preserved to maintain
// compatibility with previously labeled points.

var dwChange1825 = first.dw.gte(1)
  .and(first.dw.lte(5))
  .and(last.dw.eq(6));

var stratum = ee.Image.constant(5)
  .where(
    first.vegetation.and(last.vegetation),
    4
  )
  .where(
    dwChange1825
      .and(last.candidate.not())
      .and(last.cumulative.not()),
    3
  )
  .where(
    last.candidate
      .and(last.cumulative.not()),
    2
  )
  .where(last.cumulative, 1)
  .updateMask(commonMask)
  .rename('stratum')
  .toInt();

var sampleBands = stratum.addBands([

  last.cumulative.unmask(0)
    .rename('pred_proposed_persistent'),

  last.candidate.unmask(0)
    .rename('pred_proposed_2025'),

  last.ablation.unmask(0)
    .rename('pred_ablation_2025'),

  last.benchmarkChange.unmask(0)
    .rename('pred_zha_2025'),

  dwChange1825.unmask(0)
    .rename('pred_dw_2025'),

  first.ndvi.rename('ndvi_2018'),
  last.ndvi.rename('ndvi_2025'),

  first.ndbi.rename('ndbi_2018'),
  last.ndbi.rename('ndbi_2025'),

  // V6 additions
  v6Change.unmask(0)
    .rename('pred_v6'),

  last.persistentNow.unmask(0)
    .rename('pred_persistent_2024_2025'),

  spring2018.unmask(-9)
    .rename('spring_ndvi_2018'),

  spring2025.unmask(-9)
    .rename('spring_ndvi_2025')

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

  var id = ee.Number.parse(
    f.get('system:index')
  );

  // Google Earth Pro format:
  // latitude, longitude
  var coordinates = ee.Number(xy.get(1))
    .format('%.7f')
    .cat(', ')
    .cat(
      ee.Number(xy.get(0)).format('%.7f')
    );

  return f.set({

    point_id: id,

    half: ee.Algorithms.If(
      id.mod(2).eq(0),
      'tune',
      'test'
    ),

    coordinates: coordinates,

    label: '',
    notes: ''

  });
});

print('========== REFERENCE POINTS ==========');

print(
  'Total reference points',
  referencePoints.size()
);

print(
  'Points per group',
  referencePoints.aggregate_histogram('stratum')
);

// ========================================
// 16. REFERENCE CSV EXPORT
// ========================================

// Coordinates are now in ONE column.
// Example:
// "41.1534821, 28.7045612"
//
// Copy the entire cell into Google Earth Pro.

Export.table.toDrive({
  collection: referencePoints,
  description: 'Sazlidere_reference_points_v6',
  fileFormat: 'CSV',
  selectors: [

    'system:index',

    'coordinates',

    'stratum',

    'label',
    'notes',

    'pred_proposed_persistent',
    'pred_proposed_2025',
    'pred_ablation_2025',
    'pred_zha_2025',
    'pred_dw_2025',

    'ndvi_2018',
    'ndvi_2025',
    'ndbi_2018',
    'ndbi_2025',

    'pred_v6',
    'pred_persistent_2024_2025',

    'spring_ndvi_2018',
    'spring_ndvi_2025',

    'half'

  ]
});

Map.addLayer(
  referencePoints.style({
    color: 'yellow',
    pointSize: 4
  }),
  {},
  'Reference Points',
  false
);

// ========================================
// 17. VALIDATION METRICS
// ========================================

// LABELS_ASSET:
// Uploaded CSV must contain point_id and label.
//
// Labels:
// 1 = vegetation -> built-up
// 0 = no such conversion
// 2 = uncertain, excluded
//
// Even point_id = tune
// Odd point_id = test
//
// Report TEST metrics separately.
// Equal stratified sampling means these
// are not unbiased map-wide metrics.

function safeDivide(a, b) {

  a = ee.Number(a);
  b = ee.Number(b);

  return ee.Algorithms.If(
    b.gt(0),
    a.divide(b.max(1)),
    null
  );
}

function metrics(fc, predField) {

  var pred1 = ee.Filter.eq(predField, 1);
  var pred0 = ee.Filter.neq(predField, 1);

  var true1 = ee.Filter.eq('label', 1);
  var true0 = ee.Filter.eq('label', 0);

  var tp = fc.filter(
    ee.Filter.and(pred1, true1)
  ).size();

  var fp = fc.filter(
    ee.Filter.and(pred1, true0)
  ).size();

  var fn = fc.filter(
    ee.Filter.and(pred0, true1)
  ).size();

  var tn = fc.filter(
    ee.Filter.and(pred0, true0)
  ).size();

  return ee.Feature(null, {

    method: predField,

    TP: tp,
    FP: fp,
    FN: fn,
    TN: tn,

    precision: safeDivide(
      tp,
      tp.add(fp)
    ),

    recall: safeDivide(
      tp,
      tp.add(fn)
    ),

    F1: safeDivide(
      ee.Number(2).multiply(tp),
      ee.Number(2).multiply(tp)
        .add(fp)
        .add(fn)
    ),

    IoU: safeDivide(
      tp,
      tp.add(fp).add(fn)
    )

  });
}

var METHODS = [

  'pred_v6',

  'pred_persistent_2024_2025',

  'pred_proposed_2025',

  'pred_ablation_2025',

  'pred_zha_2025',

  'pred_dw_2025'

];

function metricTable(fc) {

  return ee.FeatureCollection(
    METHODS.map(function(m) {
      return metrics(fc, m);
    })
  );
}

if (LABELS_ASSET) {

  var labelTable =
    (typeof LABELS_ASSET === 'string')
      ? ee.FeatureCollection(LABELS_ASSET)
      : LABELS_ASSET;

  var labels = labelTable

    .filter(
      ee.Filter.notNull([
        'point_id',
        'label'
      ])
    )

    .filter(
      ee.Filter.neq('label', '')
    )

    .filter(
      ee.Filter.inList('label', [
        0, 1, 2, '0', '1', '2'
      ])
    )

    .map(function(f) {

      return f.set({

        point_id: ee.Number.parse(
          ee.Algorithms.String(
            f.get('point_id')
          )
        ),

        label: ee.Number.parse(
          ee.Algorithms.String(
            f.get('label')
          )
        )

      });
    })

    .filter(
      ee.Filter.inList('label', [0, 1])
    );

  var joined = ee.Join.inner().apply(

    referencePoints,

    labels,

    ee.Filter.equals({
      leftField: 'point_id',
      rightField: 'point_id'
    })

  );

  var evaluated = ee.FeatureCollection(
    joined.map(function(j) {

      var p = ee.Feature(
        j.get('primary')
      );

      var l = ee.Feature(
        j.get('secondary')
      );

      return p.set(
        'label',
        l.get('label')
      );
    })
  );

  var testHalf = evaluated.filter(
    ee.Filter.eq('half', 'test')
  );

  print(
    'Labeled points used',
    evaluated.size()
  );

  print(
    'Labeled points per group',
    evaluated.aggregate_histogram('stratum')
  );

  print(
    'TEST points',
    testHalf.size()
  );

  print(
    '========== ACCURACY: TEST HALF =========='
  );

  print(
    metricTable(testHalf)
  );

  print(
    '========== ACCURACY: ALL LABELS =========='
  );

  print(
    metricTable(evaluated)
  );

} else {

  print(
    'Validation pending: upload labeled CSV as an asset.'
  );

}

print('================================');
print('V6 analysis completed.');
print('Tasks > RUN to export CSV files.');
print('================================');
