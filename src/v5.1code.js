
/*
 EHB 466E - SAZLIDERE - v5.1
 Annual Monitoring of Vegetation-to-Built-Up Land Conversion
 in the Sazlidere Region of Istanbul (2018-2025)

 Earth Engine JavaScript Code Editor.
 Working hypothesis: temporal persistence reduces transient false alarms.
 Predictions are NOT validated until independent historical labels are entered.
 Study boundary is a pilot rectangle, NOT official watershed limits.
*/

// 1. CONFIGURATION
var REGION = ee.Geometry.Rectangle([28.62, 41.10, 28.78, 41.20]);
var YEARS = [2018, 2019, 2020, 2021, 2022, 2023, 2024, 2025];
var SCALE = 20;
var CRS = 'EPSG:32635';
var GRID = ee.Projection(CRS).atScale(SCALE);
var NDVI_BASE = 0.35;
var NDVI_LOW = 0.25;
var NDBI_MIN = 0.0;
var NDBI_GAIN_MIN = 0.10;
var EXPORT_REFERENCES = true;

// Elle etiketlenen CSV, GEE Asset olarak yuklenince doldurulacak.
// Simdilik null birakin.
var LABELS_ASSET = null;

// 2. SATELLITE IMAGES
function maskS2(img) {
  var s = img.select('SCL');
  var ok = s.neq(0).and(s.neq(1)).and(s.neq(3))
    .and(s.neq(8)).and(s.neq(9))
    .and(s.neq(10)).and(s.neq(11));
  return img.updateMask(ok);
}

function loadYear(y) {
  var s2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(REGION)
    .filterDate(y + '-06-01', y + '-10-01')
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 70))
    .map(maskS2)
    .select(['B2', 'B3', 'B4', 'B8', 'B11']);

  var rgb = s2.median().clip(REGION).setDefaultProjection(GRID);
  var ndvi = rgb.normalizedDifference(['B8', 'B4'])
    .rename('NDVI');
  var ndbi = rgb.normalizedDifference(['B11', 'B8'])
    .rename('NDBI');

  var dwCol = ee.ImageCollection('GOOGLE/DYNAMICWORLD/V1')
    .filterBounds(REGION)
    .filterDate(y + '-06-01', y + '-10-01');

  var dw = dwCol.select('label').mode()
    .rename('DW')
    .clip(REGION)
    .setDefaultProjection(GRID);

  print('Images ' + y + ' | Sentinel-2 / Dynamic World',
    s2.size(), dwCol.size());

  return {year:y, rgb:rgb, ndvi:ndvi, ndbi:ndbi, dw:dw};
}

var annual = YEARS.map(loadYear);
var base = annual[0];
var last = annual[annual.length - 1];

// 3. COMMON VALID PIXELS ACROSS ALL YEARS
var valid = ee.Image.constant(1).clip(REGION);

annual.forEach(function(x) {
  valid = valid.and(x.ndvi.mask()).and(x.ndbi.mask());
});

valid = valid.rename('valid')
  .selfMask()
  .setDefaultProjection(GRID);

var initialVeg = base.ndvi.gt(NDVI_BASE).updateMask(valid);

// 4. PUBLISHED BENCHMARK ADAPTATION
// Zha-inspired binary NDVI/NDBI screen + median filter.
// This is NOT an exact reproduction of Zha et al. (2003).
function adaptedBuilt(x) {
  return x.ndbi.gt(0).and(x.ndvi.lte(0))
    .focal_median({
      radius:2,
      kernelType:'square',
      units:'pixels'
    })
    .updateMask(valid)
    .toByte();
}

// 5. ANNUAL CLASSIFICATIONS
annual.forEach(function(x) {
  x.vegetation = x.ndvi.gt(NDVI_BASE)
    .updateMask(valid);

  x.vegetationLoss = initialVeg
    .and(x.ndvi.lte(NDVI_BASE))
    .updateMask(valid);

  x.ndbiGain = x.ndbi.subtract(base.ndbi);

  // Ablation: NDVI only
  x.ndviOnly = initialVeg
    .and(x.ndvi.lt(NDVI_LOW))
    .updateMask(valid);

  // Proposed method: NDVI + NDBI
  x.candidate = x.ndviOnly
    .and(x.ndbi.gt(NDBI_MIN))
    .and(x.ndbiGain.gt(NDBI_GAIN_MIN))
    .updateMask(valid);

  // Published method adaptation
  x.benchmarkBuilt = adaptedBuilt(x);

  // Same initial vegetation requirement as proposed method
  x.benchmarkConversion = initialVeg
    .and(x.benchmarkBuilt)
    .updateMask(valid);

  // Dynamic World built-up
  x.dwBuilt = x.dw.eq(6)
    .updateMask(valid)
    .updateMask(x.dw.mask());
});

// 6. TEMPORAL PERSISTENCE
// Only two consecutive years ENDING in the current year.
// Historical persistence is stored separately.
var zero = ee.Image.constant(0)
  .clip(REGION)
  .updateMask(valid)
  .toByte();

var everTwoYear = zero;

annual.forEach(function(x, i) {
  x.twoYear = (i === 0)
    ? zero
    : annual[i - 1].candidate
        .and(x.candidate)
        .updateMask(valid)
        .toByte();

  everTwoYear = everTwoYear.or(x.twoYear)
    .updateMask(valid);

  x.everTwoYear = everTwoYear;
});

var persistent2025 = last.twoYear;

// 7. YEAR-TO-YEAR CHANGE
annual.forEach(function(x, i) {
  if (i === 0) {
    x.yearlyCandidate = zero;
    x.dwYearly = zero;
    x.dwPairValid = valid.and(x.dw.mask()).selfMask();
  } else {
    var prev = annual[i - 1];

    x.yearlyCandidate = prev.ndvi.gt(NDVI_BASE)
      .and(x.ndvi.lt(NDVI_LOW))
      .and(x.ndbi.gt(NDBI_MIN))
      .and(
        x.ndbi.subtract(prev.ndbi)
          .gt(NDBI_GAIN_MIN)
      )
      .updateMask(valid);

    x.dwPairValid = valid
      .and(prev.dw.mask())
      .and(x.dw.mask())
      .selfMask();

    x.dwYearly = prev.dw.gte(1)
      .and(prev.dw.lte(5))
      .and(x.dw.eq(6))
      .updateMask(x.dwPairValid);
  }

  x.yearlyComparable = x.yearlyCandidate
    .updateMask(x.dwPairValid);

  x.yearlyOverlap = x.yearlyComparable
    .and(x.dwYearly)
    .updateMask(x.dwPairValid);
});

// 8. AREA CALCULATIONS
var pixelKm2 = ee.Image.pixelArea().divide(1e6);

function areaBand(mask, name, areaMask) {
  return pixelKm2
    .multiply(mask.unmask(0))
    .updateMask(areaMask || valid)
    .rename(name);
}

function rowFor(x) {
  var dwValid = valid
    .and(x.dw.mask())
    .selfMask();

  var layers = ee.Image.cat([
    areaBand(valid, 'observed_km2'),
    areaBand(x.vegetation, 'vegetation_km2'),
    areaBand(
      x.vegetationLoss,
      'vegetation_loss_vs_2018_km2'
    ),
    areaBand(
      x.ndviOnly,
      'ndvi_only_candidate_km2'
    ),
    areaBand(
      x.candidate,
      'ndvi_ndbi_candidate_km2'
    ),
    areaBand(
      x.twoYear,
      'current_two_year_persistent_km2'
    ),
    areaBand(
      x.everTwoYear,
      'ever_two_year_in_history_km2'
    ),
    areaBand(
      x.benchmarkConversion,
      'benchmark_candidate_km2'
    ),
    areaBand(
      x.yearlyCandidate,
      'year_to_year_candidate_km2'
    ),
    areaBand(
      x.dwYearly,
      'dw_year_to_year_km2',
      x.dwPairValid
    ),
    areaBand(
      x.yearlyComparable,
      'comparable_year_to_year_km2',
      x.dwPairValid
    ),
    areaBand(
      x.yearlyOverlap,
      'year_to_year_overlap_km2',
      x.dwPairValid
    ),
    areaBand(
      x.dwBuilt,
      'dw_built_km2',
      dwValid
    ),
    areaBand(
      dwValid,
      'dw_observed_km2',
      dwValid
    )
  ]);

  var d = layers.reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: REGION,
    crs: CRS,
    scale: SCALE,
    maxPixels: 1e9,
    tileScale: 4
  });

  return ee.Feature(null, d).set('year', x.year);
}

var annualTable = ee.FeatureCollection(
  annual.map(rowFor)
).sort('year');

var regionStats = ee.Image.cat([
  pixelKm2.rename('geographic_grid_km2'),
  areaBand(valid, 'common_valid_km2')
]).reduceRegion({
  reducer: ee.Reducer.sum(),
  geometry: REGION,
  crs: CRS,
  scale: SCALE,
  maxPixels: 1e9,
  tileScale: 4
});

print('========== STUDY AREA ==========');
print('Geometric area (km2)', REGION.area().divide(1e6));
print('20 m grid and common valid area (km2)', regionStats);

print('========== ANNUAL TABLE ==========');
print(annualTable);

// 9. CHARTS
function chart(title, cols, type) {
  return ui.Chart.feature.byFeature(
    annualTable, 'year', cols
  )
    .setChartType(type || 'LineChart')
    .setOptions({
      title: title,
      hAxis: {title:'Year', format:'####'},
      vAxis: {title:'Area (km²)', minValue:0},
      lineWidth: 2,
      pointSize: 5,
      legend: {
        position: cols.length > 1 ? 'bottom' : 'none'
      }
    });
}

print(chart(
  '01 | Vegetation by year (NDVI > 0.35)',
  ['vegetation_km2']
));

print(chart(
  '02 | Built-up by year (Dynamic World)',
  ['dw_built_km2']
));

print(chart(
  '03 | 2018-based candidates and current persistence',
  [
    'ndvi_ndbi_candidate_km2',
    'current_two_year_persistent_km2'
  ]
));

print(chart(
  '04 | Change between consecutive years',
  [
    'year_to_year_candidate_km2',
    'dw_year_to_year_km2'
  ],
  'ColumnChart'
));

print(chart(
  '05 | Method comparison by year',
  [
    'ndvi_only_candidate_km2',
    'ndvi_ndbi_candidate_km2',
    'current_two_year_persistent_km2',
    'benchmark_candidate_km2'
  ]
));

// 10. MAP
var rgbVis = {
  bands:['B4','B3','B2'],
  min:0,
  max:3000
};

Map.addLayer(base.rgb, rgbVis, '2018 | RGB', false);
Map.addLayer(last.rgb, rgbVis, '2025 | RGB', true);

Map.addLayer(
  last.vegetationLoss.selfMask(),
  {palette:['ff9b37']},
  '2025 | NDVI vegetation loss',
  false
);

Map.addLayer(
  last.candidate.selfMask(),
  {palette:['ff00db']},
  '2025 | NDVI + NDBI candidate',
  false
);

Map.addLayer(
  persistent2025.selfMask(),
  {palette:['11c77b']},
  '2025 | Persistent in 2024 AND 2025',
  true
);

Map.addLayer(
  last.everTwoYear.selfMask(),
  {palette:['28a2ff']},
  'History | Ever persistent (NOT necessarily 2025)',
  false
);

Map.addLayer(
  last.dwBuilt.selfMask(),
  {palette:['e94545']},
  '2025 | DW built-up',
  false
);

Map.addLayer(
  last.benchmarkConversion.selfMask(),
  {palette:['ffd83d']},
  '2025 | Adapted benchmark candidate',
  false
);

annual.forEach(function(x, i) {
  if (i > 0) {
    Map.addLayer(
      x.yearlyCandidate.selfMask(),
      {palette:['ff00db']},
      'Year-to-year | ' + YEARS[i-1] + '-' + x.year,
      false
    );
  }
});

Map.addLayer(
  ee.Image().byte().paint(REGION, 1, 2),
  {palette:['ffffff']},
  'Study rectangle',
  true
);

Map.centerObject(REGION, 11);

// 11. EXPORT ANNUAL RESULTS
Export.table.toDrive({
  collection: annualTable,
  description: 'Sazlidere_v5_1_Annual_2018_2025',
  fileFormat: 'CSV',
  selectors: [
    'year',
    'observed_km2',
    'vegetation_km2',
    'vegetation_loss_vs_2018_km2',
    'ndvi_only_candidate_km2',
    'ndvi_ndbi_candidate_km2',
    'current_two_year_persistent_km2',
    'ever_two_year_in_history_km2',
    'benchmark_candidate_km2',
    'year_to_year_candidate_km2',
    'dw_year_to_year_km2',
    'comparable_year_to_year_km2',
    'year_to_year_overlap_km2',
    'dw_built_km2',
    'dw_observed_km2'
  ]
});

// 12. STRATIFIED REFERENCE POINTS
// Up to 50 points per group: 250 points requested.
// Actual sample count must be checked in the Console.
// Stratification is for error analysis;
// unweighted metrics are not map-wide accuracy.

var dw2018Veg = base.dw.gte(1)
  .and(base.dw.lte(5));

var dwChange1825 = dw2018Veg
  .and(last.dw.eq(6));

var dwPairValid1825 = valid
  .and(base.dw.mask())
  .and(last.dw.mask())
  .selfMask();

// Group 1: persistent in 2024 AND 2025
// Group 2: 2025 candidate, not persistent
// Group 3: DW positive, our candidate negative
// Group 4: vegetation in 2018 and 2025
// Group 5: everything else
var s = ee.Image.constant(5)
  .clip(REGION)
  .setDefaultProjection(GRID);

s = s.where(
  initialVeg.and(last.vegetation), 4
);

s = s.where(
  dwChange1825.and(last.candidate.not()), 3
);

s = s.where(
  last.candidate.and(persistent2025.not()), 2
);

s = s.where(persistent2025, 1);

s = s.rename('group')
  .toInt()
  .updateMask(dwPairValid1825);

// Prediction values are stored separately
// from the manual labeling file.
var sampleStack = ee.Image.cat([
  s,
  persistent2025.unmask(0)
    .rename('pred_persistent'),
  last.candidate.unmask(0)
    .rename('pred_ndvi_ndbi'),
  last.ndviOnly.unmask(0)
    .rename('pred_ndvi_only'),
  last.benchmarkConversion.unmask(0)
    .rename('pred_benchmark'),
  dwChange1825.unmask(0)
    .rename('pred_dw'),
  base.ndvi.rename('ndvi_2018'),
  last.ndvi.rename('ndvi_2025')
]);

var refs = sampleStack.stratifiedSample({
  numPoints: 50,
  classBand: 'group',
  classValues: [1,2,3,4,5],
  classPoints: [50,50,50,50,50],
  region: REGION,
  scale: SCALE,
  projection: GRID,
  seed: 466,
  geometries: true,
  tileScale: 4
}).map(function(f) {
  var coords = f.geometry().coordinates();

  return f.set({
    sample_id: f.get('system:index'),
    longitude: coords.get(0),
    latitude: coords.get(1)
  });
});

print('========== REFERENCE SAMPLE ==========');
print('Reference points', refs.size());
print('Sample count per group',
  refs.aggregate_histogram('group'));

Map.addLayer(
  refs.style({color:'yellow', pointSize:3}),
  {},
  'Reference sampling points',
  false
);

if (EXPORT_REFERENCES) {

  // Blind manual labeling:
  // no predictions or group information.
  var blind = refs.map(function(f) {
    return ee.Feature(f.geometry(), {
      sample_id: f.get('sample_id'),
      longitude: f.get('longitude'),
      latitude: f.get('latitude'),
      label: '',
      image_date_2018: '',
      image_date_2025: '',
      notes: ''
    });
  });

  Export.table.toDrive({
    collection: blind,
    description: 'Sazlidere_v5_1_Blind_Labels',
    fileFormat: 'CSV',
    selectors: [
      'sample_id',
      'longitude',
      'latitude',
      'label',
      'image_date_2018',
      'image_date_2025',
      'notes'
    ]
  });

  // Matching predictions, stored in a second CSV.
  Export.table.toDrive({
    collection: refs,
    description: 'Sazlidere_v5_1_Predictions',
    fileFormat: 'CSV',
    selectors: [
      'sample_id',
      'longitude',
      'latitude',
      'group',
      'pred_persistent',
      'pred_ndvi_ndbi',
      'pred_ndvi_only',
      'pred_benchmark',
      'pred_dw',
      'ndvi_2018',
      'ndvi_2025'
    ]
  });
}

// 13. ACCURACY METRICS
// This section runs only after manual labels are uploaded.

function safeRatio(n, d) {
  n = ee.Number(n);
  d = ee.Number(d);

  return ee.Algorithms.If(
    d.gt(0),
    n.divide(d.max(1)),
    null
  );
}

function accuracyRow(fc, method) {
  var p1 = ee.Filter.eq(method, 1);
  var p0 = ee.Filter.eq(method, 0);
  var r1 = ee.Filter.eq('reference', 1);
  var r0 = ee.Filter.eq('reference', 0);

  var tp = fc.filter(
    ee.Filter.and(p1, r1)
  ).size();

  var fp = fc.filter(
    ee.Filter.and(p1, r0)
  ).size();

  var fn = fc.filter(
    ee.Filter.and(p0, r1)
  ).size();

  var tn = fc.filter(
    ee.Filter.and(p0, r0)
  ).size();

  return ee.Feature(null, {
    method: method,
    TP: tp,
    FP: fp,
    FN: fn,
    TN: tn,
    precision: safeRatio(tp, tp.add(fp)),
    recall: safeRatio(tp, tp.add(fn)),
    F1: safeRatio(
      ee.Number(2).multiply(tp),
      ee.Number(2).multiply(tp).add(fp).add(fn)
    ),
    IoU: safeRatio(tp, tp.add(fp).add(fn))
  });
}

if (LABELS_ASSET !== null) {

  // Read only valid 0/1 manual reference labels.
  // Label 2 (uncertain) is excluded.
  var imported = ee.FeatureCollection(LABELS_ASSET)
    .filter(
      ee.Filter.notNull(['sample_id', 'label'])
    )
    .filter(
      ee.Filter.neq('label', '')
    )
    .map(function(f) {
      return f.set(
        'reference',
        ee.Number.parse(
          ee.Algorithms.String(f.get('label'))
        )
      );
    })
    .filter(
      ee.Filter.inList('reference', [0, 1])
    );

  // Match reference labels and predictions by sample_id.
  var joined = ee.Join.inner().apply(
    refs,
    imported,
    ee.Filter.equals({
      leftField: 'sample_id',
      rightField: 'sample_id'
    })
  );

  var evaluated = ee.FeatureCollection(
    joined.map(function(item) {
      var pred = ee.Feature(item.get('primary'));
      var lab = ee.Feature(item.get('secondary'));

      return pred.set(
        'reference',
        lab.get('reference')
      );
    })
  );

  print(
    'Reference labels used (0/1 only)',
    evaluated.size()
  );

  print(
    'Labeled groups',
    evaluated.aggregate_histogram('group')
  );

  var accuracy = ee.FeatureCollection([
    accuracyRow(evaluated, 'pred_persistent'),
    accuracyRow(evaluated, 'pred_ndvi_ndbi'),
    accuracyRow(evaluated, 'pred_ndvi_only'),
    accuracyRow(evaluated, 'pred_benchmark'),
    accuracyRow(evaluated, 'pred_dw')
  ]);

  print('========== STRATIFIED SAMPLE METRICS ==========');

  print(
    'Unweighted method comparison; not map-wide accuracy',
    accuracy
  );

  Export.table.toDrive({
    collection: accuracy,
    description: 'Sazlidere_v5_1_Validation_Metrics',
    fileFormat: 'CSV',
    selectors: [
      'method',
      'TP',
      'FP',
      'FN',
      'TN',
      'precision',
      'recall',
      'F1',
      'IoU'
    ]
  });

} else {

  print(
    'VALIDATION PENDING: export blind labels,',
    'manually label points, import CSV as GEE asset.'
  );
}

print('v5.1 ready. Tasks > RUN to export CSV files.');
