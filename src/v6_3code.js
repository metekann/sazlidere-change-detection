/*
 EHB 466E - SAZLIDERE - V6.3
 Annual Monitoring of Vegetation-to-Built-Up Land Conversion (2018-2025)

 Built on V6.2. Sampling (seed 466), strata, thresholds and the 20 m
 EPSG:32635 grid are unchanged, so existing labels should still match
 (check that point_id + coordinates equal the old CSV).

 Updates in V6.3:
 1) Water is removed with our own Sentinel-2 mask (MNDWI = (B3-B11)/(B3+B11) > 0)
    in BOTH the 2018->2025 map and the 2020->2021 comparison.
 2) 2020->2021 comparison: the proposed method no longer uses WorldCover's
    water class or the extra NDBI condition. It is the V6 rule + water mask.
 3) All methods are compared on the same pixels for 2020->2021, with one
    chart of vegetation-to-built-up area per method and one of overlap.
 4) pred_v6 (no water mask) is kept for comparison with the interim results;
    pred_v6w (water-masked) is added to the CSV and the metric table.

 Study area is a pilot rectangle, NOT the official Sazlidere watershed boundary.
*/

var _tStart = new Date().getTime();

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
var MNDWI_WATER = 0;              // MNDWI above this = water

// Demo/UI toggles
var SHOW_EXTRA_LAYERS = false;    // Set true to show 2019-2024 RGB, year-to-year, diagnostics
var EXPORT_FINAL_GEOTIFF = false; // Set true if you also want 3-class GeoTIFF in Tasks

// Fill after uploading manually labeled CSV as a GEE Table Asset.
// Required columns: point_id, label (0, 1, or 2)
var LABELS_ASSET = null;

// ========================================
// 2. SENTINEL-2 PREPROCESSING & HELPERS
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

function areaKm2(mask) {
  var val = ee.Image.pixelArea()
    .divide(1e6)
    .rename('km2')
    .updateMask(mask.selfMask())
    .reduceRegion({
      reducer: ee.Reducer.sum(),
      geometry: region,
      crs: CRS,
      scale: SCALE,
      maxPixels: 1e9,
      tileScale: 4
    })
    .get('km2');

  return ee.Number(ee.Algorithms.If(val, val, 0));
}

// Open water from our own Sentinel-2 summer composite.
// MNDWI (green, SWIR) is used instead of NDWI (green, NIR) because
// buildings can also give positive NDWI values.
function waterMask(x) {
  return x.rgb.normalizedDifference(['B3', 'B11'])
    .gt(MNDWI_WATER)
    .unmask(0)
    .rename('water');
}

function loadYear(year) {
  var collection = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(region)
    .filterDate(year + '-06-01', year + '-10-01')
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 70))
    .map(clearSky)
    .map(alignBands);

  print('Sentinel-2 summer images - ' + year, collection.size());

  var image = collection.median()
    .setDefaultProjection(GRID)
    .clip(region);

  var ndvi = image.normalizedDifference(['B8', 'B4']).rename('NDVI');
  var ndbi = image.normalizedDifference(['B11', 'B8']).rename('NDBI');

  var dw = ee.ImageCollection('GOOGLE/DYNAMICWORLD/V1')
    .filterBounds(region)
    .filterDate(year + '-06-01', year + '-10-01')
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
var pixelArea = ee.Image.pixelArea().divide(1e6);

// ========================================
// 3. COMMON VALID AREA
// ========================================

var commonMask = ee.Image.constant(1).clip(region);

annual.forEach(function(x) {
  commonMask = commonMask
    .and(x.ndvi.mask())
    .and(x.ndbi.mask());
});

commonMask = commonMask.rename('valid').selfMask();

var initialVegetation = first.ndvi
  .gt(VEG_2018)
  .updateMask(commonMask);

// ========================================
// 4. ZHA-INSPIRED BENCHMARK
// ========================================

// Sentinel-2 adaptation, not an exact reproduction of Zha et al. (2003).
function zhaInspiredBuilt(x) {
  var candidate = x.ndbi.gt(0).and(x.ndvi.lte(0));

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
  x.vegetation = x.ndvi.gt(VEG_2018).updateMask(commonMask);

  x.vegetationLoss = initialVegetation
    .and(x.ndvi.lte(VEG_2018))
    .updateMask(commonMask);

  x.ndbiChange = x.ndbi.subtract(first.ndbi);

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

  // Dynamic World built-up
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

  // Persistence ending in current year (for 2025: 2024 AND 2025)
  x.persistentNow = (index === 0)
    ? ee.Image.constant(0).clip(region).updateMask(commonMask).eq(1)
    : x.twoYear;
});

// ========================================
// 7. YEAR-TO-YEAR & DYNAMIC WORLD COMPARISON
// ========================================

annual.forEach(function(x, index) {
  if (index === 0) {
    x.yearlyConversion = ee.Image.constant(0)
      .setDefaultProjection(GRID)
      .clip(region)
      .updateMask(commonMask)
      .rename('yearly_conversion');

    x.dwYearlyConversion = ee.Image.constant(0)
      .setDefaultProjection(GRID)
      .clip(region)
      .updateMask(commonMask);

    x.comparisonMask = commonMask
      .and(x.dw.mask())
      .selfMask();
  } else {
    var previous = annual[index - 1];

    var previousVegetation = previous.ndvi.gt(VEG_2018);
    var yearlyNdbiGain = x.ndbi.subtract(previous.ndbi);

    x.yearlyConversion = previousVegetation
      .and(x.ndvi.lt(VEG_NOW))
      .and(x.ndbi.gt(NDBI_NOW))
      .and(yearlyNdbiGain.gt(NDBI_GAIN))
      .updateMask(commonMask)
      .rename('yearly_conversion');

    x.comparisonMask = commonMask
      .and(previous.dw.mask())
      .and(x.dw.mask())
      .selfMask();

    var prevDwVeg = previous.dw.gte(1).and(previous.dw.lte(5));
    x.dwYearlyConversion = prevDwVeg
      .and(x.dw.eq(6))
      .updateMask(x.comparisonMask);
  }

  x.comparableConversion = x.yearlyConversion.updateMask(x.comparisonMask);
  x.yearlyOverlap = x.comparableConversion
    .and(x.dwYearlyConversion)
    .updateMask(x.comparisonMask);
});

// ========================================
// 8. ANNUAL AREA TABLE & CONSOLE SUMMARY
// ========================================

function summaryRow(x) {
  var dwValid = commonMask.and(x.dw.mask()).selfMask();

  var layers = ee.Image.cat([
    pixelArea.updateMask(commonMask).rename('valid_km2'),
    pixelArea.updateMask(x.vegetation).rename('vegetation_km2'),
    pixelArea.updateMask(x.vegetationLoss).rename('ndvi_loss_vs_2018_km2'),
    pixelArea.updateMask(x.ablation).rename('ablation_km2'),
    pixelArea.updateMask(x.candidate).rename('candidate_km2'),
    pixelArea.multiply(x.yearlyConversion).updateMask(commonMask).rename('yearly_conversion_km2'),
    pixelArea.multiply(x.dwYearlyConversion).updateMask(x.comparisonMask).rename('dw_yearly_conversion_km2'),
    pixelArea.multiply(x.comparableConversion).updateMask(x.comparisonMask).rename('comparable_conversion_km2'),
    pixelArea.multiply(x.yearlyOverlap).updateMask(x.comparisonMask).rename('yearly_overlap_km2'),
    pixelArea.updateMask(x.twoYear).rename('two_year_km2'),
    pixelArea.updateMask(x.cumulative).rename('cumulative_km2'),
    pixelArea.updateMask(x.benchmarkChange).rename('zha_adapted_km2'),
    pixelArea.updateMask(dwValid).rename('dw_valid_km2'),
    pixelArea.updateMask(x.dwBuilt).rename('dw_built_km2')
  ]);

  var values = layers.reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: region,
    crs: CRS,
    scale: SCALE,
    maxPixels: 1e9,
    tileScale: 4
  });

  return ee.Feature(null, values).set('year', x.year);
}

var results = ee.FeatureCollection(annual.map(summaryRow)).sort('year');

var areaStats = ee.Image.cat([
  pixelArea.rename('total'),
  pixelArea.multiply(commonMask.unmask(0)).rename('valid')
]).reduceRegion({
  reducer: ee.Reducer.sum(),
  geometry: region,
  crs: CRS,
  scale: SCALE,
  maxPixels: 1e9,
  tileScale: 4
});

var totalArea = ee.Number(areaStats.get('total'));
var validKm2 = ee.Number(areaStats.get('valid'));

print('========== SAZLIDERE V6.3 ==========');
print('Total study area (km2)', totalArea);
print('Common valid summer area (km2)', validKm2);
print('Summer valid coverage (%)', validKm2.divide(totalArea).multiply(100));
print('Annual results table', results);

var agreementResults = results
  .filter(ee.Filter.gt('year', 2018))
  .map(function(f) {
    var proposed = ee.Number(f.get('comparable_conversion_km2'));
    var dw = ee.Number(f.get('dw_yearly_conversion_km2'));
    var overlap = ee.Number(f.get('yearly_overlap_km2'));
    var union = proposed.add(dw).subtract(overlap);

    return f.set({
      proposed_overlap_pct: ee.Algorithms.If(
        proposed.gt(0), overlap.divide(proposed).multiply(100), null
      ),
      dw_overlap_pct: ee.Algorithms.If(
        dw.gt(0), overlap.divide(dw).multiply(100), null
      ),
      spatial_iou_pct: ee.Algorithms.If(
        union.gt(0), overlap.divide(union).multiply(100), null
      )
    });
  });

print('Annual spatial agreement (DW vs summer rule)', agreementResults);

// ========================================
// 9. GRAPHS
// ========================================

print(
  ui.Chart.feature.byFeature(results, 'year', ['vegetation_km2'])
    .setChartType('LineChart')
    .setOptions({
      title: 'Vegetation Area (NDVI > 0.35, 2018-2025)',
      hAxis: {title: 'Year', format: '####'},
      vAxis: {title: 'Area (km2)'},
      lineWidth: 3,
      pointSize: 5,
      legend: {position: 'none'}
    })
);

print(
  ui.Chart.feature.byFeature(results, 'year', ['dw_built_km2'])
    .setChartType('LineChart')
    .setOptions({
      title: 'Dynamic World Built-Up Area (2018-2025)',
      hAxis: {title: 'Year', format: '####'},
      vAxis: {title: 'Area (km2)'},
      lineWidth: 2,
      pointSize: 5,
      legend: {position: 'none'}
    })
);

print(
  ui.Chart.feature.byFeature(results, 'year', ['candidate_km2', 'two_year_km2', 'cumulative_km2'])
    .setChartType('LineChart')
    .setOptions({
      title: 'Candidate Conversion and Persistence',
      hAxis: {title: 'Year', format: '####'},
      vAxis: {title: 'Area (km2)'},
      lineWidth: 2,
      pointSize: 5
    })
);

print(
  ui.Chart.feature.byFeature(
    results.filter(ee.Filter.gt('year', 2018)),
    'year',
    ['comparable_conversion_km2', 'dw_yearly_conversion_km2', 'yearly_overlap_km2']
  )
    .setChartType('ColumnChart')
    .setOptions({
      title: 'Annual Conversion Comparison (Summer Rule vs DW)',
      hAxis: {title: 'End Year', format: '####'},
      vAxis: {title: 'Area (km2)', minValue: 0},
      colors: ['#c026d3', '#2563eb', '#16a34a'],
      legend: {position: 'bottom'}
    })
);

// ========================================
// 10. V6 RULE - SPRING CHECK & COVERAGE
// ========================================

function loadSpring(year) {
  var c = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(region)
    .filterDate(year + '-04-01', year + '-06-01')
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 70))
    .map(clearSky)
    .map(alignBands);

  print('Sentinel-2 spring images - ' + year, c.size());

  var rgb = c.median()
    .setDefaultProjection(GRID)
    .clip(region);

  var ndvi = rgb.normalizedDifference(['B8', 'B4'])
    .rename('NDVI_spring');

  return {rgb: rgb, ndvi: ndvi};
}

var spring2018Obj = loadSpring(2018);
var spring2025Obj = loadSpring(2025);
var spring2018 = spring2018Obj.ndvi;
var spring2025 = spring2025Obj.ndvi;

var v6Green2018 = initialVegetation
  .or(spring2018.unmask(-1).gt(V6_SPRING_2018_MIN))
  .updateMask(commonMask);

var v6Change = v6Green2018
  .and(last.ndvi.lt(VEG_NOW))
  .and(spring2025.unmask(1).lt(V6_SPRING_MAX))
  .updateMask(commonMask);

// Water-masked V6: drop pixels that are open water in summer 2025
var water2025 = waterMask(last);
var v6w = v6Change.and(water2025.not()).updateMask(commonMask);
var v6RemovedWater = v6Change.and(water2025).updateMask(commonMask);

// Spring coverage checks inside commonMask
var s18Valid = spring2018.mask().and(commonMask);
var s25Valid = spring2025.mask().and(commonMask);
var sBothValid = s18Valid.and(s25Valid);
var skippedNoSpring25 = v6Green2018
  .and(last.ndvi.lt(VEG_NOW))
  .and(spring2025.mask().not())
  .updateMask(commonMask);

var springStats = ee.Image.cat([
  pixelArea.multiply(s18Valid.unmask(0)).updateMask(commonMask).rename('spring2018_valid_km2'),
  pixelArea.multiply(s25Valid.unmask(0)).updateMask(commonMask).rename('spring2025_valid_km2'),
  pixelArea.multiply(sBothValid.unmask(0)).updateMask(commonMask).rename('both_springs_valid_km2'),
  pixelArea.multiply(skippedNoSpring25.unmask(0)).updateMask(commonMask).rename('s25_missing_conservative_skip_km2')
]).reduceRegion({
  reducer: ee.Reducer.sum(),
  geometry: region,
  crs: CRS,
  scale: SCALE,
  maxPixels: 1e9,
  tileScale: 4
});

var v6Area = areaKm2(v6Change);
var v6wArea = areaKm2(v6w);
var persistentArea = areaKm2(last.persistentNow);

print('========== V6 & SPRING COVERAGE ==========');
print('V6 change area 2025, before water mask (km2)', v6Area);
print('Removed as water (km2)', areaKm2(v6RemovedWater));
print('V6 change area 2025, water-masked (km2)', v6wArea);
print('Persistent 2024 AND 2025 (km2)', persistentArea);
print('Spring valid area stats (km2)', springStats);
print(
  'Spring 2018 valid coverage (%)',
  ee.Number(springStats.get('spring2018_valid_km2')).divide(validKm2).multiply(100)
);
print(
  'Spring 2025 valid coverage (%)',
  ee.Number(springStats.get('spring2025_valid_km2')).divide(validKm2).multiply(100)
);

// ========================================
// 11. ZHA (2003) ZERO-SCORE DIAGNOSTIC
// ========================================

var zha25Ndbi = last.ndbi.gt(0).updateMask(commonMask);
var zha25Ndvi = last.ndvi.lte(0).updateMask(commonMask);
var zha25BothRaw = zha25Ndbi.and(zha25Ndvi).updateMask(commonMask);
var zha25ChangeWithInitVeg = initialVegetation.and(last.benchmarkBuilt).updateMask(commonMask);

var zhaDiagStats = ee.Image.cat([
  pixelArea.multiply(zha25Ndbi.unmask(0)).updateMask(commonMask).rename('zha25_ndbi_gt0_km2'),
  pixelArea.multiply(zha25Ndvi.unmask(0)).updateMask(commonMask).rename('zha25_ndvi_lte0_km2'),
  pixelArea.multiply(zha25BothRaw.unmask(0)).updateMask(commonMask).rename('zha25_both_raw_km2'),
  pixelArea.multiply(last.benchmarkBuilt.unmask(0)).updateMask(commonMask).rename('zha25_after_5x5_km2'),
  pixelArea.multiply(last.benchmarkChange.unmask(0)).updateMask(commonMask).rename('zha_change_no_initveg_km2'),
  pixelArea.multiply(zha25ChangeWithInitVeg.unmask(0)).updateMask(commonMask).rename('zha_change_with_initveg_km2')
]).reduceRegion({
  reducer: ee.Reducer.sum(),
  geometry: region,
  crs: CRS,
  scale: SCALE,
  maxPixels: 1e9,
  tileScale: 4
});

print('========== ZHA (2003) DIAGNOSTIC ==========');
print('Step-by-step area in 2025 (km2)', zhaDiagStats);

// ========================================
// 12. 2020->2021: OUR METHODS vs WORLDCOVER
// ========================================

// Only this pair of years is used because ESA WorldCover exists for 2020 and 2021 only.
// Every method answers the same question on the same pixels:
// "vegetation in 2020 -> built-up in 2021".
//
// CAUTION: WorldCover 2020 (v100) and 2021 (v200) come from different algorithm
// versions, so part of their difference is not real change. WorldCover is a
// comparison product here, NOT ground truth.
// Classes: 10 Tree, 20 Shrub, 30 Grass, 40 Cropland, 50 Built-up,
//          60 Bare/sparse, 70 Snow/ice, 80 Water, 90 Wetland, 95 Mangrove, 100 Moss.

function loadWorldCover(collectionId) {
  return ee.ImageCollection(collectionId)
    .first()
    .select('Map')
    .reduceResolution({
      reducer: ee.Reducer.mode(),
      maxPixels: 64
    })
    .reproject(GRID)
    .clip(region)
    .toInt();
}

var wc2020 = loadWorldCover('ESA/WorldCover/v100');
var wc2021 = loadWorldCover('ESA/WorldCover/v200');

var y2020 = annual[2];
var y2021 = annual[3];

// Pixels valid in Sentinel-2, Dynamic World and WorldCover
var compMask = y2021.comparisonMask
  .and(wc2020.mask())
  .and(wc2021.mask())
  .selfMask();

// --- WorldCover: vegetation class 2020 -> built-up class 2021
function wcVegetation(wc) {
  return wc.eq(10).or(wc.eq(20)).or(wc.eq(30)).or(wc.eq(40))
    .or(wc.eq(90)).or(wc.eq(95)).or(wc.eq(100));
}

var wcConv2021 = wcVegetation(wc2020).and(wc2021.eq(50));

// Opposite direction (built-up -> vegetation). This is rarely real within
// one year, so it hints at how noisy the WorldCover difference is.
var wcReverse = wc2020.eq(50).and(wcVegetation(wc2021));

// --- Proposed V6: same rule as 2018->2025, applied to 2020->2021
var spring2020 = loadSpring(2020).ndvi;
var spring2021 = loadSpring(2021).ndvi;
var land2021 = waterMask(y2021).not();

var propConv2021 = y2020.vegetation
  .or(spring2020.unmask(-1).gt(V6_SPRING_2018_MIN))
  .and(y2021.ndvi.lt(VEG_NOW))
  .and(spring2021.unmask(1).lt(V6_SPRING_MAX))
  .and(land2021);

// --- Dynamic World: classes 1-5 in 2020 -> class 6 in 2021
var dwConv2021 = y2021.dwYearlyConversion;

// --- Earlier rule (NDVI + NDBI) and NDVI-only ablation, 2020 -> 2021
var ndbiConv2021 = y2021.yearlyConversion;
var ndviConv2021 = y2020.vegetation.and(y2021.ndvi.lt(VEG_NOW));

// --- Zha-adapted: vegetation in 2020 -> Zha built-up in 2021
var zhaConv2021 = y2020.vegetation.and(y2021.benchmarkBuilt);

var CONV_2021 = [
  {id: 'wc',   name: 'WorldCover',      img: wcConv2021},
  {id: 'v6',   name: 'Proposed V6',     img: propConv2021},
  {id: 'dw',   name: 'Dynamic World',   img: dwConv2021},
  {id: 'ndbi', name: 'NDVI + NDBI',     img: ndbiConv2021},
  {id: 'ndvi', name: 'NDVI only',       img: ndviConv2021},
  {id: 'zha',  name: 'Zha-adapted',     img: zhaConv2021}
];

// Area (km2) of a yes/no map inside compMask
function compBand(img, name) {
  return pixelArea.multiply(img.unmask(0))
    .updateMask(compMask)
    .rename(name);
}

var compBands = [
  pixelArea.updateMask(compMask).rename('compared_area'),
  compBand(wcReverse, 'wc_reverse')
];

CONV_2021.forEach(function(m) {
  compBands.push(compBand(m.img, m.id + '_area'));
  compBands.push(compBand(m.img.unmask(0).and(wcConv2021.unmask(0)), m.id + '_overlap'));
});

var wcCompStats = ee.Image.cat(compBands).reduceRegion({
  reducer: ee.Reducer.sum(),
  geometry: region,
  crs: CRS,
  scale: SCALE,
  maxPixels: 1e9,
  tileScale: 4
});

// One row per method
var conv2021Table = ee.FeatureCollection(CONV_2021.map(function(m) {
  var area = ee.Number(wcCompStats.get(m.id + '_area'));
  var overlap = ee.Number(wcCompStats.get(m.id + '_overlap'));
  var union = area.add(ee.Number(wcCompStats.get('wc_area'))).subtract(overlap);

  return ee.Feature(null, {
    method: m.name,
    area_km2: area,
    overlap_with_wc_km2: overlap,
    iou_with_wc_pct: ee.Algorithms.If(
      union.gt(0), overlap.divide(union).multiply(100), null
    )
  });
}));

print('========== 2020->2021: VEGETATION TO BUILT-UP ==========');
print('Compared area (km2)', wcCompStats.get('compared_area'));
print('Results by method', conv2021Table);
print('WorldCover reverse change, built-up -> vegetation (km2)',
  wcCompStats.get('wc_reverse'));
print('Note: WorldCover 2020 and 2021 use different algorithm versions; ' +
  'overlap is agreement, not accuracy.');

// Chart A: converted area for each method
print(
  ui.Chart.feature.byFeature(conv2021Table, 'method', ['area_km2'])
    .setChartType('ColumnChart')
    .setOptions({
      title: 'Vegetation to Built-Up, 2020->2021, by Method',
      hAxis: {title: 'Method'},
      vAxis: {title: 'Area (km2)', minValue: 0},
      colors: ['#c026d3'],
      legend: {position: 'none'}
    })
);

// Chart B: how much of each method's area WorldCover also marks as converted
print(
  ui.Chart.feature.byFeature(
    conv2021Table.filter(ee.Filter.neq('method', 'WorldCover')),
    'method',
    ['area_km2', 'overlap_with_wc_km2']
  )
    .setChartType('ColumnChart')
    .setOptions({
      title: '2020->2021: Method Area and Overlap with WorldCover',
      hAxis: {title: 'Method'},
      vAxis: {title: 'Area (km2)', minValue: 0},
      colors: ['#c026d3', '#16a34a'],
      series: {
        0: {labelInLegend: 'Area found by method'},
        1: {labelInLegend: 'Also in WorldCover'}
      },
      legend: {position: 'bottom'}
    })
);

Export.table.toDrive({
  collection: conv2021Table,
  description: 'Sazlidere_v6_3_Conversion_2020_2021',
  fileFormat: 'CSV',
  selectors: ['method', 'area_km2', 'overlap_with_wc_km2', 'iou_with_wc_pct']
});

// ========================================
// 13. FINAL 3-CLASS MAP
// ========================================

// Mutually exclusive partition of commonMask:
//   1 = Persistent vegetation (summer NDVI > 0.35 in both 2018 and 2025)
//   2 = V6 conversion candidate (spring check, water-masked)
//   3 = Other / non-converted (water, pre-2018 built-up, seasonal recovery,
//       NDVI 0.25-0.35, or masked spring 2025 pixels)

var stableVeg = initialVegetation
  .and(last.vegetation)
  .updateMask(commonMask);

var final3Map = ee.Image.constant(3)
  .setDefaultProjection(GRID)
  .where(stableVeg, 1)
  .where(v6w, 2)
  .updateMask(commonMask)
  .rename('final_class')
  .toByte();

var final3Stats = ee.Image.cat([
  pixelArea.multiply(final3Map.eq(1)).updateMask(commonMask).rename('class1_persistent_veg_km2'),
  pixelArea.multiply(final3Map.eq(2)).updateMask(commonMask).rename('class2_v6_conversion_km2'),
  pixelArea.multiply(final3Map.eq(3)).updateMask(commonMask).rename('class3_other_non_converted_km2')
]).reduceRegion({
  reducer: ee.Reducer.sum(),
  geometry: region,
  crs: CRS,
  scale: SCALE,
  maxPixels: 1e9,
  tileScale: 4
});

print('========== FINAL 3-CLASS MAP ==========');
print('Areas (km2)', final3Stats);
print(
  'Class shares (%)',
  ee.Dictionary({
    class1_pct: ee.Number(final3Stats.get('class1_persistent_veg_km2')).divide(validKm2).multiply(100),
    class2_pct: ee.Number(final3Stats.get('class2_v6_conversion_km2')).divide(validKm2).multiply(100),
    class3_pct: ee.Number(final3Stats.get('class3_other_non_converted_km2')).divide(validKm2).multiply(100)
  })
);

// ========================================
// 14. REFERENCE POINTS, EXPORT & VALIDATION
// ========================================

// Kept identical to v6code.js so existing manually labeled points match.
var dwChange1825 = first.dw.gte(1)
  .and(first.dw.lte(5))
  .and(last.dw.eq(6));

var stratum = ee.Image.constant(5)
  .where(first.vegetation.and(last.vegetation), 4)
  .where(dwChange1825.and(last.candidate.not()).and(last.cumulative.not()), 3)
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
  last.ndbi.rename('ndbi_2025'),
  v6Change.unmask(0).rename('pred_v6'),
  v6w.unmask(0).rename('pred_v6w'),
  last.persistentNow.unmask(0).rename('pred_persistent_2024_2025'),
  spring2018.unmask(-9).rename('spring_ndvi_2018'),
  spring2025.unmask(-9).rename('spring_ndvi_2025')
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
  var id = ee.Number.parse(ee.Algorithms.String(f.get('system:index')));
  var coordinates = ee.Number(xy.get(1)).format('%.7f')
    .cat(', ')
    .cat(ee.Number(xy.get(0)).format('%.7f'));

  return f.set({
    point_id: id,
    half: ee.Algorithms.If(id.mod(2).eq(0), 'tune', 'test'),
    coordinates: coordinates,
    label: '',
    notes: ''
  });
});

print('========== REFERENCE POINTS ==========');
print('Total reference points', referencePoints.size());
print('Points per group', referencePoints.aggregate_histogram('stratum'));

// Fixed: 'point_id' is now included in selectors!
Export.table.toDrive({
  collection: referencePoints,
  description: 'Sazlidere_reference_points_v6_3',
  fileFormat: 'CSV',
  selectors: [
    'system:index',
    'point_id',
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
    'pred_v6w',
    'pred_persistent_2024_2025',
    'spring_ndvi_2018',
    'spring_ndvi_2025',
    'half'
  ]
});

function safeDivide(a, b) {
  a = ee.Number(a);
  b = ee.Number(b);
  return ee.Algorithms.If(b.gt(0), a.divide(b.max(1)), null);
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

  return ee.Feature(null, {
    method: predField,
    TP: tp,
    FP: fp,
    FN: fn,
    TN: tn,
    precision: safeDivide(tp, tp.add(fp)),
    recall: safeDivide(tp, tp.add(fn)),
    F1: safeDivide(
      ee.Number(2).multiply(tp),
      ee.Number(2).multiply(tp).add(fp).add(fn)
    ),
    IoU: safeDivide(tp, tp.add(fp).add(fn))
  });
}

var METHODS = [
  'pred_v6w',
  'pred_v6',
  'pred_persistent_2024_2025',
  'pred_proposed_2025',
  'pred_ablation_2025',
  'pred_zha_2025',
  'pred_dw_2025'
];

function metricTable(fc) {
  return ee.FeatureCollection(
    METHODS.map(function(m) { return metrics(fc, m); })
  );
}

if (LABELS_ASSET) {
  var labelTable = (typeof LABELS_ASSET === 'string')
    ? ee.FeatureCollection(LABELS_ASSET)
    : LABELS_ASSET;

  var labels = labelTable
    .filter(ee.Filter.notNull(['point_id', 'label']))
    .filter(ee.Filter.neq('label', ''))
    .filter(ee.Filter.inList('label', [0, 1, 2, '0', '1', '2']))
    .map(function(f) {
      return f.set({
        point_id: ee.Number.parse(ee.Algorithms.String(f.get('point_id'))),
        label: ee.Number.parse(ee.Algorithms.String(f.get('label')))
      });
    })
    .filter(ee.Filter.inList('label', [0, 1]));

  var joined = ee.Join.inner().apply(
    referencePoints,
    labels,
    ee.Filter.equals({leftField: 'point_id', rightField: 'point_id'})
  );

  var evaluated = ee.FeatureCollection(
    joined.map(function(j) {
      var p = ee.Feature(j.get('primary'));
      var l = ee.Feature(j.get('secondary'));
      return p.set('label', l.get('label'));
    })
  );

  var testHalf = evaluated.filter(ee.Filter.eq('half', 'test'));

  print('Labeled points used (0/1 only)', evaluated.size());
  print('Labeled points per group', evaluated.aggregate_histogram('stratum'));
  print('Labeled points with missing spring 2025 (-9)',
    evaluated.filter(ee.Filter.eq('spring_ndvi_2025', -9)).size());
  print('TEST points', testHalf.size());
  print('========== ACCURACY: TEST HALF ==========');
  print(metricTable(testHalf));
  print('========== ACCURACY: ALL LABELS ==========');
  print(metricTable(evaluated));
} else {
  print('Validation pending: upload labeled CSV (with point_id & label) and set LABELS_ASSET.');
}

// ========================================
// 15. MAP LAYERS (DEMO-READY ORDER) & MULTI-LAYER LEGEND
// ========================================

var rgbVis = {bands: ['B4', 'B3', 'B2'], min: 0, max: 3000};
var ndviVis = {min: 0, max: 0.8, palette: ['7f5539', 'fef08a', '66bb6a', '1b5e20']};

// Core demo layers
Map.addLayer(first.rgb, rgbVis, '01 | RGB 2018 (Summer)', false);
Map.addLayer(last.rgb, rgbVis, '02 | RGB 2025 (Summer)', true);
Map.addLayer(spring2018Obj.rgb, rgbVis, '03 | Spring RGB 2018 (Apr-May)', false);
Map.addLayer(spring2025Obj.rgb, rgbVis, '04 | Spring RGB 2025 (Apr-May)', false);
Map.addLayer(spring2018, ndviVis, '05 | Spring NDVI 2018', false);
Map.addLayer(spring2025, ndviVis, '06 | Spring NDVI 2025', false);
Map.addLayer(dwChange1825.updateMask(commonMask).selfMask(), {palette: ['d63d34']}, '07 | DW Conversion (2018->2025)', false);
Map.addLayer(wcConv2021.updateMask(compMask).selfMask(), {palette: ['ff9100']}, '08a | WorldCover Conv (2020->2021)', false);
Map.addLayer(propConv2021.updateMask(compMask).selfMask(), {palette: ['c026d3']}, '08b | Proposed V6 Conv (2020->2021)', false);
Map.addLayer(dwConv2021.updateMask(compMask).selfMask(), {palette: ['2563eb']}, '08c | DW Conv (2020->2021)', false);
Map.addLayer(annual[3].rgb, rgbVis, '08d | RGB 2021 (Summer)', false);
Map.addLayer(final3Map, {min: 1, max: 3, palette: ['2e7d32', 'e53935', 'bdbdbd']}, '09 | V6 Final 3-Class Map', false);
Map.addLayer(v6w.selfMask(), {palette: ['00e5ff']}, '10 | V6 Candidates (water-masked)', true);
Map.addLayer(v6RemovedWater.selfMask(), {palette: ['0d47a1']}, '10b | V6 pixels removed as water', false);
Map.addLayer(last.persistentNow.selfMask(), {palette: ['11c77b']}, '11 | Persistent 2024 AND 2025 (NDVI+NDBI)', false);
Map.addLayer(ee.Image().byte().paint(region, 1, 2), {palette: ['ffff00']}, '12 | Study Area Boundary', true);
Map.addLayer(referencePoints.style({color: 'yellow', pointSize: 4}), {}, '13 | Reference Points (250)', false);

// Optional deep-dive layers (toggle SHOW_EXTRA_LAYERS = true at top)
if (SHOW_EXTRA_LAYERS) {
  annual.forEach(function(x, index) {
    if (index > 0 && index < 7) {
      Map.addLayer(x.rgb, rgbVis, 'Extra | RGB ' + x.year, false);
    }
    if (index > 0) {
      Map.addLayer(x.candidate.selfMask(), {palette: ['ff00ff']}, 'Extra | Candidate ' + x.year, false);
      Map.addLayer(
        x.yearlyConversion.selfMask(),
        {palette: ['c026d3']},
        'Extra | Year-to-Year ' + annual[index - 1].year + '-' + x.year,
        false
      );

      var diagnostic = ee.Image.constant(0)
        .setDefaultProjection(GRID)
        .where(x.comparableConversion.and(x.dwYearlyConversion.not()), 1)
        .where(x.dwYearlyConversion.and(x.comparableConversion.not()), 2)
        .where(x.yearlyOverlap, 3)
        .updateMask(x.comparisonMask)
        .rename('diagnostic');

      Map.addLayer(
        diagnostic.selfMask(),
        {min: 1, max: 3, palette: ['ff00ff', '2563eb', '16a34a']},
        'Extra | Diagnostic ' + annual[index - 1].year + '-' + x.year,
        false
      );
    }
  });

  Map.addLayer(last.vegetationLoss.selfMask(), {palette: ['ff9830']}, 'Extra | Vegetation Loss 2025', false);
  Map.addLayer(last.cumulative.selfMask(), {palette: ['18b56b']}, 'Extra | Ever Persistent History', false);
  Map.addLayer(last.benchmarkChange.selfMask(), {palette: ['ffd83d']}, 'Extra | Zha-Adapted 2025', false);

  var prevYr = annual[6];
  var pixelDiagnostic = ee.Image.cat([
    prevYr.ndvi.rename('NDVI_2024'),
    last.ndvi.rename('NDVI_2025'),
    prevYr.ndbi.rename('NDBI_2024'),
    last.ndbi.rename('NDBI_2025'),
    last.ndvi.subtract(prevYr.ndvi).rename('NDVI_Change'),
    last.ndbi.subtract(prevYr.ndbi).rename('NDBI_Change'),
    prevYr.dw.rename('DW_Class_2024'),
    last.dw.rename('DW_Class_2025'),
    last.yearlyConversion.rename('Proposed_Prediction'),
    last.dwYearlyConversion.rename('DW_Prediction')
  ]).updateMask(last.comparisonMask);

  Map.addLayer(pixelDiagnostic, {}, 'Extra | Pixel Diagnostic 2024-2025', false);
}

Map.centerObject(region, 11);

// Compact Multi-Layer Legend Switcher (palettes matched to layers above)
var legendPanel = ui.Panel({
  style: {
    position: 'bottom-left',
    padding: '8px 10px',
    width: '260px',
    backgroundColor: 'rgba(255, 255, 255, 0.92)'
  }
});

var legendTitle = ui.Label('Legend', {
  fontWeight: 'bold', fontSize: '13px', margin: '0 0 6px 0'
});

var legendBody = ui.Panel({style: {margin: '4px 0 0 0'}});

function makeRow(color, name) {
  var box = ui.Label('', {
    backgroundColor: color,
    padding: '7px',
    margin: '0 6px 3px 0',
    border: '1px solid #666'
  });
  var desc = ui.Label(name, {margin: '0 0 3px 0', fontSize: '11px'});
  return ui.Panel({
    widgets: [box, desc],
    layout: ui.Panel.Layout.Flow('horizontal')
  });
}

function makeGradientBar(palette, minVal, maxVal, caption) {
  var bar = ui.Thumbnail({
    image: ee.Image.pixelLonLat().select(0),
    params: {bbox: [0, 0, 1, 0.1], dimensions: '220x12', format: 'png', min: 0, max: 1, palette: palette},
    style: {stretch: 'horizontal', margin: '2px 0 2px 0'}
  });
  var labels = ui.Panel({
    widgets: [
      ui.Label(minVal, {fontSize: '10px', margin: '0'}),
      ui.Label(caption, {fontSize: '10px', fontWeight: 'bold', margin: '0 auto'}),
      ui.Label(maxVal, {fontSize: '10px', margin: '0'})
    ],
    layout: ui.Panel.Layout.Flow('horizontal')
  });
  return ui.Panel([bar, labels]);
}

var legendViews = {
  '09 | V6 Final 3-Class Map': function() {
    legendBody.add(makeRow('#2e7d32', '1: Persistent veg (2018 & 2025)'));
    legendBody.add(makeRow('#e53935', '2: V6 conversion candidate'));
    legendBody.add(makeRow('#bdbdbd', '3: Other / non-converted (water, built, seasonal)'));
  },
  '05-06 | Spring NDVI (2018 / 2025)': function() {
    legendBody.add(makeGradientBar(
      ndviVis.palette,
      '0.0 (Bare/Built)', '0.8 (Dense Veg)', 'NDVI'
    ));
  },
  '08 | 2020->2021 Comparison': function() {
    legendBody.add(makeRow('#ff9100', '08a: WorldCover Conv (2020->2021)'));
    legendBody.add(makeRow('#c026d3', '08b: Proposed V6 Conv (2020->2021)'));
    legendBody.add(makeRow('#2563eb', '08c: DW Conv (2020->2021)'));
  },
  '07 / 10 / 11 | Masks & Points': function() {
    legendBody.add(makeRow('#d63d34', '07: DW Conversion (2018->2025)'));
    legendBody.add(makeRow('#00e5ff', '10: V6 Candidates (water-masked)'));
    legendBody.add(makeRow('#0d47a1', '10b: Removed as water'));
    legendBody.add(makeRow('#11c77b', '11: Persistent 2024 & 2025'));
    legendBody.add(makeRow('#ffff00', '12-13: Boundary / 250 Points'));
  },
  'Hide (RGB / clean view)': function() {
    legendBody.add(ui.Label('No legend needed for RGB layers.', {fontSize: '10px', color: '#555'}));
  }
};

var legendSelect = ui.Select({
  items: Object.keys(legendViews),
  value: '09 | V6 Final 3-Class Map',
  style: {stretch: 'horizontal', margin: '0 0 4px 0'},
  onChange: function(key) {
    legendBody.clear();
    legendViews[key]();
  }
});

legendPanel.add(legendTitle);
legendPanel.add(legendSelect);
legendPanel.add(legendBody);
legendViews['09 | V6 Final 3-Class Map']();
Map.add(legendPanel);

// ========================================
// 16. EXPORTS & RUNTIME TIMER
// ========================================

Export.table.toDrive({
  collection: results,
  description: 'Sazlidere_Annual_v6_3_2018_2025',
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

if (EXPORT_FINAL_GEOTIFF) {
  Export.image.toDrive({
    image: final3Map,
    description: 'Sazlidere_V6_Final_3Class_20m',
    region: region,
    crs: CRS,
    scale: SCALE,
    maxPixels: 1e9
  });
}

print('================================');
print('V6.3 setup ready. Tasks > RUN to export CSVs.');
print('================================');

ee.Dictionary({
  annual_rows: results.size(),
  v6_km2: v6wArea,
  final_3class_km2: final3Stats,
  wc_check_km2: wcCompStats,
  zha_diag_km2: zhaDiagStats
}).evaluate(function(val, err) {
  var elapsedSec = ((new Date().getTime() - _tStart) / 1000).toFixed(1);
  if (err) {
    print('Runtime check error:', err);
  } else {
    print('========== RUNTIME ==========');
    print('End-to-end evaluation time (s)', Number(elapsedSec));
    print('Approx. minutes (limit: 30 min)', Number((elapsedSec / 60).toFixed(2)));
  }
});
