
/*
 EHB 466E - SAZLIDERE PROJECT
 Vegetation-to-Built-Up Land Conversion
 Istanbul, 2018-2025

 Preliminary NDVI + NDBI analysis
*/

// ======================================
// 1. STUDY AREA AND PARAMETERS
// ======================================

var region = ee.Geometry.Rectangle([
  28.62, 41.10, 28.78, 41.20
]);

var vegetationThreshold = 0.35;
var lowVegetationThreshold = 0.25;
var builtThreshold = 0.0;
var ndbiIncreaseThreshold = 0.10;

// ======================================
// 2. CLOUD MASKING
// ======================================

function maskClouds(image) {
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

// ======================================
// 3. SENTINEL-2 COMPOSITES
// ======================================

function getImage(year) {

  var images = ee.ImageCollection(
    'COPERNICUS/S2_SR_HARMONIZED'
  )
  .filterBounds(region)
  .filterDate(
    year + '-06-01',
    year + '-10-01'
  )
  .filter(
    ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 70)
  )
  .map(maskClouds)
  .select(['B2', 'B3', 'B4', 'B8', 'B11']);

  print('Images ' + year, images.size());

  return images.median().clip(region);
}

var image2018 = getImage(2018);
var image2025 = getImage(2025);

// ======================================
// 4. NDVI AND NDBI
// ======================================

function getNDVI(image) {
  return image.normalizedDifference(
    ['B8', 'B4']
  ).rename('NDVI');
}

function getNDBI(image) {
  return image.normalizedDifference(
    ['B11', 'B8']
  ).rename('NDBI');
}

var ndvi2018 = getNDVI(image2018);
var ndvi2025 = getNDVI(image2025);

var ndbi2018 = getNDBI(image2018);
var ndbi2025 = getNDBI(image2025);

// Compare only pixels valid in both years
var commonMask = ndvi2018.mask()
  .and(ndvi2025.mask())
  .and(ndbi2018.mask())
  .and(ndbi2025.mask());

var ndviChange = ndvi2025
  .subtract(ndvi2018)
  .updateMask(commonMask);

var ndbiChange = ndbi2025
  .subtract(ndbi2018)
  .updateMask(commonMask);

// ======================================
// 5. VEGETATION CHANGE
// ======================================

var vegetation2018 = ndvi2018
  .gt(vegetationThreshold)
  .updateMask(commonMask);

var vegetation2025 = ndvi2025
  .gt(vegetationThreshold)
  .updateMask(commonMask);

var vegetationLoss = vegetation2018
  .and(vegetation2025.not())
  .updateMask(commonMask);

// ======================================
// 6. POSSIBLE BUILT-UP CONVERSION
// ======================================

// NDVI-only baseline
var baseline = vegetationLoss;

// More restrictive NDVI + NDBI method
var conversion = vegetation2018
  .and(ndvi2025.lt(lowVegetationThreshold))
  .and(ndbi2025.gt(builtThreshold))
  .and(ndbiChange.gt(ndbiIncreaseThreshold))
  .updateMask(commonMask);

// ======================================
// 7. AREA CALCULATION
// ======================================

function areaKm2(mask) {

  var area = ee.Image.pixelArea()
    .divide(1e6)
    .rename('area')
    .updateMask(mask);

  var result = area.reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: region,
    scale: 20,
    maxPixels: 1e9,
    tileScale: 4
  });

  return ee.Number(
    ee.Algorithms.If(
      result.get('area'),
      result.get('area'),
      0
    )
  );
}

print('========== RESULTS ==========');

print('Study area (km2)',
      region.area().divide(1e6));

print('Vegetation 2018 (km2)',
      areaKm2(vegetation2018));

print('Vegetation 2025 (km2)',
      areaKm2(vegetation2025));

print('NDVI vegetation loss (km2)',
      areaKm2(vegetationLoss));

print('Potential conversion (km2)',
      areaKm2(conversion));

print('NDBI increase > 0.10 area (km2)',
      areaKm2(
        ndbiChange.gt(ndbiIncreaseThreshold)
          .updateMask(commonMask)
      ));

// ======================================
// 8. MAP LAYERS
// ======================================

var rgbVis = {
  bands: ['B4', 'B3', 'B2'],
  min: 0,
  max: 3000
};

var ndviVis = {
  min: 0,
  max: 0.8,
  palette: [
    'brown', 'yellow',
    'lightgreen', 'green'
  ]
};

var ndbiVis = {
  min: -0.5,
  max: 0.5,
  palette: [
    'blue', 'white', 'orange', 'red'
  ]
};

var changeVis = {
  min: -0.4,
  max: 0.4,
  palette: [
    'blue', 'white', 'red'
  ]
};

Map.addLayer(
  image2018, rgbVis, 'RGB 2018', false
);

Map.addLayer(
  image2025, rgbVis, 'RGB 2025', true
);

Map.addLayer(
  ndvi2018, ndviVis, 'NDVI 2018', false
);

Map.addLayer(
  ndvi2025, ndviVis, 'NDVI 2025', false
);

Map.addLayer(
  ndbi2018, ndbiVis, 'NDBI 2018', false
);

Map.addLayer(
  ndbi2025, ndbiVis, 'NDBI 2025', false
);

Map.addLayer(
  ndviChange, changeVis, 'NDVI Change', false
);

Map.addLayer(
  ndbiChange, changeVis, 'NDBI Change', false
);

Map.addLayer(
  baseline.selfMask(),
  {palette: ['ff3300']},
  'NDVI Vegetation Loss',
  false
);

Map.addLayer(
  conversion.selfMask(),
  {palette: ['ff00ff']},
  'POTENTIAL BUILT-UP CONVERSION',
  true
);

Map.addLayer(
  region,
  {color: 'yellow'},
  'Study Area Boundary',
  true
);

Map.centerObject(region, 11);

print('Analysis completed.');
