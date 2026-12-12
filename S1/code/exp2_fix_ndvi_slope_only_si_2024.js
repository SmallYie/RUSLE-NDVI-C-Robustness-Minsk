// ============================================================================
// STANDALONE GEE REPAIR SCRIPT — NDVI & SLOPE AUDIT ONLY (SI 2024)
// Fixes: EXP2_RUSLE_Domain_NDVI_Slope_Audit_SI_2024.csv
// ============================================================================

var DISTRICTS_ASSET = 'projects/YOUR_EE_PROJECT/assets/minsk_region_districts';
var RUSLE_VDK_SI_ASSET = 'projects/YOUR_EE_PROJECT/assets/RUSLE_VDK_SI_2024';
var RUSLE_LINEAR_SI_ASSET = 'projects/YOUR_EE_PROJECT/assets/RUSLE_LINEAR_SI_2024';

var EXPORT_FOLDER = 'RUSLE_Minsk_SI_2024';
var ANALYSIS_CRS = 'EPSG:32635';
var ANALYSIS_SCALE = 30;

var districts = ee.FeatureCollection(DISTRICTS_ASSET);
var region = districts.geometry();

var rusleVDK0 = ee.Image(RUSLE_VDK_SI_ASSET).select(0).toFloat();
var rusleLinear0 = ee.Image(RUSLE_LINEAR_SI_ASSET).select(0).toFloat();

var validVDK = rusleVDK0.mask().unmask(0).gt(0).and(rusleVDK0.unmask(-9999).gte(0));
var validLinear = rusleLinear0.mask().unmask(0).gt(0).and(rusleLinear0.unmask(-9999).gte(0));

var commonValidBinary = validVDK.and(validLinear).clip(region);
var validMask = commonValidBinary.eq(1);
var excludedMask = commonValidBinary.unmask(0).eq(0).clip(region);

var pixelAreaHa = ee.Image.pixelArea().divide(10000).rename('area_ha').clip(region);

function numOrZero(v) {
  return ee.Number(ee.Algorithms.If(v, v, 0));
}

// Handles BOTH prefixed ("NDVI_2024_mean") and unprefixed ("mean") keys!
function getStat(dict, bandName, statSuffix) {
  dict = ee.Dictionary(dict);
  var prefixedKey = ee.String(bandName).cat('_').cat(statSuffix);
  return ee.Algorithms.If(
    dict.contains(prefixedKey),
    dict.get(prefixedKey),
    ee.Algorithms.If(dict.contains(statSuffix), dict.get(statSuffix), null)
  );
}

function safePct(num, den) {
  num = numOrZero(num);
  den = numOrZero(den);
  return ee.Number(ee.Algorithms.If(den.gt(0), num.divide(den).multiply(100), 0));
}

// Areas
var regionGeomAreaHa = region.area(1).divide(10000);
var validRasterAreaHa = numOrZero(
  pixelAreaHa.updateMask(validMask).reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: region,
    scale: ANALYSIS_SCALE,
    crs: ANALYSIS_CRS,
    maxPixels: 1e13,
    tileScale: 16
  }).get('area_ha')
);
var excludedExactAreaHa = regionGeomAreaHa.subtract(validRasterAreaHa);

// Sentinel-2 2024 Annual Median NDVI
function prepareS2NDVI(image) {
  var scl = image.select('SCL');
  var qMask = scl.neq(3).and(scl.neq(8)).and(scl.neq(9)).and(scl.neq(10)).and(scl.neq(11));
  var red = image.select('B4').multiply(0.0001);
  var nir = image.select('B8').multiply(0.0001);
  var denom = nir.add(red);
  return nir.subtract(red).divide(denom)
    .rename('NDVI_2024')
    .toFloat()
    .updateMask(denom.neq(0))
    .updateMask(qMask);
}

var ndvi2024 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(region)
  .filterDate('2024-01-01', '2025-01-01')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 40))
  .map(prepareS2NDVI)
  .median()
  .select(0)
  .rename('NDVI_2024')
  .toFloat()
  .clip(region);

var slopeDeg = ee.Terrain.slope(
  ee.Image('USGS/SRTMGL1_003').select('elevation').clip(region)
).rename('Slope_deg').toFloat().clip(region);

var statsReducer = ee.Reducer.mean()
  .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
  .combine({reducer2: ee.Reducer.percentile([25, 50, 75]), sharedInputs: true});

function reduceStats(img, mask) {
  return ee.Dictionary(
    img.updateMask(mask).reduceRegion({
      reducer: statsReducer,
      geometry: region,
      scale: ANALYSIS_SCALE,
      crs: ANALYSIS_CRS,
      maxPixels: 1e13,
      tileScale: 16
    })
  );
}

var validNDVIStats  = reduceStats(ndvi2024, validMask);
var exclNDVIStats   = reduceStats(ndvi2024, excludedMask);
var validSlopeStats = reduceStats(slopeDeg, validMask);
var exclSlopeStats  = reduceStats(slopeDeg, excludedMask);

function computeSMD(vDict, eDict, bandName) {
  var vMean = numOrZero(getStat(vDict, bandName, 'mean'));
  var eMean = numOrZero(getStat(eDict, bandName, 'mean'));
  var vSD   = numOrZero(getStat(vDict, bandName, 'stdDev'));
  var eSD   = numOrZero(getStat(eDict, bandName, 'stdDev'));
  var pooledSD = vSD.pow(2).add(eSD.pow(2)).divide(2).sqrt();
  return ee.Number(ee.Algorithms.If(pooledSD.gt(0), vMean.subtract(eMean).divide(pooledSD), 0));
}

var exp2AuditFC = ee.FeatureCollection([
  ee.Feature(null, {
    Experiment: 'Modelling-domain composition audit (SI 2024)',
    Spatial_unit: 'Minsk Region',
    Analysis_year: 2024,
    Analysis_scale_m: ANALYSIS_SCALE,
    Analysis_CRS: ANALYSIS_CRS,
    Region_geometry_area_ha: regionGeomAreaHa,
    Valid_area_ha: validRasterAreaHa,
    Excluded_area_ha: excludedExactAreaHa,
    Valid_area_pct_region: safePct(validRasterAreaHa, regionGeomAreaHa),
    Excluded_area_pct_region: safePct(excludedExactAreaHa, regionGeomAreaHa),
    Valid_NDVI_mean: getStat(validNDVIStats, 'NDVI_2024', 'mean'),
    Valid_NDVI_median: getStat(validNDVIStats, 'NDVI_2024', 'p50'),
    Valid_NDVI_stdDev: getStat(validNDVIStats, 'NDVI_2024', 'stdDev'),
    Valid_NDVI_P25: getStat(validNDVIStats, 'NDVI_2024', 'p25'),
    Valid_NDVI_P75: getStat(validNDVIStats, 'NDVI_2024', 'p75'),
    Excluded_NDVI_mean: getStat(exclNDVIStats, 'NDVI_2024', 'mean'),
    Excluded_NDVI_median: getStat(exclNDVIStats, 'NDVI_2024', 'p50'),
    Excluded_NDVI_stdDev: getStat(exclNDVIStats, 'NDVI_2024', 'stdDev'),
    Excluded_NDVI_P25: getStat(exclNDVIStats, 'NDVI_2024', 'p25'),
    Excluded_NDVI_P75: getStat(exclNDVIStats, 'NDVI_2024', 'p75'),
    NDVI_standardised_difference: computeSMD(validNDVIStats, exclNDVIStats, 'NDVI_2024'),
    Valid_slope_mean_deg: getStat(validSlopeStats, 'Slope_deg', 'mean'),
    Valid_slope_median_deg: getStat(validSlopeStats, 'Slope_deg', 'p50'),
    Valid_slope_stdDev_deg: getStat(validSlopeStats, 'Slope_deg', 'stdDev'),
    Valid_slope_P25_deg: getStat(validSlopeStats, 'Slope_deg', 'p25'),
    Valid_slope_P75_deg: getStat(validSlopeStats, 'Slope_deg', 'p75'),
    Excluded_slope_mean_deg: getStat(exclSlopeStats, 'Slope_deg', 'mean'),
    Excluded_slope_median_deg: getStat(exclSlopeStats, 'Slope_deg', 'p50'),
    Excluded_slope_stdDev_deg: getStat(exclSlopeStats, 'Slope_deg', 'stdDev'),
    Excluded_slope_P25_deg: getStat(exclSlopeStats, 'Slope_deg', 'p25'),
    Excluded_slope_P75_deg: getStat(exclSlopeStats, 'Slope_deg', 'p75'),
    Slope_standardised_difference: computeSMD(validSlopeStats, exclSlopeStats, 'Slope_deg')
  })
]);

Export.table.toDrive({
  collection: exp2AuditFC,
  description: 'EXP2_RUSLE_Domain_NDVI_Slope_Audit_SI_2024_v2',
  folder: EXPORT_FOLDER,
  fileFormat: 'CSV'
});

print('Queued EXP2_RUSLE_Domain_NDVI_Slope_Audit_SI_2024_v2 — click Run in Tasks!');