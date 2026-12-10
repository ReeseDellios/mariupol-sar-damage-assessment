/****************************************************************************
 * Mapping the destruction of Mariupol, Feb–May 2022, with Sentinel-1 SAR
 * GIS 5040 final project, Reese Dellios
 *
 * Pixel-Wise T-Test (PWTT), ported to the Earth Engine Code Editor from
 * Ballinger's pwtt Python package (github.com/oballinger/PWTT, pwtt/__init__.py),
 * using its defaults: S1_GRD_FLOAT, per-image Lee filter, natural log,
 * Welch t-test per orbit track, Stouffer combination across tracks,
 * 10 m Gaussian focal median + 50/100/150 m multi-scale smoothing,
 * threshold T > 3.3.
 *
 * One deliberate difference from the package: the built-up mask is
 * ESA WorldCover 2021 (class 50, as in my proposal) instead of the
 * package's Dynamic World "built" probability > 0.1.
 *
 * HOW TO RUN
 *   1. Point LIVO_POINTS / LIVO_AOI in section 1 at your UNOSAT assets.
 *   2. Run. Read the Console top to bottom.
 *   3. Start the exports in the Tasks tab (they save to Google Drive).
 ****************************************************************************/


// =====================================================================
// 1. SETTINGS
// =====================================================================

var AOI = ee.Geometry.Rectangle([37.45, 47.03, 37.70, 47.16]);

var BASE_START = '2021-02-24';   // baseline: 24 Feb 2021 ...
var WAR_START  = '2022-02-24';   // ... to 23 Feb 2022; siege starts 24 Feb 2022
var ORBITS     = [43, 116, 94];  // tracks checked in the proposal
var THRESHOLD  = 3.3;            // PWTT package default, fixed in advance.
                                 // NOT tuned to the UNOSAT labels.

// Growing windows for the monthly maps. End dates are exclusive in
// filterDate, so '2022-04-01' means "through 31 March".
var MAP_WINDOWS = [
  {name: 'to_31Mar', label: '31 Mar', end: '2022-04-01'},
  {name: 'to_30Apr', label: '30 Apr', end: '2022-05-01'},
  {name: 'to_20May', label: '20 May', end: '2022-05-21'}
];

// The three study zones from Figure 1, as [west, south, east, north]
// in degrees (WGS84). Planar edges (geodesic = false), matching the
// rectangles drawn in the Code Editor.
var LIVOBEREZHNYI = ee.Geometry.Rectangle(   // east bank (yellow in Figure 1)
  [37.62321183964978, 47.090620452193605, 37.69496629521618, 47.13734956179812], null, false);
var CITY_CENTER   = ee.Geometry.Rectangle(   // administrative center (green)
  [37.48553941533337, 47.08220485468436, 37.56690690800915, 47.13571473588707], null, false);
var AZOVSTAL      = ee.Geometry.Rectangle(   // industrial area (blue)
  [37.569310167286496, 47.077061335018236, 37.619778612110714, 47.11282189551291], null, false);

// UNOSAT labels: upload the UNOSAT shapefiles as Earth Engine table assets
// (Assets > New > Shape files) and paste their asset IDs here.
//
// UNOSAT Livoberezhnyi + Zhovtnevyi file (HDX, 12 May 2022 product):
//   DA layer  = 5,660 points, one per assessed building, with TWO labels:
//     d_Main_Dam  = class on 14 March 2022 (WorldView-2)
//     d_Main_D_1  = class in May 2022 (WorldView-3, 7 / 8 / 12 May)
//   AOI layer = the two areas UNOSAT actually assessed.
var LIVO_POINTS = 'projects/lab1reesedellios082426/assets/UNOSAT_Mariupol_Livoberezhyny_DA_12May2022';
var LIVO_AOI    = 'projects/lab1reesedellios082426/assets/UNOSAT_Mariupol_Livoberezhyny_AOI_12May2022';

// Each UNOSAT label set is compared with a radar window that ends on its
// imagery date (end dates are exclusive).
var VALIDATION = [
  {
    name: 'Livo_Zhov_14Mar',
    points: LIVO_POINTS, aoi: LIVO_AOI,
    field: 'd_Main_Dam',
    imagery: 'WorldView-2, 14 March 2022',
    windowEnd: '2022-03-15'   // radar window 24 Feb – 14 Mar
  },
  {
    name: 'Livo_Zhov_May',
    points: LIVO_POINTS, aoi: LIVO_AOI,
    field: 'd_Main_D_1',
    imagery: 'WorldView-3, 7, 8 and 12 May 2022',
    windowEnd: '2022-05-13'   // radar window 24 Feb – 12 May
  }
  // Azovstal is not validated: no UNOSAT labels were used for it. To add
  // it, upload UNOSAT's Azovstal file (imagery 25 April 2022) and add an
  // entry with windowEnd '2022-04-26'.
];

// Class labels exactly as spelled in the UNOSAT file.
var DAMAGED_CLASSES   = ['Destroyed', 'Severe Damage', 'Moderate Damage'];
var UNDAMAGED_CLASSES = ['No Visible Damage'];
// 'Possible Damage' and impact craters are left out of the counts.

// Each UNOSAT point is scored by the mean T within this radius (metres).
var BUFFER_M = 10;


// =====================================================================
// 2. CHECKS
// =====================================================================

var ZONES = ee.FeatureCollection([
  ee.Feature(LIVOBEREZHNYI, {zone: 'Livoberezhnyi'}),
  ee.Feature(CITY_CENTER,   {zone: 'City center'}),
  ee.Feature(AZOVSTAL,      {zone: 'Azovstal'}),
  ee.Feature(AOI,           {zone: 'Whole study area'})
]);

// Built-up mask: ESA WorldCover 2021, class 50 = built-up.
var BUILT = ee.ImageCollection('ESA/WorldCover/v200').first()
  .select('Map').eq(50).clip(AOI);


// =====================================================================
// 3. SENTINEL-1 PREPARATION (per orbit track)
// =====================================================================

function rawS1(orbit) {
  return ee.ImageCollection('COPERNICUS/S1_GRD_FLOAT')
    .filterBounds(AOI)
    .filter(ee.Filter.eq('instrumentMode', 'IW'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'))
    .filter(ee.Filter.eq('relativeOrbitNumber_start', orbit));
}

// Refined Lee speckle filter, as in pwtt.lee_filter (3x3 window, ENL = 5).
function leeFilter(image) {
  var bands = ['VV', 'VH'];
  var eta = ee.Image.constant(1.0 / Math.sqrt(5));
  var stats = image.select(bands).reduceNeighborhood({
    reducer: ee.Reducer.mean().combine({reducer2: ee.Reducer.variance(), sharedInputs: true}),
    kernel: ee.Kernel.square(1, 'pixels'),
    optimization: 'window'
  });
  var zBar = stats.select(['VV_mean', 'VH_mean']);
  var varz = stats.select(['VV_variance', 'VH_variance']);
  var varx = varz.subtract(zBar.pow(2).multiply(eta.pow(2)))
                 .divide(ee.Image(1).add(eta.pow(2)));
  var b = varx.divide(varz);
  b = b.where(b.lt(0), 0);
  var out = ee.Image(1).subtract(b).multiply(zBar.abs())
              .add(b.multiply(image.select(bands)))
              .rename(bands);
  return image.addBands(out, null, true);
}

function s1ForOrbit(orbit) {
  return rawS1(orbit)
    .map(leeFilter)
    .map(function (img) {
      return img.select(['VV', 'VH']).log()
                .copyProperties(img, ['system:time_start', 'platform_number']);
    });
}


// =====================================================================
// 4. PIXEL-WISE T-TEST
// =====================================================================

// Welch t-test for one orbit track: baseline year vs. siege window.
// baseStart / warStart are optional (used by the placebo test in section 10).
// postAOnly: use only Sentinel-1A images after warStart (placebo test, so
// 2021 has the same 12-day revisit as 2022, after Sentinel-1B failed).
function orbitTTest(orbit, postEnd, baseStart, warStart, postAOnly) {
  baseStart = baseStart || BASE_START;
  warStart  = warStart  || WAR_START;
  var s1 = s1ForOrbit(orbit);
  var pre  = s1.filterDate(baseStart, warStart);
  var post = s1.filterDate(warStart, postEnd);
  if (postAOnly) { post = post.filter(ee.Filter.eq('platform_number', 'A')); }

  var preMean  = pre.mean();
  var postMean = post.mean();
  var preSd    = pre.reduce(ee.Reducer.stdDev());
  var postSd   = post.reduce(ee.Reducer.stdDev());
  var preN     = pre.select('VV').count();
  var postN    = post.select('VV').count();

  var varPre  = preSd.pow(2).divide(preN);
  var varPost = postSd.pow(2).divide(postN);
  var sumVar  = varPre.add(varPost);

  // Welch–Satterthwaite degrees of freedom
  var df = sumVar.pow(2).divide(
    varPre.pow(2).divide(preN.subtract(1))
      .add(varPost.pow(2).divide(postN.subtract(1))));

  var t = postMean.subtract(preMean).divide(sumVar.sqrt()).abs()
                  .rename(['VV', 'VH']);

  var valid = preN.gte(3).and(postN.gte(2));
  return t.addBands(df.rename(['df_VV', 'df_VH'])).updateMask(valid);
}

// Combine tracks (Stouffer, weight = sqrt(df)), smooth, threshold.
function pwtt(postEnd, baseStart, warStart, postAOnly) {
  var weighted = ee.ImageCollection(ORBITS.map(function (orbit) {
    var r = orbitTTest(orbit, postEnd, baseStart, warStart, postAOnly);
    var df = r.select('df_VV').max(r.select('df_VH'));
    var w = df.sqrt();
    return r.select('VV').multiply(w).rename('wVV')
      .addBands(r.select('VH').multiply(w).rename('wVH'))
      .addBands(df.rename('wsq'));
  }));

  var denom = weighted.select('wsq').sum().sqrt();
  var zVV = weighted.select('wVV').sum().divide(denom);
  var zVH = weighted.select('wVH').sum().divide(denom);
  var maxChange = zVV.max(zVH).rename('max_change');
  var rawMask = maxChange.mask();

  // Mask to built-up before smoothing (package default), then smooth.
  var tSmooth = maxChange.updateMask(BUILT).updateMask(rawMask)
    .focalMedian(10, 'gaussian', 'meters').clip(AOI);

  var T = tSmooth.multiply(0.25);
  [50, 100, 150].forEach(function (radius) {
    T = T.add(tSmooth.convolve(ee.Kernel.circle(radius, 'meters', true)).multiply(0.25));
  });
  T = T.updateMask(rawMask).rename('T_statistic');

  var damage = T.gt(THRESHOLD).rename('damage');
  return T.addBands(damage);
}


// =====================================================================
// 5. IMAGE COUNTS (sanity check against the proposal table)
// =====================================================================

ORBITS.forEach(function (orbit) {
  var counts = {baseline: rawS1(orbit).filterDate(BASE_START, WAR_START).size()};
  MAP_WINDOWS.forEach(function (w) {
    counts[w.name] = rawS1(orbit).filterDate(WAR_START, w.end).size();
  });
  print('Images, track ' + orbit, ee.Dictionary(counts));
});


// =====================================================================
// 6. MONTHLY MAPS
// =====================================================================

Map.centerObject(AOI, 12);
Map.setOptions('SATELLITE');

var results = {};
MAP_WINDOWS.forEach(function (w, i) {
  var img = pwtt(w.end);
  results[w.name] = img;
  var flagged = img.select('damage').selfMask().updateMask(BUILT);
  Map.addLayer(flagged, {palette: ['FF0000']},
               'Radar-detected damage, 24 Feb – ' + w.label, i === MAP_WINDOWS.length - 1);
});

Map.addLayer(results.to_20May.select('T_statistic').updateMask(BUILT),
             {min: 3, max: 5, palette: ['yellow', 'red', 'purple']},
             'T statistic, 24 Feb – 20 May', false);
Map.addLayer(ee.Image().paint(ZONES, 0, 3), {palette: ['00FFFF']}, 'Study zones');


// =====================================================================
// 7. SHARE OF BUILT-UP AREA FLAGGED, BY ZONE AND MONTH
// =====================================================================

var stack = ee.Image.cat(MAP_WINDOWS.map(function (w) {
  return results[w.name].select('damage').updateMask(BUILT).rename(w.name);
}));

var zoneStats = stack.reduceRegions({
  collection: ZONES,
  reducer: ee.Reducer.mean(),
  scale: 10,
  tileScale: 4
}).map(function (f) {
  var out = f;
  MAP_WINDOWS.forEach(function (w) {
    out = out.set(w.name, ee.Number(f.get(w.name)).multiply(100));
  });
  return out;
});

print('Percent of built-up area flagged (valid pixels only)',
      zoneStats.select(['zone'].concat(MAP_WINDOWS.map(function (w) { return w.name; }))));

var xProps = {};
MAP_WINDOWS.forEach(function (w) { xProps[w.name] = w.label; });

print(ui.Chart.feature.byProperty({
  features: zoneStats,
  xProperties: xProps,
  seriesProperty: 'zone'
}).setChartType('LineChart').setOptions({
  title: 'Share of built-up area with radar-detected damage, cumulative from 24 Feb 2022',
  vAxis: {title: '% of built-up area flagged (T > ' + THRESHOLD + ')', viewWindow: {min: 0}},
  hAxis: {title: 'Window ending'},
  pointSize: 6
}));


// =====================================================================
// 8. VALIDATION AGAINST UNOSAT (date-matched)
// =====================================================================

function countWhere(fc, filter) { return fc.filter(filter).size(); }

VALIDATION.forEach(function (v) {
  var labels = ee.FeatureCollection(v.points);
  var extent = ee.FeatureCollection(v.aoi);

  print('--- ' + v.name + ' (UNOSAT imagery: ' + v.imagery + ') ---');
  print('UNOSAT classes (' + v.field + ')', labels.aggregate_histogram(v.field));
  print('Radar images per track in this window', ee.Dictionary(
    ORBITS.reduce(function (d, o) {
      d[String(o)] = rawS1(o).filterDate(WAR_START, v.windowEnd).size();
      return d;
    }, {})));

  // Keep only clearly damaged / clearly undamaged buildings, label them,
  // and turn each point into a small circle around the building.
  var dam = labels.filter(ee.Filter.inList(v.field, DAMAGED_CLASSES))
                  .map(function (f) { return f.set('unosat', 'damaged'); });
  var und = labels.filter(ee.Filter.inList(v.field, UNDAMAGED_CLASSES))
                  .map(function (f) { return f.set('unosat', 'undamaged'); });
  var buildings = dam.merge(und).map(function (f) {
    return f.buffer(BUFFER_M).select([v.field, 'unosat', 'Neighborho']);
  });

  // Radar result for the window that ends on the UNOSAT imagery date.
  var T = pwtt(v.windowEnd).select('T_statistic');
  var scored = T.reduceRegions({
    collection: buildings,
    reducer: ee.Reducer.mean().setOutputs(['T_mean']),
    scale: 10,
    tileScale: 4
  });

  // Rule: a building is flagged if the mean T within BUFFER_M m > THRESHOLD.
  var hasT    = ee.Filter.notNull(['T_mean']);
  var flagged = ee.Filter.gt('T_mean', THRESHOLD);
  var isDam   = ee.Filter.eq('unosat', 'damaged');
  var isUnd   = ee.Filter.eq('unosat', 'undamaged');

  var damN    = countWhere(scored, ee.Filter.and(isDam, hasT));
  var damFlag = countWhere(scored, ee.Filter.and(isDam, flagged));
  var undN    = countWhere(scored, ee.Filter.and(isUnd, hasT));
  var undFlag = countWhere(scored, ee.Filter.and(isUnd, flagged));

  print(v.name + ': detections and false alarms', ee.Dictionary({
    'radar window': '24 Feb 2022 to ' + v.windowEnd + ' (exclusive)',
    'UNOSAT-damaged buildings with radar data': damN,
    'of those, flagged (detections)': damFlag,
    'detection rate %': ee.Number(damFlag).divide(damN).multiply(100),
    'UNOSAT-undamaged buildings with radar data': undN,
    'of those, flagged (false alarms)': undFlag,
    'false alarm rate % (not measurable if 0 undamaged)':
      ee.Algorithms.If(ee.Number(undN).gt(0),
        ee.Number(undFlag).divide(undN).multiply(100), 'n/a'),
    'buildings with no radar data (outside built-up mask)':
      countWhere(scored, hasT.not())
  }));

  Map.addLayer(ee.Image().paint(extent, 0, 2), {palette: ['FFFFFF']},
               'UNOSAT extent: ' + v.name, false);

  Export.table.toDrive({
    collection: scored,
    description: 'validation_' + v.name,
    folder: 'Mariupol_PWTT',
    fileFormat: 'GeoJSON'
  });
});


// =====================================================================
// 9. EXPORTS (start them in the Tasks tab)
// =====================================================================

MAP_WINDOWS.forEach(function (w) {
  Export.image.toDrive({
    image: results[w.name].updateMask(BUILT).toFloat(),
    description: 'pwtt_' + w.name,
    folder: 'Mariupol_PWTT',
    region: AOI,
    scale: 10,
    crs: 'EPSG:32637',   // UTM zone 37N
    maxPixels: 1e9
  });
});

Export.table.toDrive({
  collection: zoneStats,
  description: 'zone_percent_flagged',
  folder: 'Mariupol_PWTT',
  fileFormat: 'CSV',
  selectors: ['zone'].concat(MAP_WINDOWS.map(function (w) { return w.name; }))
});


// =====================================================================
// 10. PLACEBO TEST: the same method one year earlier, with no war
// =====================================================================
// Baseline 24 Feb 2020 - 23 Feb 2021, "siege" windows in spring 2021.
// No building in Mariupol was war-damaged in 2021, so every flag here is
// a false alarm caused by season, moisture, snow or other ordinary change.
// Same threshold, same buildings, same zones. Only Sentinel-1A images are
// used in the 2021 windows, so they hold as many images as the 2022 windows.
ORBITS.forEach(function (o) {
  print('Placebo 2021 images (S1A only) to 12 May, track ' + o,
        rawS1(o).filterDate('2021-02-24', '2021-05-13')
                .filter(ee.Filter.eq('platform_number', 'A')).size());
});

var PLACEBO_BASE  = '2020-02-24';
var PLACEBO_START = '2021-02-24';
var PLACEBO_WINDOWS = [
  {name: 'p_to_14Mar', end: '2021-03-15'},
  {name: 'p_to_31Mar', end: '2021-04-01'},
  {name: 'p_to_30Apr', end: '2021-05-01'},
  {name: 'p_to_12May', end: '2021-05-13'},
  {name: 'p_to_20May', end: '2021-05-21'}
];

// Share of built-up area flagged, by zone.
var placeboStack = ee.Image.cat(PLACEBO_WINDOWS.map(function (w) {
  return pwtt(w.end, PLACEBO_BASE, PLACEBO_START, true).select('damage')
           .updateMask(BUILT).rename(w.name);
}));
var placeboZones = placeboStack.reduceRegions({
  collection: ZONES, reducer: ee.Reducer.mean(), scale: 10, tileScale: 4
});
Export.table.toDrive({
  collection: placeboZones,
  description: 'placeboA_zone_flagged',
  folder: 'Mariupol_PWTT',
  fileFormat: 'CSV',
  selectors: ['zone'].concat(PLACEBO_WINDOWS.map(function (w) { return w.name; }))
});

// Mean T at every UNOSAT building, for each placebo window.
var placeboT = ee.Image.cat(PLACEBO_WINDOWS.map(function (w) {
  return pwtt(w.end, PLACEBO_BASE, PLACEBO_START, true).select('T_statistic').rename(w.name);
}));
var placeboBuildings = placeboT.reduceRegions({
  collection: ee.FeatureCollection(LIVO_POINTS).map(function (f) {
    return f.buffer(BUFFER_M).select(['Neighborho', 'd_Main_Dam', 'd_Main_D_1']);
  }),
  reducer: ee.Reducer.mean(), scale: 10, tileScale: 4
});
Export.table.toDrive({
  collection: placeboBuildings,
  description: 'placeboA_buildings',
  folder: 'Mariupol_PWTT',
  fileFormat: 'CSV',
  selectors: ['Neighborho', 'd_Main_Dam', 'd_Main_D_1']
               .concat(PLACEBO_WINDOWS.map(function (w) { return w.name; }))
});

// Placebo map for the same end-of-siege window in 2021 (for the 2021 vs 2022 map).
Export.image.toDrive({
  image: pwtt('2021-05-21', PLACEBO_BASE, PLACEBO_START, true).updateMask(BUILT).toFloat(),
  description: 'placeboA_pwtt_to_20May2021',
  folder: 'Mariupol_PWTT',
  region: AOI,
  scale: 10,
  crs: 'EPSG:32637',
  maxPixels: 1e9
});