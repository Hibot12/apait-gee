/*******************************************************************************
 * APAIT · Grupo G · Laguna de Aculeo (desecación de 2018) · Script 04
 * RANDOM FOREST vs UMBRAL (T5)
 *
 * Qué genera: el segundo método que pide la rúbrica. Clasificación supervisada
 * Random Forest (agua / lecho seco / vegetación) sobre el composite 2024,
 * comparada con la máscara MNDWI: superficies, mapa de acuerdo e importancia
 * de variables. Entrenamiento con polígonos dibujados si existen
 * (entrenaAgua/entrenaLecho/entrenaVegetacion); si no, pseudo-entrenamiento
 * por índices, que NO sirve como validación (eso es el script 05).
 ******************************************************************************/

// ===== 0. ZONA DE ESTUDIO Y PARÁMETROS ======================================
// Laguna de Aculeo (Paine, Región Metropolitana, Chile). Rectángulo que
// engloba el polígono oficial del humedal (Res. Exenta 9.325 MMA, 2025:
// vértices UTM WGS84 19S, Este 320.167-326.120, Norte 6.249.016-6.255.302,
// es decir lon -70,944 a -70,880 y lat -33,885 a -33,827) con margen.
var aoi = ee.Geometry.Polygon([[
  [-70.960, -33.810], [-70.870, -33.810], [-70.870, -33.890],
  [-70.960, -33.890], [-70.960, -33.810]
]]);

var ESCALA = 30; // m, homogeneo Landsat/Sentinel-2 (enunciado: periodos largos a 30 m con tileScale)
var UMBRAL_MNDWI = 0;         // punto de partida; se justifica con Otsu en el script 03
var FRACCION_VALIDA_MIN = 0.95; // enunciado: solo fechas con >95 % de zona válida

Map.centerObject(aoi, 12);
Map.addLayer(ee.Image().paint(aoi, 0, 2), {palette: ['yellow']}, '0. AOI Laguna de Aculeo');

// ===== 1. DATOS Y PREPROCESADO (T3) =========================================
// Sentinel-2 L2A (COPERNICUS/S2_SR_HARMONIZED) solo es completo en Chile desde
// finales de 2018; antes se usa L1C (COPERNICUS/S2_HARMONIZED). Landsat 8
// Collection 2 L2 alarga la serie a 2014-2015. Bandas armonizadas a nombres
// comunes: AZUL, VERDE, ROJO, NIR, SWIR1, SWIR2 (reflectancia 0-1).
var CS = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
var BANDAS_S2 = ['B2', 'B3', 'B4', 'B8', 'B11', 'B12'];
var NOMBRES = ['AZUL', 'VERDE', 'ROJO', 'NIR', 'SWIR1', 'SWIR2'];

function mascaraS2(img) {
  return img.select(BANDAS_S2, NOMBRES).divide(10000)
    .updateMask(img.select('cs_cdf').gte(0.60))  // fuera nubes y sombras
    .set('system:time_start', img.get('system:time_start'))
    .set('sensor', 'Sentinel-2');
}
function coleccionS2(inicio, fin) {
  // L1C antes de 2019, L2A desde 2019 (corte documentado en el enunciado).
  var l1c = ee.ImageCollection('COPERNICUS/S2_HARMONIZED')
    .filterBounds(aoi).filterDate(inicio, fin)
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 70))
    .linkCollection(CS, ['cs_cdf']).map(mascaraS2);
  var l2a = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(aoi).filterDate(inicio, fin)
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 70))
    .linkCollection(CS, ['cs_cdf']).map(mascaraS2);
  return ee.ImageCollection(ee.Algorithms.If(
    ee.Date(inicio).get('year').lt(2019), l1c, l2a));
}
function mascaraL8(img) {
  var qa = img.select('QA_PIXEL');
  var mascara = qa.bitwiseAnd(1 << 1).eq(0)   // nube dilatada
    .and(qa.bitwiseAnd(1 << 3).eq(0))          // nube
    .and(qa.bitwiseAnd(1 << 4).eq(0));         // sombra de nube
  return img.select(['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B6', 'SR_B7'], NOMBRES)
    .multiply(0.0000275).add(-0.2)             // escala Collection 2 L2
    .updateMask(mascara)
    .set('system:time_start', img.get('system:time_start'))
    .set('sensor', 'Landsat 8');
}
function coleccionL8(inicio, fin) {
  return ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
    .filterBounds(aoi).filterDate(inicio, fin).map(mascaraL8);
}
// Colección única según la época: Landsat 8 (2014-2015), Sentinel-2 (2016-).
function coleccion(inicio, fin) {
  return ee.ImageCollection(ee.Algorithms.If(
    ee.Date(inicio).get('year').lt(2016),
    coleccionL8(inicio, fin), coleccionS2(inicio, fin)));
}
function composite(inicio, fin) {
  var col = coleccion(inicio, fin);
  // Mes sin imágenes: imagen vacía con bandas (si no, normalizedDifference
  // falla con "Available band names: []" y rompe toda la serie).
  var vacia = ee.Image.constant([0, 0, 0, 0, 0, 0]).rename(NOMBRES)
    .updateMask(ee.Image(0));
  return ee.Image(ee.Algorithms.If(col.size().gt(0), col.median(), vacia)).clip(aoi)
    .set('n_imagenes', col.size())
    .set('inicio', inicio).set('fin', fin);
}
// Índices (T2): MNDWI principal, NDWI de contraste, NDVI para el lecho seco.
function indices(img) {
  return img
    .addBands(img.normalizedDifference(['VERDE', 'SWIR1']).rename('MNDWI'))
    .addBands(img.normalizedDifference(['VERDE', 'NIR']).rename('NDWI'))
    .addBands(img.normalizedDifference(['NIR', 'ROJO']).rename('NDVI'));
}
var HA = ee.Image.pixelArea().divide(1e4);
// Zona de análisis: polígono oficial MMA (abajo), no la extensión JRC.
// El AOI (21 km2) contiene la laguna (~12 km2) con margen; sin esta máscara se
// contarían balsas y regadíos del entorno como si fueran laguna.
// Zona oficial de medicion: vertices referenciales del humedal urbano
// Estero Pintue - Santa Marta - Laguna Aculeo, Resolucion Exenta 9.325 del
// Ministerio del Medio Ambiente de Chile (18-12-2025, Diario Oficial
// 26-12-2025), UTM WGS84 Huso 19 Sur convertidos a lon/lat. Superficie
// oficial del humedal: 1107,52 ha.
var zonaOficial = ee.Geometry.Polygon([[
  [-70.883743,-33.884837],
  [-70.881899,-33.8806],
  [-70.881021,-33.875582],
  [-70.88331,-33.871994],
  [-70.880566,-33.867636],
  [-70.8821,-33.861192],
  [-70.87962,-33.85756],
  [-70.886303,-33.854238],
  [-70.891518,-33.859406],
  [-70.89637,-33.862281],
  [-70.902653,-33.862427],
  [-70.908307,-33.85958],
  [-70.916023,-33.858063],
  [-70.923897,-33.857309],
  [-70.920864,-33.85026],
  [-70.928005,-33.854964],
  [-70.934176,-33.853523],
  [-70.93292,-33.849116],
  [-70.931504,-33.846676],
  [-70.939691,-33.849803],
  [-70.943292,-33.848024],
  [-70.943162,-33.843707],
  [-70.943498,-33.837065],
  [-70.939546,-33.830021],
  [-70.93538,-33.827355],
  [-70.930968,-33.826693],
  [-70.925676,-33.830149],
  [-70.922385,-33.83662],
  [-70.916871,-33.835516],
  [-70.914208,-33.832906],
  [-70.908842,-33.836966],
  [-70.90884,-33.843179],
  [-70.903955,-33.839765],
  [-70.899088,-33.843014],
  [-70.892093,-33.848252],
  [-70.887605,-33.850575],
  [-70.883743,-33.884837]
]]);
var zona = ee.Image.constant(1).clip(zonaOficial).rename('zona');
function superficieAgua(img, umbral) {
  var agua = indices(img).select('MNDWI').gt(umbral).updateMask(zona).rename('ha');
  return agua.multiply(HA).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: aoi, scale: ESCALA,
    maxPixels: 1e10, tileScale: 4
  }).get('ha');
}
function fraccionValida(img) {
  var valido = img.select('VERDE').mask().rename('ha');
  var areaAoi = ee.Number(aoi.area(1)).divide(1e4);
  return ee.Number(valido.multiply(HA).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: aoi, scale: ESCALA,
    maxPixels: 1e10, tileScale: 4
  }).get('ha')).divide(areaAoi);
}

// ===== 2. IMAGEN Y PREDICTORES ==============================================
var img = indices(composite('2024-01-01', '2024-12-31'));
var predictores = img.select(NOMBRES.concat(['MNDWI', 'NDWI', 'NDVI']));
Map.addLayer(img, {bands: ['SWIR2', 'NIR', 'ROJO'], min: 0, max: 0.4},
  '1. Composite 2024 SWIR (Sentinel-2 L2A)');

// Poligonos de entrenamiento fotointerpretados sobre el composite 2024.
var entrenaAgua = ee.FeatureCollection([ee.Feature(ee.Geometry.Rectangle([-70.925, -33.855, -70.905, -33.845]))]);
var entrenaLecho = ee.FeatureCollection([ee.Feature(ee.Geometry.Rectangle([-70.935, -33.835, -70.925, -33.830]))]);
var entrenaVegetacion = ee.FeatureCollection([ee.Feature(ee.Geometry.Rectangle([-70.905, -33.870, -70.895, -33.862]))]);

// ===== 3. ENTRENAMIENTO =====================================================
var entrenamiento;
if (typeof entrenaAgua !== 'undefined') {
  entrenamiento = ee.FeatureCollection(entrenaAgua).map(function (f) { return f.set('clase', 0); })
    .merge(ee.FeatureCollection(entrenaLecho).map(function (f) { return f.set('clase', 1); }))
    .merge(ee.FeatureCollection(entrenaVegetacion).map(function (f) { return f.set('clase', 2); }));
  print('1. Entrenamiento con polígonos DIBUJADOS.');
} else {
  var claseAuto = ee.Image(1)
    .where(img.select('MNDWI').gt(0.3), 0)                       // agua segura
    .where(img.select('NDVI').gt(0.5), 2)                       // vegetación densa
    .rename('clase').toInt().clip(aoi);
  entrenamiento = claseAuto.stratifiedSample({
    numPoints: 100, classBand: 'clase', region: aoi, scale: ESCALA,
    seed: 3, geometries: true, tileScale: 4});
  print('1. AVISO: pseudo-entrenamiento automático (solo demo).');
}
var datos = predictores.sampleRegions({
  collection: entrenamiento, properties: ['clase'], scale: ESCALA, tileScale: 4
}).randomColumn('azar', 7);
var train = datos.filter(ee.Filter.lt('azar', 0.7));
var test = datos.filter(ee.Filter.gte('azar', 0.7));
print('1. Puntos entrenamiento / prueba:', train.size(), test.size());

// ===== 4. RANDOM FOREST =====================================================
var rf = ee.Classifier.smileRandomForest(200).train({
  features: train, classProperty: 'clase',
  inputProperties: predictores.bandNames()});
var clasificado = predictores.classify(rf).clip(aoi);
Map.addLayer(clasificado, {min: 0, max: 2, palette: ['0000ff', 'd2b48c', '228b22']},
  '2. Random Forest 2024 (azul agua · arena lecho seco · verde vegetación)');
var matriz = test.classify(rf).errorMatrix('clase', 'classification');
print('2. Matriz RF (prueba):', matriz);
print('2. Exactitud RF (prueba):', matriz.accuracy());
print('2. Importancia de variables:', ee.Dictionary(rf.explain()).get('importance'));

// ===== 5. COMPARACIÓN CON EL UMBRAL MNDWI ===================================
var aguaRF = clasificado.eq(0).updateMask(zona).rename('ha');
var aguaUmbral = img.select('MNDWI').gt(UMBRAL_MNDWI).updateMask(zona).rename('ha');
function haDe(m) {
  return m.multiply(HA).reduceRegion({reducer: ee.Reducer.sum(),
    geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4}).get('ha');
}
print('3. ha agua RF:', haDe(aguaRF), '· ha agua MNDWI:', haDe(aguaUmbral));
Map.addLayer(aguaUmbral.multiply(2).add(aguaRF).selfMask(),
  {min: 1, max: 3, palette: ['ff00ff', '0000ff', '800080']},
  '3. Acuerdo (magenta solo RF · azul solo MNDWI · morado ambos)');

// ===== 6. EXPORTACIONES (carpeta Drive APAIT-GEE) ===========================
Export.image.toDrive({image: clasificado.visualize({min: 0, max: 2, palette: ['0000FF', 'D2B48C', '00B400']}),
  description: 'random_forest_2024', folder: 'APAIT-GEE', region: aoi,
  scale: ESCALA, crs: 'EPSG:32719', maxPixels: 1e10});
Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(null, {
  ha_rf: haDe(aguaRF), ha_mndwi: haDe(aguaUmbral),
  exactitud_prueba: matriz.accuracy()})]),
  description: 'random_forest_resumen', folder: 'APAIT-GEE', fileFormat: 'CSV'});
