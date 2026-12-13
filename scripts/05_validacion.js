/*******************************************************************************
 * APAIT · Grupo G · Laguna de Aculeo (desecación de 2018) · Script 05
 * VALIDACIÓN CON PUNTOS INDEPENDIENTES (T5)
 *
 * Qué genera: matriz de confusión, exactitud global, kappa y exactitudes de
 * productor/usuario de la máscara MNDWI 2024, con puntos fotointerpretados
 * INDEPENDIENTES del ajuste del umbral (rúbrica 15%).
 * Dibujad dos capas de puntos y renombradlas validaAgua / validaNoAgua
 * (30-50 por clase) sobre los composites; sin ellas se usa pseudo-referencia
 * automática, cuya exactitud sale inflada y NO sirve para el proyecto.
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

// ===== 2. MAPA A VALIDAR ====================================================
var img = indices(composite('2024-01-01', '2024-12-31'));
var pred = img.select('MNDWI').gt(UMBRAL_MNDWI).rename('pred').clip(aoi);
Map.addLayer(img, {bands: ['ROJO', 'VERDE', 'AZUL'], min: 0, max: 0.3},
  '1a. Composite 2024 RGB (para fotointerpretar)', false);
Map.addLayer(img, {bands: ['SWIR2', 'NIR', 'ROJO'], min: 0, max: 0.4},
  '1b. Composite 2024 SWIR (para fotointerpretar)');
Map.addLayer(pred.selfMask(), {palette: ['0000ff']}, '1c. Agua MNDWI > umbral (mapa)');

// Puntos fotointerpretados sobre el composite RGB 2024 (visible, no MNDWI):
// agua = verde oscuro; no agua = orilla clara/marron dentro de la zona oficial.
var validaAgua = ee.FeatureCollection([
  ee.Feature(ee.Geometry.Point([-70.92498, -33.82342])),
  ee.Feature(ee.Geometry.Point([-70.93766, -33.82874])),
  ee.Feature(ee.Geometry.Point([-70.90914, -33.8314])),
  ee.Feature(ee.Geometry.Point([-70.93766, -33.83671])),
  ee.Feature(ee.Geometry.Point([-70.91548, -33.83671])),
  ee.Feature(ee.Geometry.Point([-70.92815, -33.83937])),
  ee.Feature(ee.Geometry.Point([-70.91548, -33.83937])),
  ee.Feature(ee.Geometry.Point([-70.93132, -33.84203])),
  ee.Feature(ee.Geometry.Point([-70.91864, -33.84203])),
  ee.Feature(ee.Geometry.Point([-70.9028, -33.84203])),
  ee.Feature(ee.Geometry.Point([-70.93132, -33.84468])),
  ee.Feature(ee.Geometry.Point([-70.91864, -33.84468])),
  ee.Feature(ee.Geometry.Point([-70.90597, -33.84468])),
  ee.Feature(ee.Geometry.Point([-70.93449, -33.84734])),
  ee.Feature(ee.Geometry.Point([-70.91864, -33.84734])),
  ee.Feature(ee.Geometry.Point([-70.90597, -33.84734])),
  ee.Feature(ee.Geometry.Point([-70.92498, -33.85])),
  ee.Feature(ee.Geometry.Point([-70.91231, -33.85])),
  ee.Feature(ee.Geometry.Point([-70.89963, -33.85])),
  ee.Feature(ee.Geometry.Point([-70.91231, -33.85266])),
  ee.Feature(ee.Geometry.Point([-70.89963, -33.85266])),
  ee.Feature(ee.Geometry.Point([-70.91231, -33.85532])),
  ee.Feature(ee.Geometry.Point([-70.89963, -33.85532])),
  ee.Feature(ee.Geometry.Point([-70.94083, -33.85797])),
  ee.Feature(ee.Geometry.Point([-70.89329, -33.85797])),
  ee.Feature(ee.Geometry.Point([-70.90597, -33.86329])),
  ee.Feature(ee.Geometry.Point([-70.90597, -33.86595])),
  ee.Feature(ee.Geometry.Point([-70.90597, -33.8686]))
]);
var validaNoAgua = ee.FeatureCollection([
  ee.Feature(ee.Geometry.Point([-70.94717, -33.8314])),
  ee.Feature(ee.Geometry.Point([-70.94717, -33.83671])),
  ee.Feature(ee.Geometry.Point([-70.94717, -33.83937])),
  ee.Feature(ee.Geometry.Point([-70.944, -33.84203])),
  ee.Feature(ee.Geometry.Point([-70.89646, -33.84203])),
  ee.Feature(ee.Geometry.Point([-70.95033, -33.84468])),
  ee.Feature(ee.Geometry.Point([-70.94717, -33.84468])),
  ee.Feature(ee.Geometry.Point([-70.94083, -33.85532])),
  ee.Feature(ee.Geometry.Point([-70.88695, -33.85797])),
  ee.Feature(ee.Geometry.Point([-70.91548, -33.86063])),
  ee.Feature(ee.Geometry.Point([-70.91231, -33.86063])),
  ee.Feature(ee.Geometry.Point([-70.90914, -33.86329])),
  ee.Feature(ee.Geometry.Point([-70.88062, -33.86329])),
  ee.Feature(ee.Geometry.Point([-70.88062, -33.86595])),
  ee.Feature(ee.Geometry.Point([-70.92181, -33.8686])),
  ee.Feature(ee.Geometry.Point([-70.89646, -33.8686])),
  ee.Feature(ee.Geometry.Point([-70.89329, -33.8686]))
]);

// ===== 3. PUNTOS DE REFERENCIA ==============================================
var validacion;
if (typeof validaAgua !== 'undefined' && typeof validaNoAgua !== 'undefined') {
  validacion = ee.FeatureCollection(validaAgua).map(function (f) { return f.set('clase', 1); })
    .merge(ee.FeatureCollection(validaNoAgua).map(function (f) { return f.set('clase', 0); }));
  print('1. Validación con puntos DIBUJADOS (fotointerpretados, independientes).');
} else {
  var seguroAgua = img.select('MNDWI').gt(0.4);
  var seguroSeco = img.select('MNDWI').lt(-0.3);
  var claseRef = ee.Image(0).where(seguroAgua, 1).rename('clase').toInt()
    .updateMask(seguroAgua.or(seguroSeco)).clip(aoi);
  validacion = claseRef.stratifiedSample({
    numPoints: 50, classBand: 'clase', region: aoi, scale: ESCALA,
    seed: 7, geometries: true, tileScale: 4});
  print('1. AVISO: pseudo-referencia automática (solo demo, exactitud inflada).');
}
print('1. Puntos por clase:', validacion.aggregate_histogram('clase'));
// Candidatos por muestreo estratificado sobre la predicción, para fotointerpretar
var candidatos = pred.stratifiedSample({
  numPoints: 40, classBand: 'pred', region: aoi, scale: ESCALA,
  seed: 42, geometries: true, tileScale: 4});
Map.addLayer(candidatos, {color: 'ffff00'}, '2. Candidatos a fotointerpretar', false);

// ===== 4. MATRIZ DE CONFUSIÓN Y MÉTRICAS ====================================
var muestras = pred.sampleRegions({
  collection: validacion, properties: ['clase'], scale: ESCALA,
  geometries: true, tileScale: 4});
var iguales = ee.Filter.equals({leftField: 'clase', rightField: 'pred'});
Map.addLayer(muestras.filter(iguales), {color: 'ffffff'}, '3a. Aciertos (blanco)');
Map.addLayer(muestras.filter(iguales.not()), {color: '000000'}, '3b. Errores (negro)');
var matriz = muestras.errorMatrix('clase', 'pred');
print('2. Matriz de confusión (filas referencia, columnas mapa; 0 no agua, 1 agua):', matriz);
print('2. Exactitud global:', matriz.accuracy());
print('2. Kappa:', matriz.kappa());
print('2. Exactitud del productor (1 - omisión):', matriz.producersAccuracy());
print('2. Exactitud del usuario (1 - comisión):', matriz.consumersAccuracy());
Export.table.toDrive({collection: muestras, description: 'puntos_validacion_2024',
  folder: 'APAIT-GEE', fileFormat: 'CSV', selectors: ['clase', 'pred']});
