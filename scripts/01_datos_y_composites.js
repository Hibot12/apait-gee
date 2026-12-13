/*******************************************************************************
 * APAIT · Grupo G · Laguna de Aculeo (desecación de 2018) · Script 01
 * DATOS, COMPOSITES Y FIRMAS ESPECTRALES (T1 + T3)
 *
 * Qué genera: tabla de nº de imágenes por año/sensor (justificación de datos,
 * rúbrica 15%), composites RGB/SWIR de referencia (2016 con agua, 2019 seca,
 * 2024 recuperada) y firmas espectrales medias de agua / lecho seco /
 * vegetación para defender la elección de bandas e índice.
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

// ===== 2. CUÁNTAS IMÁGENES HAY (justificación de datos) ======================
var anios = ee.List.sequence(2014, 2024);
var tabla = ee.FeatureCollection(anios.map(function (a) {
  a = ee.Number(a);
  var ini = ee.Date.fromYMD(a, 1, 1), fin = ini.advance(1, 'year');
  return ee.Feature(null, {
    anio: a,
    landsat8: coleccionL8(ini, fin).size(),
    sentinel2_l1c: ee.ImageCollection('COPERNICUS/S2_HARMONIZED')
      .filterBounds(aoi).filterDate(ini, fin).size(),
    sentinel2_l2a: ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
      .filterBounds(aoi).filterDate(ini, fin).size()
  });
}));
print('1. Nº de imágenes por año y sensor:', tabla);
Export.table.toDrive({collection: tabla, description: 'imagenes_por_anio',
  folder: 'APAIT-GEE', fileFormat: 'CSV',
  selectors: ['anio', 'landsat8', 'sentinel2_l1c', 'sentinel2_l2a']});

// ===== 3. COMPOSITES DE REFERENCIA ==========================================
var visRGB = {bands: ['ROJO', 'VERDE', 'AZUL'], min: 0, max: 0.3};
var visSWIR = {bands: ['SWIR2', 'NIR', 'ROJO'], min: 0, max: 0.4};
[['2014-01-01', '2015-12-31', '2014-2015 Landsat 8 (referencia, antes del colapso)'],
 ['2016-01-01', '2016-12-31', '2016 (ya reducida)'],
 ['2019-01-01', '2019-12-31', '2019 (seca)'],
 ['2024-01-01', '2024-12-31', '2024 (recuperada)']].forEach(function (p) {
  var c = composite(p[0], p[1]);
  print('2. Imágenes en el composite ' + p[2] + ':', c.get('n_imagenes'));
  Map.addLayer(c, visRGB, '2a. RGB ' + p[2], false);
  Map.addLayer(c, visSWIR, '2b. SWIR ' + p[2] + ' (agua en negro)');
});

// ===== 4. FIRMAS ESPECTRALES (T1) ===========================================
// Muestras automáticas por índice en 2016/2019; sustituibles por polígonos
// dibujados. Sirven para mostrar que el agua cae en SWIR1 y el lecho seco no.
var c2016 = indices(composite('2016-01-01', '2016-12-31'));
var c2019 = indices(composite('2019-01-01', '2019-12-31'));
function firma(img, mascara, nombre) {
  var media = img.select(NOMBRES).updateMask(mascara).reduceRegion({
    reducer: ee.Reducer.mean(), geometry: aoi, scale: ESCALA,
    maxPixels: 1e10, tileScale: 4});
  print('3. Firma espectral media · ' + nombre + ':', media);
  return media;
}
firma(c2016, c2016.select('MNDWI').gt(0.3), 'agua (2016)');
firma(c2019, c2019.select('MNDWI').lt(-0.2).and(c2019.select('NDVI').lt(0.2)),
  'lecho seco (2019)');
firma(c2019, c2019.select('NDVI').gt(0.5), 'vegetación (2019)');

// ===== 5. EXPORTACIONES (carpeta Drive APAIT-GEE) ===========================
// Imagenes visualizadas a RGB byte: se abren en cualquier visor (GEE no
// exporta PNG por tarea; el .tif resultante es una imagen normal de 3 bandas).
[['2014-01-01', '2015-12-31', 'composite_2014_2015_landsat8'],
 ['2016-01-01', '2016-12-31', 'composite_2016'],
 ['2019-01-01', '2019-12-31', 'composite_2019'],
 ['2024-01-01', '2024-12-31', 'composite_2024']].forEach(function (p) {
  Export.image.toDrive({image: composite(p[0], p[1]).visualize({bands: ['ROJO', 'VERDE', 'AZUL'], min: 0, max: 0.3}),
    description: p[2], folder: 'APAIT-GEE', region: aoi, scale: ESCALA,
    crs: 'EPSG:32719', maxPixels: 1e10});
});
