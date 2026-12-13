/*******************************************************************************
 * APAIT · Grupo G · Laguna de Aculeo (desecación de 2018) · Script 02
 * SERIE TEMPORAL DE SUPERFICIE DE AGUA (T2 + T6)
 *
 * Qué genera: la cifra central del proyecto. Serie mensual de hectáreas de
 * agua 2014-2024 (MNDWI > umbral, solo meses con >=90 % de píxeles válidos),
 * serie por imagen en la ventana crítica ene-jun 2018 para fechar el cero,
 * y superficie recuperada en 2023-2024 frente al máximo histórico.
 * Incluye banda de incertidumbre por sensibilidad del umbral (+-0,05).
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

// ===== 2. SERIE MENSUAL 2014-2024 ===========================================
// Una sola reduceRegion por mes (4 bandas a la vez) y serie como colección:
// imprimir 132 features con reducciones sueltas da "Too many concurrent
// aggregations" en el Code Editor; la tabla completa sale por Export.
function mes(anio, m) {
  var ini = ee.Date.fromYMD(anio, m, 1), fin = ini.advance(1, 'month');
  var c = indices(composite(ini, fin));
  var bandas = ee.Image.cat([
    c.select('MNDWI').gt(UMBRAL_MNDWI).updateMask(zona).rename('ha_agua'),
    c.select('MNDWI').gt(UMBRAL_MNDWI - 0.05).updateMask(zona).rename('ha_umbral_menos'),
    c.select('MNDWI').gt(UMBRAL_MNDWI + 0.05).updateMask(zona).rename('ha_umbral_mas'),
    c.select('VERDE').mask().rename('valido')]).multiply(HA);
  var r = bandas.reduceRegion({reducer: ee.Reducer.sum(), geometry: aoi,
    scale: ESCALA, maxPixels: 1e10, tileScale: 4});
  var areaAoi = ee.Number(aoi.area(1)).divide(1e4);
  return ee.Feature(null, {
    'system:time_start': ini.millis(), fecha: ini.format('YYYY-MM'),
    anio: anio,
    sensor: ee.Algorithms.If(ee.Number(anio).lt(2016), 'Landsat 8', 'Sentinel-2'),
    n_imagenes: c.get('n_imagenes'),
    fraccion_valida: ee.Number(r.get('valido')).divide(areaAoi),
    ha_agua: r.get('ha_agua'), ha_umbral_menos: r.get('ha_umbral_menos'),
    ha_umbral_mas: r.get('ha_umbral_mas')});
}
var meses = ee.FeatureCollection(ee.List.sequence(2014, 2024).map(function (a) {
  return ee.List.sequence(1, 12).map(function (m) { return mes(a, m); });
}).flatten());
var serie = meses.filter(ee.Filter.gte('fraccion_valida', FRACCION_VALIDA_MIN))
  .filter(ee.Filter.gt('n_imagenes', 0));
Export.table.toDrive({collection: serie, description: 'serie_mensual_aculeo',
  folder: 'APAIT-GEE', fileFormat: 'CSV',
  selectors: ['fecha', 'sensor', 'n_imagenes', 'fraccion_valida',
              'ha_agua', 'ha_umbral_menos', 'ha_umbral_mas']});
// Resumen anual en consola desde composites anuales (11 reducciones, como el
// NDVI del script 06). Evaluar los 132 meses en interactivo da "Too many
// concurrent aggregations": la serie mensual completa sale por Export (batch).
var anual = ee.FeatureCollection(ee.List.sequence(2014, 2024).map(function (a) {
  var c = composite(ee.Date.fromYMD(a, 1, 1), ee.Date.fromYMD(a, 12, 31));
  return ee.Feature(null, {anio: a, n_imagenes: c.get('n_imagenes'),
    ha_agua: superficieAgua(c, UMBRAL_MNDWI)});
}));
print('1. Superficie anual (composite anual, ha):', anual);
Export.table.toDrive({collection: anual, description: 'serie_anual_aculeo',
  folder: 'APAIT-GEE', fileFormat: 'CSV',
  selectors: ['anio', 'n_imagenes', 'ha_agua']});
print(ui.Chart.feature.byFeature({features: anual, xProperty: 'anio',
  yProperties: ['ha_agua']}).setChartType('LineChart').setOptions({
  title: 'Superficie de agua anual en la Laguna de Aculeo (ha)',
  vAxis: {title: 'ha'}, pointSize: 4, legend: {position: 'none'}}));

// ===== 3. VENTANA CRÍTICA 2018: FECHA DEL CERO ==============================
// Por imagen individual (no composite mensual): primera fecha con superficie
// ~0 que se mantiene en las dos imágenes válidas siguientes (cero sostenido,
// para no confundir una imagen mala con la desecación).
var escenas2018 = coleccionS2('2018-01-01', '2018-07-01');
var porImagen = ee.FeatureCollection(escenas2018.map(function (img) {
  img = img.clip(aoi);
  return ee.Feature(null, {
    'system:time_start': img.get('system:time_start'),
    fecha: ee.Date(img.get('system:time_start')).format('YYYY-MM-dd'),
    fraccion_valida: fraccionValida(img),
    ha_agua: superficieAgua(img, UMBRAL_MNDWI)
  });
})).filter(ee.Filter.gte('fraccion_valida', FRACCION_VALIDA_MIN))
  .sort('system:time_start');
print('2. Superficie por imagen, ene-jun 2018:', porImagen);
print(ui.Chart.feature.byFeature({
  features: porImagen, xProperty: 'system:time_start', yProperties: ['ha_agua']
}).setChartType('ScatterChart').setOptions({
  title: 'Desecación 2018: hectáreas por imagen Sentinel-2 L1C',
  vAxis: {title: 'ha'}, pointSize: 4, legend: {position: 'none'}, colors: ['0000ff']}));
Export.table.toDrive({collection: porImagen, description: 'serie_2018_por_imagen',
  folder: 'APAIT-GEE', fileFormat: 'CSV',
  selectors: ['fecha', 'fraccion_valida', 'ha_agua']});

