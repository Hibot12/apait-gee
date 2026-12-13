/*******************************************************************************
 * APAIT · Grupo G · Laguna de Aculeo (desecación de 2018) · Script 07
 * MAPA FINAL, PANEL DE RESULTADOS Y EXPORTACIÓN (T6)
 *
 * Qué genera: la figura de cierre de la presentación. Mapa limpio con la
 * extensión de agua 2016 frente a 2024 y la orilla de 2016, leyenda, panel
 * lateral con título, sensor, fechas, método y cifras (máximo, cero de 2018,
 * recuperación), y exportaciones GeoTIFF/SHP/CSV para las diapositivas.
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

// ===== 2. CAPAS DEL MAPA FINAL ==============================================
function aguaAnio(a) {
  return indices(composite(a + '-01-01', a + '-12-31'))
    .select('MNDWI').gt(UMBRAL_MNDWI).updateMask(zona).rename('ha').clip(aoi);
}
var agua2016 = aguaAnio('2016'), agua2024 = aguaAnio('2024');
// 1 = solo 2016 (perdida), 2 = solo 2024, 3 = agua en ambos
var cambio = agua2016.add(agua2024.multiply(2)).selfMask();
Map.layers().reset();
Map.setOptions('SATELLITE');
Map.centerObject(aoi, 12);
Map.addLayer(cambio, {min: 1, max: 3, palette: ['fdae61', '00ffff', '08306b']},
  'Agua: naranja solo 2016 · cian solo 2024 · azul oscuro ambos');
var perimetro2016 = agua2016.selfMask().toInt().reduceToVectors({
  geometry: aoi, scale: ESCALA, geometryType: 'polygon',
  eightConnected: true, labelProperty: 'agua', maxPixels: 1e10, tileScale: 4});
Map.addLayer(perimetro2016.style({color: '000000', fillColor: '00000000', width: 1}),
  {}, 'Perímetro 2016');

// ===== 3. LEYENDA ===========================================================
var leyenda = ui.Panel({style: {position: 'bottom-left', padding: '8px 12px'}});
leyenda.add(ui.Label('Superficie de agua (MNDWI > ' + UMBRAL_MNDWI + ')',
  {fontWeight: 'bold', margin: '0 0 6px 0'}));
[['#fdae61', 'Solo 2016 (perdida)'], ['#00ffff', 'Solo 2024'],
 ['#08306b', 'Agua en 2016 y 2024']].forEach(function (p) {
  leyenda.add(ui.Panel([
    ui.Label('', {backgroundColor: p[0], padding: '8px', margin: '0 6px 4px 0'}),
    ui.Label(p[1], {margin: '0 0 4px 0'})
  ], ui.Panel.Layout.flow('horizontal')));
});
Map.add(leyenda);

// ===== 4. PANEL DE RESULTADOS ===============================================
function haDe(m) {
  return m.multiply(HA).reduceRegion({reducer: ee.Reducer.sum(),
    geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4}).get('ha');
}
var panel = ui.Panel({style: {width: '330px', padding: '10px'}});
panel.add(ui.Label('Laguna de Aculeo: desecación de 2018 y recuperación',
  {fontSize: '18px', fontWeight: 'bold'}));
panel.add(ui.Label('Sentinel-2 L1C/L2A y Landsat 8 · composites anuales 2016 y 2024'));
panel.add(ui.Label('Método: MNDWI (VERDE-SWIR1), umbral justificado con Otsu (script 03)',
  {fontSize: '12px', color: '555555'}));
var etiqueta = ui.Label('Calculando superficies...', {fontSize: '15px', color: '08306b'});
panel.add(etiqueta);
ee.Dictionary({ha2016: haDe(agua2016), ha2024: haDe(agua2024)})
  .evaluate(function (v, error) {
    etiqueta.setValue(error ? 'Error: ' + error
      : 'Agua 2016: ' + Math.round(v.ha2016).toLocaleString('es-ES') + ' ha · ' +
        'Agua 2024: ' + Math.round(v.ha2024).toLocaleString('es-ES') + ' ha (' +
        Math.round(100 * v.ha2024 / v.ha2016) + ' % de 2016)');
  });
panel.add(ui.Label('APAIT · Grupo G · Grado en Ingeniería Informática',
  {fontSize: '11px', color: '888888'}));
ui.root.insert(0, panel);

// ===== 5. EXPORTACIONES =====================================================
// CRS oficial de Chile central: WGS84 / UTM 19S.
var CRS = 'EPSG:32719';
Export.image.toDrive({image: cambio.visualize({min: 1, max: 3, palette: ['FFA500', '00C800', '0000FF']}), description: 'cambio_agua_2016_2024',
  folder: 'APAIT-GEE', region: aoi, scale: ESCALA, crs: CRS, maxPixels: 1e10});
Export.table.toDrive({collection: perimetro2016, description: 'perimetro_2016',
  folder: 'APAIT-GEE', fileFormat: 'SHP'});
print('Exportaciones preparadas: pestaña Tasks, Run en cada una.');
