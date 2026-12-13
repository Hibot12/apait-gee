/*******************************************************************************
 * APAIT · Grupo G · Laguna de Aculeo (desecación de 2018) · Script 03
 * HISTOGRAMA, UMBRAL DE OTSU Y COMPARACIÓN DE ÍNDICES (T1 + T2 + T5)
 *
 * Qué genera: la justificación del método (rúbrica 20%). Histogramas de
 * MNDWI y NDWI en fecha con agua y sin agua, umbral de Otsu sobre MNDWI,
 * comparación de máscaras (umbral 0 / Otsu / NDWI) y sus superficies.
 * Un umbral elegido «a ojo» es solo Suficiente: aquí se deriva del histograma.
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

// ===== 2. HISTOGRAMAS MNDWI vs NDWI =========================================
var conAgua = indices(composite('2016-01-01', '2016-12-31'));
var sinAgua = indices(composite('2019-01-01', '2019-12-31'));
[['MNDWI', conAgua, '2016 con agua'], ['NDWI', conAgua, '2016 con agua'],
 ['MNDWI', sinAgua, '2019 seca']].forEach(function (p) {
  print(ui.Chart.image.histogram({
    image: p[1].select(p[0]), region: aoi, scale: ESCALA,
    maxBuckets: 200, maxPixels: 1e9
  }).setOptions({
    title: 'Histograma ' + p[0] + ' · ' + p[2],
    hAxis: {title: p[0]}, vAxis: {title: 'nº de píxeles'}, legend: {position: 'none'}
  }));
});

// ===== 3. UMBRAL DE OTSU SOBRE MNDWI ========================================
function otsu(histograma) {
  histograma = ee.Dictionary(histograma);
  var cuentas = ee.Array(histograma.get('histogram'));
  var medias = ee.Array(histograma.get('bucketMeans'));
  var n = medias.length().get([0]);
  var total = cuentas.reduce(ee.Reducer.sum(), [0]).get([0]);
  var suma = medias.multiply(cuentas).reduce(ee.Reducer.sum(), [0]).get([0]);
  var media = suma.divide(total);
  var varEntre = ee.List.sequence(1, n.subtract(1)).map(function (i) {
    var cA = cuentas.slice(0, 0, i);
    var nA = cA.reduce(ee.Reducer.sum(), [0]).get([0]);
    var mA = medias.slice(0, 0, i).multiply(cA)
      .reduce(ee.Reducer.sum(), [0]).get([0]).divide(nA);
    var nB = total.subtract(nA);
    var mB = suma.subtract(nA.multiply(mA)).divide(nB);
    return nA.multiply(mA.subtract(media).pow(2))
      .add(nB.multiply(mB.subtract(media).pow(2)));
  });
  return medias.slice(0, 0, n.subtract(1)).sort(varEntre).get([-1]);
}
function umbralOtsu(img) {
  return ee.Number(otsu(indices(img).select('MNDWI').reduceRegion({
    reducer: ee.Reducer.histogram(255, 0.01),
    geometry: aoi, scale: ESCALA, maxPixels: 1e10, bestEffort: true
  }).get('MNDWI')));
}
var otsu2016 = umbralOtsu(conAgua);
var otsu2024 = umbralOtsu(composite('2024-01-01', '2024-12-31'));
print('1. Umbral de Otsu MNDWI 2016:', otsu2016);
print('1. Umbral de Otsu MNDWI 2024:', otsu2024);
print('1. Umbral adoptado en la serie (script 02):', UMBRAL_MNDWI);

// ===== 4. COMPARACIÓN DE MÁSCARAS ===========================================
function mascara(img, banda, umbral) {
  return indices(img).select(banda).gt(umbral).rename('ha');
}
function haMascara(m) {
  return m.multiply(HA).reduceRegion({reducer: ee.Reducer.sum(),
    geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4}).get('ha');
}
var mCero = mascara(conAgua, 'MNDWI', 0);
var mOtsu = mascara(conAgua, 'MNDWI', otsu2016);
var mNdwi = mascara(conAgua, 'NDWI', 0);
Map.addLayer(mCero.selfMask(), {palette: ['0000ff']}, '2a. Agua MNDWI > 0 (2016)');
Map.addLayer(mOtsu.selfMask(), {palette: ['00ffff']}, '2b. Agua MNDWI > Otsu (2016)', false);
Map.addLayer(mNdwi.selfMask(), {palette: ['ff00ff']}, '2c. Agua NDWI > 0 (2016)', false);
// Acuerdo: 1 = solo NDWI, 2 = solo MNDWI, 3 = ambos
Map.addLayer(mCero.multiply(2).add(mNdwi).selfMask(),
  {min: 1, max: 3, palette: ['ff00ff', '0000ff', '800080']},
  '2d. Acuerdo MNDWI/NDWI (magenta solo NDWI · azul solo MNDWI · morado ambos)');
print('2. ha MNDWI > 0:', haMascara(mCero));
print('2. ha MNDWI > Otsu:', haMascara(mOtsu));
print('2. ha NDWI > 0:', haMascara(mNdwi));

// ===== 5. LIMPIEZA MORFOLÓGICA (T2) =========================================
// Moda 3x3 + eliminar grupos < 25 píxeles (2,25 ha a 30 m): cuánto quita cada paso.
var bruta = mCero.unmask(0).clip(aoi);
var moda = bruta.focalMode({radius: 1, kernelType: 'square', units: 'pixels'});
var tam = moda.selfMask().connectedPixelCount({maxSize: 100, eightConnected: true});
var limpia = moda.updateMask(tam.gte(25)).unmask(0).clip(aoi);
Map.addLayer(limpia.selfMask(), {palette: ['08306b']}, '3. Agua limpia (moda + grupos >= 1 ha)');
print('3. ha bruta / moda / limpia:', haMascara(bruta), haMascara(moda), haMascara(limpia));

// ===== 6. EXPORTACIONES (carpeta Drive APAIT-GEE) ===========================
Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(null, {
  otsu_2016: otsu2016, otsu_2024: otsu2024, umbral_adoptado: UMBRAL_MNDWI,
  ha_mndwi_0: haMascara(mCero), ha_mndwi_otsu: haMascara(mOtsu),
  ha_ndwi_0: haMascara(mNdwi), ha_limpia: haMascara(limpia)})]),
  description: 'umbral_otsu_y_mascaras_2016', folder: 'APAIT-GEE',
  fileFormat: 'CSV'});
Export.image.toDrive({image: conAgua.select('MNDWI').visualize({min: -1, max: 1, palette: ['8B4513', 'FFFFFF', '0000FF']}),
  description: 'indices_2016', folder: 'APAIT-GEE', region: aoi,
  scale: ESCALA, crs: 'EPSG:32719', maxPixels: 1e10});
Export.image.toDrive({image: sinAgua.select('MNDWI').visualize({min: -1, max: 1, palette: ['8B4513', 'FFFFFF', '0000FF']}),
  description: 'indices_2019', folder: 'APAIT-GEE', region: aoi,
  scale: ESCALA, crs: 'EPSG:32719', maxPixels: 1e10});
