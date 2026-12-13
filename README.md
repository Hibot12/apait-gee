# APAIT Grupo G: Laguna de Aculeo (desecación de 2018)

Proyecto de Google Earth Engine (APAIT, UPM): serie de superficie de agua de la
Laguna de Aculeo (Paine, Región Metropolitana, Chile), fecha en la que llegó a
cero en 2018 y superficie recuperada en 2023-2024.

Miembros: Ignacio Varas Herrero, Gabriel Voong Ye y Álvaro Smith Pérez.

## Zona de estudio

La superficie se mide dentro del polígono oficial del humedal urbano
Estero Pintué–Santa Marta–Laguna Aculeo (Resolución Exenta 9.325, Ministerio
del Medio Ambiente de Chile, 18-12-2025; superficie oficial 1.107,52 ha),
cuyos 36 vértices UTM WGS84 19S se convirtieron a lon/lat (`zonaOficial` en
los scripts). El terreno delimitado por el MMA es un subconjunto de la extensión máxima
del JRC Global Surface Water indicada en el enunciado; lo usamos para ser
aún más precisos que con el criterio JRC. El rectángulo lon -70.960 a
-70.870, lat -33.890 a -33.810 queda solo como marco del AOI.

## Datos

- **Landsat 8** Collection 2 L2 (`LANDSAT/LC08/C02/T1_L2`), segmento 2014-2015.
- **Sentinel-2 L1C** (`COPERNICUS/S2_HARMONIZED`) hasta 2018 y **L2A**
  (`COPERNICUS/S2_SR_HARMONIZED`) desde 2019, porque el L2A no es completo en
  Chile hasta finales de 2018. Máscara de nubes Cloud Score+ (`cs_cdf >= 0.60`).
- **Sentinel-1 GRD** VV como contraste radar (script 08).
- Bandas armonizadas a nombres comunes (AZUL, VERDE, ROJO, NIR, SWIR1, SWIR2);
  índice principal **MNDWI** = (VERDE-SWIR1)/(VERDE+SWIR1), escala 30 m homogenea,
  umbral adoptado MNDWI > 0 (Otsu: 0,195 en 2016 y 0,044 en 2024).

## Resultados (composite anual mediano, MNDWI > 0, zona oficial MMA)

| Año | Superficie (ha) |
|---|---|
| 2014 | 770 (Landsat 8, máximo de la serie) |
| 2015 | 490 |
| 2016 | 665 |
| 2017 | 555 |
| 2018 | 138 |
| 2019-2023 | 0 |
| 2024 | 707 (92 % del máximo de 2014; 106 % de 2016) |

En la serie por imagen de ene-jun 2018 el mínimo es 8,7 ha el 29 de abril de
2018, sin tocar cero exacto con umbral 0 (fondo húmedo / agua somera); el
«cero» se define y justifica con el umbral de Otsu del script 03.
Nota: el composite anual mediano da 2023 = 0 aunque el relleno empezó en
agosto de 2023; la recuperación 2023-2024 se defiende con la serie mensual
exportada (CSV, script 02).

## Scripts (en orden de ejecución)

Cada script es autónomo en el Code Editor de GEE y sigue la misma estructura: cabecera, zona de estudio y parámetros, bloques
numerados. Las exportaciones van a la carpeta de Drive `APAIT-GEE`; las
imágenes se exportan visualizadas a RGB de 8 bits (`visualize()`), de modo
que los .tif se abren como imágenes normales, y los gráficos se descargan en
SVG desde la consola.

| Script | Qué genera |
|---|---|
| `scripts/01_datos_y_composites.js` | Nº de imágenes por año/sensor (CSV), composites 2014-2015/2016/2019/2024, firmas espectrales agua/lecho/vegetación |
| `scripts/02_serie_superficie.js` | Serie mensual de hectáreas 2014-2024 (CSV por Export batch), serie anual (gráfico SVG + CSV), serie por imagen ene-jun 2018 para fechar el cero, máximo y recuperación 2023-2024 |
| `scripts/03_umbral_otsu.js` | Histogramas MNDWI vs NDWI, umbral de Otsu, comparación de máscaras y limpieza morfológica |
| `scripts/04_random_forest.js` | Random Forest agua/lecho/vegetación 2024 vs umbral MNDWI, importancia de variables |
| `scripts/05_validacion.js` | Matriz de confusión y exactitudes con puntos fotointerpretados independientes (`validaAgua`/`validaNoAgua`) |
| `scripts/06_frecuencia_y_cambio.js` | Mapa de frecuencia de agua 2014-2024, cambio 2016-2024, serie NDVI del lecho seco |
| `scripts/07_mapa_final.js` | Mapa final 2016 vs 2024 con leyenda y panel de cifras |
| `scripts/08_sentinel1.js` | Contraste Sentinel-1: VV 2016/2019/2024 misma órbita, superficie SAR por Otsu |
## Nota de ejecución del script 02

La serie mensual 2014-2024 del script 02 son 132 agregaciones y supera el
límite de concurrencia de Earth Engine en ejecución interactiva
(«Too many concurrent aggregations»). Está diseñada para obtenerse por
Export batch a CSV (`serie_mensual_aculeo`, carpeta de Drive `APAIT-GEE`),
que no tiene ese límite. La serie anual, su gráfico y la serie imagen a
imagen de 2018 sí se obtienen en consola. El error interactivo no es un
fallo de cálculo: el resultado mensual reproducible es el CSV exportado.
