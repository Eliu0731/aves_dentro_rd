# Aves que se mueven dentro de República Dominicana

[![Abrir en Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Eliu0731/aves_dentro_rd/blob/main/aves_dentro_rd.ipynb)

Mapa animado de estelas, semana a semana, de cómo se reparten y se mueven las aves **dentro** de RD durante el año. Mismo estilo que el mapa de aves migratorias (relieve gris, mar azul oscuro, reloj estacional, tarjeta con foto, estelas del color del ave), con el mapa centrado en RD y un gráfico nuevo: la altura de los reportes por mes, leída del DEM, y la presencia de la especie en RD.

![Jilguero, querebebé y zorzal de Bicknell durante el año](ejemplos/tres_dinamicas.gif)

*Jilguero, querebebé y zorzal de Bicknell con registros reales de GBIF (2000–2025).*

## Tres dinámicas y sus especies

| Dinámica | Especies |
|---|---|
| Suben a criar a las montañas y bajan (o vagan) el resto del año | Jilguero, Canario, Golondrina verde, Pico cruzado |
| De verano: crían en RD y en otoño se van a Sudamérica | Querebebé, Golondrina de iglesias, Julián chiví |
| De invierno: llegan del norte y se reparten por la isla | Zorzal de Bicknell |
| Residentes que siguen la comida o el agua | Paloma coronita, Cotorra, Flamenco |

Cada especie, su dinámica documentada y su fuente están en [FUENTES.md](FUENTES.md), con los conteos reales de GBIF por mes.

## Cómo usarlo

1. Abre el cuaderno con el botón **Abrir en Colab** y corre las celdas 1, 2 y 3.
2. En el panel elige **Una especie** o **Comparar varias** (hasta 3, con combinaciones listas), los años, el formato y las capas (pueblos, picos con altura del DEM, montañas y ríos).
3. Haz la **vista previa** y luego **Generar video** (MP4, GIF o los dos). Arriba del panel se ve la versión del código.

En las especies de verano e invierno, las aves que no están en la isla salen volando del mapa hacia el sur o el norte y vuelven con la temporada, según la presencia real en RD (reportes de la especie / reportes de todas las aves, por mes).

Las aves se dibujan solo dentro de RD (Haití queda como fondo atenuado, sin registros ni estelas) y el video cierra el ciclo: el último fotograma enlaza con el primero.

## Qué corrige y qué no

- El mapa y el gráfico se corrigen por **dónde se observa más**: reportes de la especie frente a reportes de todas las aves en el mismo lugar y mes. Se puede apagar en el panel.
- La frase de la tarjeta viene de la literatura. Los reportes pueden no mostrarla: en el jilguero, por ejemplo, no hay un cambio claro de altura entre invierno y verano, y el mapa vertical lo dice.
- Es una animación de reportes, no un seguimiento de aves.

## Archivos

- `aves_dentro_rd.ipynb`: el cuaderno de Colab.
- `aves_dentro_rd.py` y `panel_dentro.py`: el código. Después de cambiarlos, corre `python armar_cuaderno.py` para copiarlos al cuaderno.
- `pruebas.py`: pruebas básicas sin conexión (`python -m unittest pruebas`).
- `sintetico_dentro.py`: datos inventados para probar sin GBIF; no son observaciones.

## Fuentes de datos

- Registros: GBIF.org (sobre todo eBird), licencias CC0, CC BY y CC BY-NC.
- Relieve, alturas de los picos y ríos (acumulación de flujo): Copernicus DEM GLO-90 (© DLR/Airbus, ESA, AWS Open Data).
- Esfuerzo de observación: mapas de densidad de GBIF (todas las aves, por mes).
- Costas y frontera: Natural Earth. Nombres: GeoNames y una lista propia de picos, sierras y ríos principales (solo nombre y posición).
- Foto: iNaturalist con licencia abierta.

## Licencia

El código tiene licencia [MIT](LICENSE). Los datos y las fotos conservan la suya: los registros de GBIF y las fotos de iNaturalist pueden ser CC BY-NC (sin uso comercial), así que revisa los créditos de cada video antes de usarlo con fines comerciales.

Créditos del mapa: @elisaurysuárez
