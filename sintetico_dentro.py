# -*- coding: utf-8 -*-
"""Datos de PRUEBA (no son observaciones) para probar el cuaderno sin conexión a GBIF.

Los registros se sortean sobre el DEM real de RD: cada mes, tantos registros como tiene GBIF
de verdad para esa especie en RD (conteos por mes consultados el 23/12/2026), repartidos según
una altura preferida por mes que imita la dinámica documentada, más unos sitios muy visitados.
Las posiciones y las alturas de esta prueba NO son reales; los conteos por mes sí.
"""
import numpy as np, math, datetime as dt

# Conteos reales por mes en RD (GBIF, todos los años, facet=month, 23/12/2026)
CONTEOS = {
    "Myadestes genibarbis": [312, 563, 387, 243, 142, 75, 89, 50, 48, 79, 194, 169],
    "Chordeiles gundlachii": [1, 2, 8, 216, 309, 204, 214, 161, 51, 10, 1, 1],
    "Catharus bicknelli": [176, 233, 152, 50, 3, 0, 0, 0, 0, 12, 119, 105],
    "Spinus dominicensis": [175, 214, 204, 183, 105, 59, 74, 47, 54, 83, 108, 108],
    "Progne dominicensis": [277, 392, 451, 372, 354, 309, 422, 197, 163, 51, 12, 28],
}
# altura preferida por mes (m) y anchura (m): imita lo que dicen las fuentes, no es un dato
PERFIL = {
    "Myadestes genibarbis": ([650, 700, 900, 1200, 1350, 1400, 1400, 1300, 1100, 900, 700, 620], 330),
    "Chordeiles gundlachii": ([150] * 12, 380),
    "Catharus bicknelli": ([1350, 1350, 1300, 1250, 1300, 1300, 1300, 1300, 1300, 1150, 1250, 1350], 380),
    "Spinus dominicensis": ([1300, 1250, 1500, 1800, 1950, 2000, 2000, 1900, 1700, 1500, 1350, 1250], 400),
    "Progne dominicensis": ([80] * 12, 300),
}
SITIOS = [(18.72, -70.60), (19.03, -70.53), (18.32, -71.70), (18.10, -71.18), (19.12, -70.64), (18.91, -70.75),
          (18.32, -71.57), (19.02, -69.62), (18.47, -69.93), (19.45, -70.70), (17.80, -71.40), (18.60, -68.40),
          (19.20, -69.35), (19.75, -70.65), (18.85, -71.25)]


def generar(cientifico, dem, rd_dem, semilla=0, escala=1.0):
    rng = np.random.default_rng(semilla)
    paso = 3
    Z = dem.Z[::paso, ::paso]; M = rd_dem[::paso, ::paso]
    ny, nx = Z.shape
    lon = dem.lon0 + (np.arange(nx) + 0.5) * dem.res * paso
    lat = dem.lat1 - (np.arange(ny) + 0.5) * dem.res * paso
    LON, LAT = np.meshgrid(lon, lat)
    sitios = np.zeros_like(Z, float)
    for la, lo in SITIOS:
        sitios += np.exp(-(((LON - lo) * 105) ** 2 + ((LAT - la) * 110) ** 2) / (2 * 9.0 ** 2))
    base = (0.25 + sitios) * M
    mu, sg = PERFIL[cientifico]
    out_lon, out_lat, out_doy, out_mes = [], [], [], []
    for m in range(12):
        n = int(round(CONTEOS[cientifico][m] * escala))
        if n == 0:
            continue
        w = base * np.exp(-0.5 * ((np.maximum(Z, 0) - mu[m]) / sg) ** 2)
        w = w.ravel(); w = w / w.sum()
        k = rng.choice(len(w), size=n, p=w)
        f, c = np.divmod(k, nx)
        out_lon.append(lon[c] + rng.uniform(-0.5, 0.5, n) * dem.res * paso)
        out_lat.append(lat[f] + rng.uniform(-0.5, 0.5, n) * dem.res * paso)
        d0 = dt.date(2021, m + 1, 1).timetuple().tm_yday
        out_doy.append(d0 + rng.integers(0, 28, n)); out_mes.append(np.full(n, m + 1))
    return {"lon": np.concatenate(out_lon), "lat": np.concatenate(out_lat), "doy": np.concatenate(out_doy),
            "mes": np.concatenate(out_mes), "anio": np.zeros(sum(len(a) for a in out_lon), int),
            "cientifico": cientifico, "anios": (2000, 2025), "consultado": "datos de prueba", "pais": "DO"}
