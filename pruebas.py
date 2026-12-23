# -*- coding: utf-8 -*-
"""Pruebas básicas sin conexión, sobre un relieve inventado: python -m unittest pruebas"""
import os, tempfile, unittest
from unittest import mock
import numpy as np
from PIL import Image
import aves_dentro_rd as ad
import armar_cuaderno

PAISES = {"DOM": [[(-71.7, 18.0), (-71.7, 19.7), (-68.5, 19.7), (-68.5, 18.0), (-71.7, 18.0)]],
          "HTI": [[(-73.0, 18.0), (-73.0, 19.7), (-71.7, 19.7), (-71.7, 18.0), (-73.0, 18.0)]]}


def dem_falso(res=0.01):
    lon0, lat0, lon1, lat1 = ad.CAJA_RD
    x, y = np.meshgrid(np.arange(lon0, lon1, res) + res / 2, np.arange(lat1, lat0, -res) - res / 2)
    z = 3000 * np.exp(-((x + 70.998) ** 2 + (y - 19.023) ** 2) / 0.15)
    return ad.DEM(z.astype(np.float32), lon0, lat1, res)


def datos_falsos(n=800):
    r = np.random.default_rng(1)
    doy = r.integers(1, 366, n)
    return {"lon": r.normal(-71.2, 0.35, n).clip(-71.69, -68.6), "lat": r.normal(18.8, 0.3, n).clip(18.05, 19.65), "doy": doy,
            "mes": np.minimum((doy - 1) // 31 + 1, 12), "anio": np.full(n, 2020), "cientifico": "Prueba prueba",
            "anios": (2000, 2025), "consultado": "prueba", "pais": "DO"}


class Pruebas(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dem = dem_falso(); cls.mapa = ad.Mapa(ad.disenio(540, 960)["mapa"])
        _, _, z = ad.fondo(540, 960, cls.mapa, cls.dem, PAISES)
        cls.haiti, cls.zona = z["haiti"], z["rd"]

    def test_aves_solo_en_rd_y_ciclo_cerrado(self):
        d = ad.densidades_semanales(datos_falsos(), self.mapa, self.zona)
        P = ad.trayectorias(d, self.mapa, n=400, zona_px=self.zona)["pos"]
        x = (P[..., 0] - self.mapa.x).astype(int); y = (P[..., 1] - self.mapa.y).astype(int)
        self.assertTrue(self.zona[y, x].all()); self.assertFalse(self.haiti[y, x].any())
        np.testing.assert_array_equal(P[0], P[52])
        fase = np.zeros((400, 2))
        np.testing.assert_allclose(ad.posicion_en({"pos": P}, 0, fase), ad.posicion_en({"pos": P}, 52, fase), atol=1e-3)

    def test_nombres_principales(self):
        with mock.patch.object(ad, "geonames", return_value=[
                ["1", "Loma La Pelona", "", "", "19.03242", "-71.00554", "T", "MT", "DO"] + ["0"] * 10]), \
             mock.patch.object(ad, "altura_dem_90m", side_effect=lambda lo, la, h_mosaico: round(h_mosaico)):
            c = ad.reunir_capas("x", self.dem, None, self.mapa)
        self.assertIn("Pico Duarte", [p[0] for p in c["picos"]])
        self.assertNotIn("Loma La Pelona", [p[0] for p in c["picos"]])
        self.assertIn("Cordillera Central", [m[0] for m in c["montanas"]])

    def test_esfuerzo_corrige_la_altura(self):
        """Aves repartidas por igual, pero observadas 20 veces más en lo bajo: la corrección debe subir la mediana."""
        r = np.random.default_rng(0); n = 40000
        lon, lat = r.uniform(-71.6, -70.4, n), r.uniform(18.5, 19.5, n)
        real = np.median(self.dem.muestrear(lon, lat))
        visto = r.random(n) < np.where(self.dem.muestrear(lon, lat) < 600, 0.4, 0.02)
        mes = r.integers(1, 13, n)
        d = {"lon": lon[visto][::3], "lat": lat[visto][::3], "mes": mes[visto][::3]}
        ef = {"lon": lon[visto], "lat": lat[visto], "mes": mes[visto], "n": np.ones(visto.sum())}
        X, Y = np.meshgrid(self.dem.lon0 + (np.arange(self.dem.Z.shape[1]) + .5) * self.dem.res,
                           self.dem.lat1 - (np.arange(self.dem.Z.shape[0]) + .5) * self.dem.res)
        rd = (X > -71.6) & (X < -70.4) & (Y > 18.5) & (Y < 19.5)
        crudo = np.nanmean(ad.altitud_mensual(d, self.dem)["mediana"])
        corr = np.nanmean(ad.altitud_mensual(d, self.dem, ef, rd)["mediana"])
        self.assertLess(abs(corr - real), 0.4 * abs(crudo - real))

    def test_gbif_incompleto_da_error(self):
        def falla(url, p, **k):
            if "match" in url:
                return {"usageKey": 1}
            if p["offset"] == 300:
                raise RuntimeError("caído")
            return {"count": 700, "results": []}
        with mock.patch.object(ad, "_get", falla), self.assertRaises(RuntimeError):
            ad.descargar_gbif("Prueba prueba")

    def test_dem_incompleto_da_error_y_no_se_guarda(self):
        import rasterio
        with tempfile.TemporaryDirectory() as t, mock.patch.object(ad.time, "sleep"), \
             mock.patch.object(rasterio, "open", side_effect=OSError("SSL")), self.assertRaises(RuntimeError):
            try:
                ad.descargar_dem(carpeta=t)
            finally:
                self.assertEqual(os.listdir(t), [])

    def test_ffmpeg_que_falla_da_error(self):
        with self.assertRaises(RuntimeError):
            ad.render_video([], 320, 180, ad.disenio(320, 180), np.zeros((180, 320, 3), np.float32),
                            Image.new("RGBA", (320, 180)), "/no/existe/x.mp4", segundos=0.2)

    def test_colores_distintos(self):
        for nombres in ad.PRESETS.values():
            c = [ad.color_rgb(x) for x in ad.colores_comparar(nombres).values()]
            for i in range(len(c)):
                for j in range(i):
                    self.assertGreater(np.linalg.norm(c[i] - c[j]), 0.45)

    def test_cuaderno_al_dia(self):
        self.assertEqual(armar_cuaderno.main(revisar=True), 0)


if __name__ == "__main__":
    unittest.main()
