# -*- coding: utf-8 -*-
"""
Aves que se mueven DENTRO de República Dominicana: mapa animado de estelas.

Tres dinámicas internas, cada una con especies documentadas (ver FUENTES.md):
  · altitudinal / nómada: suben a criar a las montañas y bajan (o vagan) el resto del año;
  · de verano: crían en RD y se van a Sudamérica en otoño;
  · de invierno: llegan de Norteamérica en otoño, se reparten por la isla y se van en primavera.

Flujo:
  1. descargar_gbif(): todos los registros de la especie en RD (GBIF, sin clave).
     esfuerzo_mensual(): total de registros de aves en RD por mes (para medir la presencia relativa).
  2. densidades_semanales(): rejilla semanal sobre RD, suavizada en espacio y tiempo.
  3. trayectorias(): partículas que pasan de una semana a la siguiente con transporte óptimo (Sinkhorn).
  4. abundancia_semanal(): presencia relativa = registros de la especie / registros de todas las aves, por mes.
     En las de verano e invierno, las aves "sobrantes" salen volando del mapa (al sur o al norte) y vuelven.
     Las aves solo se dibujan dentro de RD y cada una termina el año donde lo empezó (el video cierra el ciclo).
  5. altitud_mensual(): altura de cada registro leída del DEM Copernicus GLO-90 → mediana por mes, corregida
     por dónde se observa (esfuerzo_mapa(): reportes de todas las aves por lugar y mes, GBIF).
  6. render_video(): relieve gris del DEM, mar azul oscuro, estelas del color del ave, reloj
     estacional, tarjeta con foto, gráfico de altura y presencia, capas de pueblos, picos, montañas y ríos.

Toda altura que aparece en una etiqueta se lee del DEM (nunca de GeoNames).
GeoNames solo aporta nombres y posiciones.
Créditos del mapa: "@elisaurysuárez".
"""
import io, math, os, subprocess, time, json, csv, zipfile, heapq, datetime as dt
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage
from scipy.spatial import cKDTree
import cv2

VERSION = "2026-12-23b"

# --------------------------------------------------------------------------
# Especies con una dinámica interna documentada (fuentes completas en FUENTES.md)
# tipo: "altitudinal" (residente que sube y baja), "nomada", "residente", "verano", "invierno"
# color: el del ave cuando es vivo; si es parda, gris o blanca y negra, un color vivo alterno.
# --------------------------------------------------------------------------
ESPECIES = {
    "Jilguero": dict(
        cientifico="Myadestes genibarbis", ingles="Rufous-throated Solitaire", tipo="altitudinal",
        color="#FF6A2B", color_nota="naranja rojizo de la garganta",
        dinamica="Cría en el bosque de montaña y baja a menor altura en invierno",
        fuente="Collar 2020, Birds of the World"),
    "Canario": dict(
        cientifico="Spinus dominicensis", ingles="Antillean Siskin", tipo="altitudinal",
        color="#FFE234", color_nota="amarillo del macho",
        dinamica="Vive en pinares altos y fuera de la cría vaga hacia abajo; con frío llega a 500 m",
        fuente="Clement 2020, Birds of the World; Raffaele et al. 2003"),
    "Golondrina verde": dict(
        cientifico="Tachycineta euchrysea", ingles="Golden Swallow", tipo="altitudinal",
        color="#7CF08A", color_nota="verde dorado metálico del dorso",
        dinamica="Cría de abril a julio en lo alto (Valle Nuevo, Bahoruco); se cree que luego baja",
        fuente="Turner 2010; Townsend et al. 2008; BirdLife 2021"),
    "Pico cruzado": dict(
        cientifico="Loxia megaplaga", ingles="Hispaniolan Crossbill", tipo="nomada",
        color="#FF2E63", color_nota="rojo carmín del macho",
        dinamica="Nómada: sigue las piñas maduras del pino criollo entre Bahoruco y la Cordillera Central",
        fuente="Hart 2020, Birds of the World; Latta et al. 2002; Parchman et al. 2007"),
    "Paloma coronita": dict(
        cientifico="Patagioenas leucocephala", ingles="White-crowned Pigeon", tipo="residente",
        color="#C08BFF", color_nota="alterno (el ave es gris pizarra)",
        dinamica="Cría en colonias de tierras bajas de marzo a octubre y después sigue la fruta por la isla",
        fuente="Wiley & Wiley 1979, SEAFWA"),
    "Cotorra": dict(
        cientifico="Amazona ventralis", ingles="Hispaniolan Parrot", tipo="residente",
        color="#3BE07A", color_nota="verde del plumaje",
        dinamica="Bandadas que siguen la fruta; cría de febrero a junio",
        fuente="Collar et al. 2020; Domínguez 2022; Thomen 2026"),
    "Flamenco": dict(
        cientifico="Phoenicopterus ruber", ingles="American Flamingo", tipo="residente",
        color="#FF77B7", color_nota="rosado del plumaje",
        dinamica="Se mueve entre lagunas costeras; anida en Bucán de Base (Jaragua) y Estero Balsa",
        fuente="Garrido et al. 2010; Fernández et al. 2024"),
    "Querebebé": dict(
        cientifico="Chordeiles gundlachii", ingles="Antillean Nighthawk", tipo="verano",
        color="#1FE0D0", color_nota="alterno (el ave es parda)",
        dinamica="Llega en abril a criar y se va en septiembre a la Amazonia",
        fuente="Perlut & Levesque 2020; conteos de GBIF en RD"),
    "Golondrina de iglesias": dict(
        cientifico="Progne dominicensis", ingles="Caribbean Martin", tipo="verano",
        color="#4FA8FF", color_nota="azul acero del dorso",
        dinamica="Cría de febrero a agosto en pueblos y costas; pasa el invierno en Brasil",
        fuente="Perlut et al. 2017; conteos de GBIF en RD"),
    "Julián chiví": dict(
        cientifico="Vireo altiloquus", ingles="Black-whiskered Vireo", tipo="verano",
        color="#C8FF2E", color_nota="alterno (el ave es verde oliva)",
        dinamica="Abunda de marzo a julio cuando canta y cría; muchos pasan el invierno en Sudamérica",
        fuente="Chace et al. 2002, Birds of North America; conteos de GBIF en RD"),
    "Zorzal de Bicknell": dict(
        cientifico="Catharus bicknelli", ingles="Bicknell's Thrush", tipo="invierno",
        color="#B96BFF", color_nota="alterno (el ave es parda)",
        dinamica="Llega en octubre, ocupa el bosque nublado y húmedo de montaña y se va en abril",
        fuente="Townsend et al. 2010, 2012; McFarland et al. 2013"),
}
COLOR_OTRA = "#FFD21F"
PALETA_ALTERNA = ["#1FE0D0", "#B96BFF", "#C8FF2E", "#FFD21F", "#4FA8FF", "#FF4FA0"]
SALIDA = {"verano": "sur", "invierno": "norte"}      # hacia dónde se van cuando dejan la isla

PRESETS = {
    "Las que suben y bajan (Jilguero, Canario)": ["Jilguero", "Canario"],
    "Verano frente a invierno (Querebebé, Zorzal de Bicknell)": ["Querebebé", "Zorzal de Bicknell"],
    "Tres dinámicas (Jilguero, Querebebé, Zorzal de Bicknell)": ["Jilguero", "Querebebé", "Zorzal de Bicknell"],
}

MESES = ["ENE", "FEB", "MAR", "ABR", "MAY", "JUN", "JUL", "AGO", "SEP", "OCT", "NOV", "DIC"]
INICIALES = ["E", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"]
MES_DIA = np.array([15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349], float)   # día del año a mitad de mes

CAJA_RD = (-72.08, 17.45, -68.22, 20.05)      # lon0, lat0, lon1, lat1 (RD con el borde de Haití)
CENTRO_RD = (-70.15, 18.78)

# Nombres principales, siempre primero (GeoNames pone otros nombres sobre las mismas cimas y sierras).
# Los pueblos solo se usan si GeoNames no responde. Son solo nombres y posiciones aproximadas.
# Los picos se ajustan a la cima más alta del DEM a menos de 5 km; los ríos, a su cauce del DEM.
PUEBLOS_RESPALDO = [
    ("Santo Domingo", 18.486, -69.931, 3000000), ("Santiago", 19.451, -70.697, 1000000),
    ("La Vega", 19.222, -70.529, 250000), ("San Juan de la Maguana", 18.806, -71.229, 130000),
    ("Barahona", 18.208, -71.101, 90000), ("San Pedro de Macorís", 18.461, -69.297, 200000),
    ("La Romana", 18.427, -68.973, 200000), ("Higüey", 18.615, -68.708, 150000),
    ("Puerto Plata", 19.793, -70.689, 150000), ("San Francisco de Macorís", 19.301, -70.252, 150000),
    ("Constanza", 18.909, -70.745, 50000), ("Jarabacoa", 19.118, -70.637, 50000),
    ("Montecristi", 19.848, -71.646, 25000), ("Pedernales", 18.038, -71.744, 20000),
    ("Azua", 18.453, -70.729, 90000), ("Samaná", 19.205, -69.336, 30000),
    ("Neiba", 18.481, -71.419, 25000), ("Bonao", 18.937, -70.409, 80000),
    ("Nagua", 19.383, -69.847, 50000), ("Dajabón", 19.548, -71.708, 25000),
]
PICOS_RESPALDO = [("Pico Duarte", 19.023, -70.998), ("Alto de la Bandera", 18.817, -70.617),
                  ("Loma del Toro", 18.29, -71.71), ("Loma Nalga de Maco", 19.21, -71.48)]
MONTANAS_RESPALDO = [("Cordillera Central", 18.90, -70.95), ("Sierra de Bahoruco", 18.20, -71.45),
                     ("Sierra de Neiba", 18.66, -71.52), ("Cordillera Septentrional", 19.62, -70.45),
                     ("Cordillera Oriental", 18.78, -69.25)]
RIOS_RESPALDO = [("Río Yaque del Norte", 19.62, -71.20), ("Río Yaque del Sur", 18.40, -71.08),
                 ("Río Yuna", 19.12, -69.95), ("Río Ozama", 18.62, -69.86), ("Río Artibonito", 19.00, -71.70)]
MARES = [("OCÉANO ATLÁNTICO", 20.0, -69.6), ("MAR CARIBE", 17.62, -70.1)]

# Registros de aves en RD por mes, todas las especies (GBIF, todos los años, consulta del 23/12/2026).
# Solo se usan si no se puede consultar GBIF (por ejemplo, en la prueba sin conexión).
ESFUERZO_RESPALDO = [106000, 113156, 103522, 65860, 42128, 25489, 37411, 24060, 31616, 41368, 53779, 65191]


def color_rgb(hexa):
    hexa = hexa.lstrip("#")
    return np.array([int(hexa[i:i + 2], 16) for i in (0, 2, 4)], np.float32) / 255.0


def colores_comparar(nombres):
    """Colores para comparar especies: los que siguen el plumaje no se tocan; los alternos se cambian
    por el de la paleta más distinto si se parecen demasiado a otro."""
    dist = lambda a, b: float(np.linalg.norm(color_rgb(a) - color_rgb(b)))
    fijos = {n: ESPECIES[n]["color"] for n in nombres if not ESPECIES[n]["color_nota"].startswith("alterno")}
    out = dict(fijos)
    for n in nombres:
        if n in out:
            continue
        c = ESPECIES[n]["color"]
        otros = list(out.values())
        if otros and min(dist(c, o) for o in otros) < 0.6:
            c = max(PALETA_ALTERNA, key=lambda q: min(dist(q, o) for o in otros))
        out[n] = c
    return out


def _aviso(*a):
    print(*a, flush=True)


# ==========================================================================
# 1. Diseño de la página y proyección
# ==========================================================================
def disenio(W, H):
    """Rectángulos de cada parte. Vertical: mapa arriba y tarjeta abajo. Horizontal: mapa a la izquierda."""
    if H >= W:
        s = W / 1080.0
        d = dict(s=s, vertical=True,
                 mapa=(0, int(320 * s), W, int(860 * s * (H / W) / (1920 / 1080.0)) if H / W < 1.7 else int(860 * s)),
                 estacion=(int(36 * s), int(112 * s)), reloj=(int(140 * s), int(222 * s), int(66 * s)),
                 titulo=(int(330 * s), int(110 * s)))
        my = d["mapa"][1] + d["mapa"][3]
        d["foto"] = (int(36 * s), my + int(34 * s), int(450 * s), int(338 * s))
        d["grafico"] = (int(530 * s), my + int(34 * s), W - int(36 * s) - int(530 * s), int(338 * s))
        d["nombre"] = (int(36 * s), my + int(34 * s) + int(338 * s) + int(26 * s))
        d["creditos_y"] = H - int(96 * s)
        d["ancho_texto"] = W - int(72 * s)
    else:
        s = H / 1080.0
        pw = int(450 * s)
        x0 = W - pw - int(40 * s)
        d = dict(s=s, vertical=False, mapa=(0, 0, x0 - int(20 * s), H),
                 estacion=(x0, int(96 * s)), reloj=(x0 + int(100 * s), int(205 * s), int(62 * s)),
                 titulo=(x0 + int(215 * s), int(176 * s)))
        d["foto"] = (x0, int(318 * s), pw, int(250 * s))
        d["nombre"] = (x0, int(586 * s))
        d["grafico"] = (x0, int(735 * s), pw, int(200 * s))
        d["creditos_y"] = H - int(78 * s)
        d["ancho_texto"] = pw
        d["x_panel"] = x0
    return d


class Mapa:
    """Proyección equirectangular con cos(lat) (RD es pequeña: la deformación es despreciable)."""

    def __init__(self, rect, centro=CENTRO_RD, ancho_lon=3.86, alto_min_lat=2.55):
        self.x, self.y, self.w, self.h = rect
        self.lon_c, self.lat_c = centro
        self.k = math.cos(math.radians(self.lat_c))
        esc_w = self.w / (ancho_lon * self.k)            # px por grado de latitud
        esc_h = self.h / alto_min_lat
        self.esc = min(esc_w, esc_h)
        self.lon0 = self.lon_c - self.w / 2 / (self.esc * self.k)
        self.lon1 = self.lon_c + self.w / 2 / (self.esc * self.k)
        self.lat1 = self.lat_c + self.h / 2 / self.esc
        self.lat0 = self.lat_c - self.h / 2 / self.esc
        self.km_px = 111.32 / self.esc

    def a_px(self, lon, lat):
        lon = np.asarray(lon, float); lat = np.asarray(lat, float)
        return (self.x + (lon - self.lon0) * self.esc * self.k, self.y + (self.lat1 - lat) * self.esc)

    def a_geo(self, px, py):
        px = np.asarray(px, float); py = np.asarray(py, float)
        return (self.lon0 + (px - self.x) / (self.esc * self.k), self.lat1 - (py - self.y) / self.esc)

    def rejilla(self):
        xx, yy = np.meshgrid(np.arange(self.w) + 0.5 + self.x, np.arange(self.h) + 0.5 + self.y)
        return self.a_geo(xx, yy)


# ==========================================================================
# 2. DEM (Copernicus GLO-90) y países (Natural Earth)
# ==========================================================================
class DEM:
    def __init__(self, Z, lon0, lat1, res):
        self.Z, self.lon0, self.lat1, self.res = Z, lon0, lat1, res

    def muestrear(self, lon, lat, orden=1):
        c = (np.asarray(lon, float) - self.lon0) / self.res - 0.5
        f = (self.lat1 - np.asarray(lat, float)) / self.res - 0.5
        return ndimage.map_coordinates(self.Z, [f.ravel(), c.ravel()], order=orden, mode="nearest").reshape(np.shape(lon))

    def maximo_cerca(self, lon, lat, radio_km):
        """(altura máxima, lon, lat de esa cima) en un radio alrededor del punto."""
        r = radio_km / 111.32 / self.res
        c0 = int((lon - self.lon0) / self.res); f0 = int((self.lat1 - lat) / self.res)
        ri = int(math.ceil(r / max(0.2, math.cos(math.radians(lat))))); rj = int(math.ceil(r))
        f1, f2 = max(0, f0 - rj), min(self.Z.shape[0], f0 + rj + 1)
        c1, c2 = max(0, c0 - ri), min(self.Z.shape[1], c0 + ri + 1)
        sub = self.Z[f1:f2, c1:c2]
        if sub.size == 0:
            return None, lon, lat
        k = int(np.argmax(sub)); ff, cc = divmod(k, sub.shape[1])
        return float(sub[ff, cc]), self.lon0 + (c1 + cc + 0.5) * self.res, self.lat1 - (f1 + ff + 0.5) * self.res


def altura_dem_90m(lon, lat, radio_m=400, h_mosaico=None):
    """Altura de una cima leída del DEM Copernicus GLO-90 a resolución completa (el mosaico del fondo está
    promediado a ~185 m y rebaja las cimas). Si no se puede leer, usa la del mosaico."""
    try:
        import rasterio
        from rasterio.windows import from_bounds
        la_, lo_ = int(math.floor(lat)), int(math.floor(lon))
        t = "Copernicus_DSM_COG_30_%s%02d_00_%s%03d_00_DEM" % ("N" if la_ >= 0 else "S", abs(la_), "E" if lo_ >= 0 else "W", abs(lo_))
        with rasterio.open("https://copernicus-dem-90m.s3.amazonaws.com/%s/%s.tif" % (t, t)) as src:
            d = radio_m / 111320.0; dl = d / max(0.2, math.cos(math.radians(lat)))
            a = src.read(1, window=from_bounds(lon - dl, lat - d, lon + dl, lat + d, src.transform), boundless=True, fill_value=-9999)
            if (a > -1000).any():
                return int(round(float(a[a > -1000].max())))
    except Exception as e:
        _aviso("  altura a 90 m no disponible:", repr(e)[:60])
    return int(round(h_mosaico)) if h_mosaico is not None else None


def descargar_dem(caja=CAJA_RD, res=1 / 600.0, carpeta=None, progreso=None):
    """Mosaico del DEM Copernicus GLO-90 (AWS Open Data, sin clave) sobre la caja, a ~185 m.
    Las teselas que son todo mar no existen: quedan en 0."""
    cache = os.path.join(carpeta, "dem_rd_%.5f.npz" % res) if carpeta else None
    if cache and os.path.exists(cache):
        z = np.load(cache)
        if float(z["Z"].max()) > 2500:           # RD pasa de 3000 m: si no, el archivo guardado está incompleto
            return DEM(z["Z"], float(z["lon0"]), float(z["lat1"]), float(z["res"]))
        os.remove(cache)
    import rasterio
    from rasterio.windows import from_bounds
    from rasterio.enums import Resampling
    lon0, lat0, lon1, lat1 = caja
    nx, ny = int(round((lon1 - lon0) / res)), int(round((lat1 - lat0) / res))
    Z = np.zeros((ny, nx), np.float32)
    teselas = [(la, lo) for la in range(int(math.floor(lat0)), int(math.ceil(lat1)))
               for lo in range(int(math.floor(lon0)), int(math.ceil(lon1)))]
    for k, (la, lo) in enumerate(teselas):
        t = "Copernicus_DSM_COG_30_%s%02d_00_%s%03d_00_DEM" % ("N" if la >= 0 else "S", abs(la), "E" if lo >= 0 else "W", abs(lo))
        url = "https://copernicus-dem-90m.s3.amazonaws.com/%s/%s.tif" % (t, t)
        a0, b0, a1, b1 = max(lon0, lo), max(lat0, la), min(lon1, lo + 1), min(lat1, la + 1)
        if a1 <= a0 or b1 <= b0:
            continue
        c0, c1 = int(round((a0 - lon0) / res)), int(round((a1 - lon0) / res))
        f0, f1 = int(round((lat1 - b1) / res)), int(round((lat1 - b0) / res))
        if c1 <= c0 or f1 <= f0:
            continue
        for intento in range(4):
            try:
                with rasterio.open(url) as src:
                    win = from_bounds(a0, b0, a1, b1, src.transform)
                    Z[f0:f1, c0:c1] = src.read(1, window=win, out_shape=(f1 - f0, c1 - c0),
                                               resampling=Resampling.average, boundless=True, fill_value=0)
                break
            except Exception as e:
                if "404" in str(e) or "not exist" in str(e) or "No such file" in str(e):
                    break                    # tesela de mar: no existe
                if intento == 3:
                    raise RuntimeError("No se pudo bajar el relieve (DEM, tesela %s): %s. Vuelve a intentarlo."
                                       % (t, str(e)[:120]))
                time.sleep(3)
        if progreso:
            progreso((k + 1) / len(teselas), "DEM Copernicus GLO-90: tesela %d de %d" % (k + 1, len(teselas)))
    Z = np.nan_to_num(Z, nan=0.0)
    if Z.max() < 2500:
        raise RuntimeError("El relieve bajó incompleto (altura máxima %.0f m). Vuelve a intentarlo." % Z.max())
    if cache:
        np.savez_compressed(cache, Z=Z, lon0=lon0, lat1=lat1, res=res)
    return DEM(Z, lon0, lat1, res)


def paises_ne(carpeta):
    """Polígonos de RD y Haití (Natural Earth 10 m, dominio público). Devuelve {"DOM": [anillos], "HTI": [...]} o None."""
    import requests
    os.makedirs(carpeta, exist_ok=True)
    z = os.path.join(carpeta, "ne_10m_admin_0_countries.zip")
    try:
        if not os.path.exists(z):
            r = requests.get("https://naturalearth.s3.amazonaws.com/10m_cultural/ne_10m_admin_0_countries.zip", timeout=120)
            r.raise_for_status(); open(z, "wb").write(r.content)
        import shapefile
        zf = zipfile.ZipFile(z)
        base = [n[:-4] for n in zf.namelist() if n.endswith(".shp")][0]
        sf = shapefile.Reader(shp=io.BytesIO(zf.read(base + ".shp")), shx=io.BytesIO(zf.read(base + ".shx")),
                              dbf=io.BytesIO(zf.read(base + ".dbf")), encoding="latin1")
        campos = [f[0] for f in sf.fields[1:]]
        ia = campos.index("ADM0_A3")
        out = {}
        for rec, shp in zip(sf.iterRecords(), sf.iterShapes()):
            if rec[ia] in ("DOM", "HTI"):
                pts, partes = shp.points, list(shp.parts) + [len(shp.points)]
                out[rec[ia]] = [pts[partes[i]:partes[i + 1]] for i in range(len(partes) - 1)]
        return out if out else None
    except Exception as e:
        _aviso("Sin Natural Earth (costas y frontera):", repr(e)[:90])
        return None


def rasterizar(anillos, a_px, W, H, ox=0, oy=0):
    """Máscara (H, W) con los anillos rellenos (regla par-impar con PIL)."""
    im = Image.new("L", (W, H), 0)
    dr = ImageDraw.Draw(im)
    for a in anillos:
        x, y = a_px([p[0] for p in a], [p[1] for p in a])
        dr.polygon(list(zip(np.asarray(x) - ox, np.asarray(y) - oy)), fill=255)
    return np.asarray(im) > 127


def mascaras_dem(dem, paises):
    """Máscaras de tierra y de RD en la rejilla del DEM."""
    ny, nx = dem.Z.shape
    a_px = lambda lon, lat: ((np.asarray(lon) - dem.lon0) / dem.res, (dem.lat1 - np.asarray(lat)) / dem.res)
    if paises:
        rd = rasterizar(paises.get("DOM", []), a_px, nx, ny)
        ht = rasterizar(paises.get("HTI", []), a_px, nx, ny)
        tierra = rd | ht
    else:
        tierra = dem.Z != 0
        rd = tierra.copy()
        lon = dem.lon0 + (np.arange(nx) + 0.5) * dem.res
        rd[:, lon < -71.75] = False
    return tierra, rd


# ==========================================================================
# 3. Ríos sacados del DEM (acumulación de flujo D8)
# ==========================================================================
def rios_dem(dem, tierra, paso=3, umbral_km2=180.0):
    """Cauces principales: relleno de depresiones (priority flood), dirección D8 y área drenada.
    Devuelve una lista de segmentos ((lon, lat), (lon, lat), área_km2). El Lago Enriquillo (bajo el mar)
    se trata como desagüe, así que sus ríos terminan en él."""
    Z = dem.Z[::paso, ::paso].astype(np.float64)
    T = tierra[::paso, ::paso]
    ny, nx = Z.shape
    res = dem.res * paso
    lago = T & (Z < -8.0)
    salida = (~T) | lago
    F = np.where(salida, -1e9, np.inf)
    hecho = salida.copy()
    pila = []
    vec = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
    # semillas: celdas de tierra que tocan el mar o el lago
    borde = T & ~lago & ndimage.binary_dilation(salida, np.ones((3, 3), bool))
    for f, c in zip(*np.nonzero(borde)):
        F[f, c] = Z[f, c]; hecho[f, c] = True
        heapq.heappush(pila, (Z[f, c], f, c))
    eps = 1e-3
    while pila:
        z, f, c = heapq.heappop(pila)
        for df, dc in vec:
            g, d = f + df, c + dc
            if 0 <= g < ny and 0 <= d < nx and not hecho[g, d]:
                hecho[g, d] = True
                F[g, d] = max(Z[g, d], z + eps)
                heapq.heappush(pila, (F[g, d], g, d))
    F[~np.isfinite(F)] = -1e9
    # dirección D8 hacia el vecino más bajo (relleno)
    Fp = np.pad(F, 1, constant_values=-1e9)
    mejor = np.full((ny, nx), -1, np.int64); mejor_dz = np.zeros((ny, nx))
    for k, (df, dc) in enumerate(vec):
        dist = math.hypot(df, dc)
        dz = (F - Fp[1 + df:1 + df + ny, 1 + dc:1 + dc + nx]) / dist
        m = dz > mejor_dz
        mejor[m] = k; mejor_dz[m] = dz[m]
    area_celda = (res * 111.32) ** 2 * math.cos(math.radians(18.8))
    acc = np.where(T & ~lago, area_celda, 0.0)
    orden = np.argsort(-F, axis=None)
    vf = np.array([v[0] for v in vec]); vc = np.array([v[1] for v in vec])
    accf = acc.ravel(); mejf = mejor.ravel()
    for i in orden:
        k = mejf[i]
        if k < 0 or accf[i] == 0:
            continue
        f, c = divmod(int(i), nx)
        g, d = f + vf[k], c + vc[k]
        if 0 <= g < ny and 0 <= d < nx:
            accf[g * nx + d] += accf[i]
    acc = accf.reshape(ny, nx)
    segs = []
    ff, cc = np.nonzero((acc >= umbral_km2) & T & ~lago & (mejor >= 0))
    for f, c in zip(ff, cc):
        k = mejor[f, c]; g, d = f + vf[k], c + vc[k]
        if not (0 <= g < ny and 0 <= d < nx):
            continue
        p = (dem.lon0 + (c + 0.5) * res, dem.lat1 - (f + 0.5) * res)
        q = (dem.lon0 + (d + 0.5) * res, dem.lat1 - (g + 0.5) * res)
        segs.append((p, q, float(acc[f, c])))
    return {"segmentos": segs, "acc": acc, "res": res, "lon0": dem.lon0, "lat1": dem.lat1}


def cauce_cercano(rios, lon, lat, radio_km=10.0, minimo_km2=500.0):
    """Punto del cauce más caudaloso cerca de (lon, lat), para poner el nombre del río sobre él."""
    acc, res = rios["acc"], rios["res"]
    c0 = int((lon - rios["lon0"]) / res); f0 = int((rios["lat1"] - lat) / res)
    r = int(radio_km / 111.32 / res) + 1
    f1, f2 = max(0, f0 - r), min(acc.shape[0], f0 + r + 1)
    c1, c2 = max(0, c0 - r), min(acc.shape[1], c0 + r + 1)
    sub = acc[f1:f2, c1:c2]
    if sub.size == 0 or sub.max() < minimo_km2:
        return None
    k = int(np.argmax(sub)); ff, cc = divmod(k, sub.shape[1])
    return rios["lon0"] + (c1 + cc + 0.5) * res, rios["lat1"] - (f1 + ff + 0.5) * res, float(sub.max())


# ==========================================================================
# 4. Fondo: relieve gris, mar azul oscuro, Haití atenuado
# ==========================================================================
MAR = np.array([9, 20, 36], np.float32) / 255.0


def fondo(W, H, mapa, dem, paises, haiti=0.55):
    """Imagen RGB float (H, W, 3) del cuadro completo y máscaras (tierra, rd) en píxeles del mapa."""
    bg = np.empty((H, W, 3), np.float32); bg[:] = MAR
    yy = np.linspace(0, 1, H)[:, None, None]
    bg *= (0.92 + 0.16 * yy)                         # degradado suave hacia abajo
    lon, lat = mapa.rejilla()
    z = dem.muestrear(lon, lat)
    if paises:
        rd = rasterizar(paises.get("DOM", []), mapa.a_px, mapa.w, mapa.h, mapa.x, mapa.y)
        ht = rasterizar(paises.get("HTI", []), mapa.a_px, mapa.w, mapa.h, mapa.x, mapa.y)
        tierra = rd | ht
    else:
        tierra = z != 0
        rd = tierra & (lon > -71.75)
    # sombreado (luz del noroeste)
    px_m = mapa.km_px * 1000.0
    zz = ndimage.gaussian_filter(z, 0.6)
    gy, gx = np.gradient(zz, px_m)
    exag = 2.2
    pend = np.arctan(exag * np.hypot(gx, gy))
    asp = np.arctan2(-gx, gy)
    az, alt = math.radians(315), math.radians(42)
    som = np.sin(alt) * np.cos(pend) + np.cos(alt) * np.sin(pend) * np.cos(az - asp)
    som = np.clip(som, 0, 1)
    alto = np.clip(z / 2600.0, 0, 1)
    gris = 0.17 + 0.44 * som + 0.10 * alto
    gris = ndimage.gaussian_filter(gris, 0.4)
    tierra_rgb = np.stack([gris * 0.98, gris * 0.99, gris * 1.03], -1)
    lago = tierra & (z < -8.0)                      # Lago Enriquillo (bajo el nivel del mar)
    tierra = tierra & ~lago
    f = np.where(rd, 1.0, haiti)[..., None]
    sub = bg[mapa.y:mapa.y + mapa.h, mapa.x:mapa.x + mapa.w]
    t = tierra[..., None].astype(np.float32)
    t = ndimage.gaussian_filter(t[..., 0], 0.7)[..., None]       # costa suave
    mezcla = sub * (1 - t) + tierra_rgb * f * t
    lagos = ndimage.gaussian_filter(lago.astype(np.float32), 0.7)[..., None]
    mezcla = mezcla * (1 - lagos) + (MAR * 1.5) * lagos
    bg[mapa.y:mapa.y + mapa.h, mapa.x:mapa.x + mapa.w] = mezcla
    ht_px = (ht & ~rd) if paises else (z != 0) & ~rd
    return np.clip(bg, 0, 1), tierra, {"rd": rd & ~lago, "haiti": ht_px}


def segmentos_costa(paises, mapa):
    out = []
    for k in ("DOM", "HTI"):
        for a in (paises or {}).get(k, []):
            x, y = mapa.a_px([p[0] for p in a], [p[1] for p in a])
            out.append(list(zip(np.asarray(x), np.asarray(y))))
    return out


# ==========================================================================
# 5. GBIF: registros en RD y esfuerzo mensual
# ==========================================================================
_SESION = None


def _get(url, params, tries=6, timeout=90):
    import requests
    global _SESION
    if _SESION is None:
        _SESION = requests.Session()
        _SESION.headers["User-Agent"] = "aves-dentro-rd-colab/1.0"
    ultimo = ""
    for k in range(tries):
        try:
            r = _SESION.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return r.json()
            ultimo = "HTTP %d" % r.status_code
            if r.status_code in (400, 404):
                break
        except Exception as e:
            ultimo = type(e).__name__
        time.sleep(min(30, 2 ** (k + 1)))
    raise RuntimeError("El servidor no respondió (%s): %s" % (ultimo, url))


def taxon_key(cientifico):
    j = _get("https://api.gbif.org/v1/species/match", {"name": cientifico, "kingdom": "Animalia"})
    if not j.get("usageKey"):
        raise ValueError("GBIF no reconoce el nombre «%s»." % cientifico)
    return int(j.get("acceptedUsageKey") or j["usageKey"])


def descargar_gbif(cientifico, anio_ini=2000, anio_fin=2025, pais="DO", maximo=60000, progreso=None):
    """Todos los registros de la especie en el país (observaciones con coordenadas, sin problemas
    geoespaciales), página por página. Devuelve dict con lon, lat, doy, mes, anio."""
    from concurrent.futures import ThreadPoolExecutor
    key = taxon_key(cientifico)
    base = {"taxonKey": key, "country": pais, "hasCoordinate": "true", "hasGeospatialIssue": "false",
            "year": "%d,%d" % (anio_ini, anio_fin), "occurrenceStatus": "PRESENT", "limit": 300}
    j0 = _get("https://api.gbif.org/v1/occurrence/search", dict(base, offset=0))
    total = min(int(j0.get("count", 0)), maximo)
    if total == 0:
        raise ValueError("GBIF no tiene registros de %s en %s entre %d y %d." % (cientifico, pais, anio_ini, anio_fin))
    offsets = list(range(300, total, 300))
    resultados = [j0.get("results", [])]
    hechos = [1]

    def pagina(off):
        try:
            return _get("https://api.gbif.org/v1/occurrence/search", dict(base, offset=off)).get("results", [])
        except Exception:
            return None                      # se vuelve a pedir al final

    with ThreadPoolExecutor(6) as ex:
        for r in ex.map(pagina, offsets):
            resultados.append(r); hechos[0] += 1
            if progreso:
                progreso(hechos[0] / max(1, len(offsets) + 1), "GBIF: %d de %d registros" % (min(hechos[0] * 300, total), total))
    faltan = [i for i, r in enumerate(resultados) if r is None]
    for i in faltan:
        resultados[i] = pagina(offsets[i - 1])
    faltan = [i for i, r in enumerate(resultados) if r is None]
    if faltan:
        raise RuntimeError("GBIF no entregó %d de %d páginas de %s; no se guarda nada incompleto. Vuelve a intentarlo."
                           % (len(faltan), len(resultados), cientifico))
    lon, lat, doy, mes, anio = [], [], [], [], []
    for res in resultados:
        for o in res:
            x, y, m, d, a = o.get("decimalLongitude"), o.get("decimalLatitude"), o.get("month"), o.get("day"), o.get("year")
            if x is None or y is None or not m:
                continue
            u = o.get("coordinateUncertaintyInMeters")
            if u is not None and u > 10000:
                continue
            d = d or 15
            try:
                dd = dt.date(2021, int(m), min(int(d), 28 if int(m) == 2 else 30)).timetuple().tm_yday
            except Exception:
                continue
            lon.append(x); lat.append(y); doy.append(dd); mes.append(int(m)); anio.append(a or 0)
    return {"lon": np.array(lon, float), "lat": np.array(lat, float), "doy": np.array(doy, int),
            "mes": np.array(mes, int), "anio": np.array(anio, int), "cientifico": cientifico,
            "anios": (anio_ini, anio_fin), "consultado": dt.date.today().isoformat(), "pais": pais}


def esfuerzo_mensual(anio_ini=2000, anio_fin=2025, pais="DO"):
    """Registros de todas las aves (clase Aves, clave 212) por mes en el país: mide cuánta gente observa."""
    try:
        j = _get("https://api.gbif.org/v1/occurrence/search",
                 {"taxonKey": 212, "country": pais, "year": "%d,%d" % (anio_ini, anio_fin), "limit": 0,
                  "facet": "month", "facetLimit": 12})
        cuenta = {int(c["name"]): int(c["count"]) for c in j["facets"][0]["counts"]}
        return [max(1, cuenta.get(m, 1)) for m in range(1, 13)], "GBIF"
    except Exception as e:
        _aviso("Sin el esfuerzo de GBIF (%s): uso los totales guardados de todos los años." % e)
        return list(ESFUERZO_RESPALDO), "respaldo"


def _varint(b, i):
    r = k = 0
    while True:
        x = b[i]; i += 1
        r |= (x & 127) << k; k += 7
        if x < 128:
            return r, i


def _campos(b):
    """Campos (número, valor) de un mensaje protobuf."""
    i = 0
    while i < len(b):
        t, i = _varint(b, i)
        n, w = t >> 3, t & 7
        if w == 0:
            v, i = _varint(b, i)
        elif w == 2:
            l, i = _varint(b, i); v = b[i:i + l]; i += l
        elif w in (1, 5):
            l = 8 if w == 1 else 4; v = b[i:i + l]; i += l
        else:
            raise ValueError("tesela no válida")
        yield n, v


def _celdas_mvt(b):
    """[(x, y, total)] de una tesela de densidad de GBIF (centro de cada cuadrito, de 0 a 1 en la tesela)."""
    def empaquetados(v):
        out, i = [], 0
        while i < len(v):
            x, i = _varint(v, i); out.append(x)
        return out
    zz = lambda n: (n >> 1) ^ -(n & 1)
    sal = []
    for n, capa in _campos(b):
        if n != 3:
            continue
        claves, valores, feats, ext = [], [], [], 4096
        for m, v in _campos(capa):
            if m == 2: feats.append(v)
            elif m == 3: claves.append(bytes(v).decode())
            elif m == 4: valores.append(next((zz(x) if q == 6 else x for q, x in _campos(v) if q in (4, 5, 6)), None))
            elif m == 5: ext = v
        for f in feats:
            c = dict(_campos(f))
            tg = empaquetados(c.get(2, b"")); g = empaquetados(c.get(4, b""))
            total = next((valores[tg[k + 1]] for k in range(0, len(tg), 2) if claves[tg[k]] == "total"), None)
            if not total or len(g) < 3:
                continue
            xs, ys, x, y, i = [], [], 0, 0, 0
            while i < len(g):
                op, rep = g[i] & 7, g[i] >> 3; i += 1
                if op == 7:
                    continue
                for _ in range(rep):
                    x += zz(g[i]); y += zz(g[i + 1]); i += 2; xs.append(x); ys.append(y)
            px, py = (min(xs) + max(xs)) / 2.0 / ext, (min(ys) + max(ys)) / 2.0 / ext
            if 0 <= px < 1 and 0 <= py < 1:       # los de fuera son el margen de la tesela vecina
                sal.append((px, py, total))
    return sal


def esfuerzo_mapa(anio_ini=2000, anio_fin=2025, pais="DO", carpeta=None, progreso=None):
    """Dónde se observa: reportes de todas las aves por cuadrito (~0,6 km) y mes, de los mapas de densidad de GBIF.
    Devuelve dict con lon, lat, mes, n; o None si GBIF no responde completo."""
    import requests
    from concurrent.futures import ThreadPoolExecutor
    ruta = os.path.join(carpeta, "esfuerzo_%s_%d_%d.npz" % (pais, anio_ini, anio_fin)) if carpeta else None
    if ruta and os.path.exists(ruta):
        z = np.load(ruta); return {k: z[k] for k in ("lon", "lat", "mes", "n")}
    G = 180 / 64.0
    c = CAJA_RD
    pedidos = [(m, x, y) for m in range(1, 13)
               for x in range(int((180 + c[0]) / G), int((180 + c[2]) / G) + 1)
               for y in range(int((90 - c[3]) / G), int((90 - c[1]) / G) + 1)]

    def uno(q):
        m, x, y = q
        for k in range(5):
            try:
                r = requests.get("https://api.gbif.org/v2/map/occurrence/adhoc/6/%d/%d.mvt" % (x, y), timeout=90,
                                 params={"srs": "EPSG:4326", "taxonKey": 212, "country": pais, "month": m,
                                         "year": "%d,%d" % (anio_ini, anio_fin), "bin": "square", "squareSize": 8})
                if r.status_code == 204 or (r.status_code == 200 and not r.content):
                    return []
                if r.status_code == 200:
                    return [(-180 + (x + a) * G, 90 - (y + b) * G, m, t) for a, b, t in _celdas_mvt(r.content)]
            except requests.RequestException:
                pass
            time.sleep(2 ** k)
        raise RuntimeError("tesela sin respuesta")
    try:
        filas = []
        with ThreadPoolExecutor(6) as ex:
            for k, r in enumerate(ex.map(uno, pedidos)):
                filas += r
                if progreso:
                    progreso((k + 1) / len(pedidos), "GBIF: dónde se observa, %d de %d" % (k + 1, len(pedidos)))
        if not filas:
            raise RuntimeError("sin datos")
        a = np.array(filas, float)
    except Exception as e:
        _aviso("Sin el mapa de esfuerzo de GBIF (%s): el mapa y las alturas quedan SIN corregir." % e)
        return None
    d = {"lon": a[:, 0], "lat": a[:, 1], "mes": a[:, 2].astype(int), "n": a[:, 3]}
    if ruta:
        np.savez_compressed(ruta, **d)
    return d


def guardar_datos(d, ruta):
    np.savez_compressed(ruta, lon=d["lon"], lat=d["lat"], doy=d["doy"], mes=d["mes"], anio=d["anio"],
                        meta=json.dumps({k: d[k] for k in ("cientifico", "anios", "consultado", "pais")}))


def cargar_datos(ruta):
    z = np.load(ruta, allow_pickle=False)
    d = {k: z[k] for k in ("lon", "lat", "doy", "mes", "anio")}
    d.update(json.loads(str(z["meta"])))
    return d


def limpiar_datos(d, caja=CAJA_RD):
    lon, lat = np.asarray(d["lon"], float), np.asarray(d["lat"], float)
    ok = np.isfinite(lon) & np.isfinite(lat) & (lon > caja[0]) & (lon < caja[2]) & (lat > caja[1]) & (lat < caja[3])
    q = dict(d)
    for k in ("lon", "lat", "doy", "mes", "anio"):
        if k in d:
            q[k] = np.asarray(d[k])[ok]
    q["quitados"] = int((~ok).sum())
    return q


# ==========================================================================
# 6. Presencia relativa, densidades y trayectorias
# ==========================================================================
def presencia_mensual(datos, esfuerzo):
    """Registros de la especie / registros de todas las aves, por mes, normalizado a 1 en el mes más alto."""
    n = np.bincount(np.asarray(datos["mes"]) - 1, minlength=12)[:12].astype(float)
    r = n / np.asarray(esfuerzo, float)
    return r / max(r.max(), 1e-12), n


def a_semanas(mensual):
    """De 12 valores (a mitad de mes) a 52 semanas, interpolando en ciclo."""
    x = np.r_[MES_DIA - 365, MES_DIA, MES_DIA + 365]
    y = np.r_[mensual, mensual, mensual]
    dias = np.arange(52) * 7 + 4
    return np.interp(dias, x, y)


def abundancia_semanal(presencia12, tipo, usar=True):
    """Fracción de aves presentes cada semana (0..1). Residentes: siempre 1 (las variaciones de los reportes
    de un residente son sobre todo de cuánto canta y se deja ver)."""
    if tipo not in ("verano", "invierno") or not usar:
        return np.ones(52)
    a = a_semanas(presencia12)
    a = ndimage.gaussian_filter1d(a, 1.0, mode="wrap")
    return np.clip(a / max(a.max(), 1e-9), 0, 1)


def semana_de(doy):
    return np.clip(((np.asarray(doy) - 1) / 7.0).astype(int), 0, 51)


def densidades_semanales(datos, mapa, rd_px, celda_px=18, sigma_celdas=1.2,
                         semanas_suavizado=(1, 2, 3, 4, 3, 2, 1), esfuerzo=None):
    """Rejilla (52, ny, nx) sobre el mapa, cada semana suma 1. Las semanas con pocos registros
    se mezclan con la distribución de todo el año (pesada por registros), para no inventar saltos.
    Con `esfuerzo` (esfuerzo_mapa) cada celda se divide entre los reportes de todas las aves de esas fechas,
    para que un sitio no brille solo porque va más gente. Fuera de RD la densidad es 0."""
    px, py = mapa.a_px(datos["lon"], datos["lat"])
    px = px - mapa.x; py = py - mapa.y
    sem = semana_de(datos["doy"])
    nx = int(math.ceil(mapa.w / celda_px)); ny = int(math.ceil(mapa.h / celda_px))
    ix = np.floor(px / celda_px).astype(int); iy = np.floor(py / celda_px).astype(int)
    ok = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
    if ok.sum() < 30:
        raise ValueError("Solo %d registros caen dentro del mapa de RD." % int(ok.sum()))
    D = np.zeros((52, ny, nx))
    np.add.at(D, (sem[ok], iy[ok], ix[ok]), 1.0)
    w = np.array(semanas_suavizado, float); r = len(w) // 2
    Dt = np.zeros_like(D)
    for k, wk in enumerate(w):
        Dt += wk * np.roll(D, k - r, axis=0)
    conteo = Dt.sum(axis=(1, 2))
    anual = ndimage.gaussian_filter(D.sum(0), sigma_celdas)
    for s in range(52):
        Dt[s] = ndimage.gaussian_filter(Dt[s], sigma_celdas)
    # parte de cada celda que es de RD (0 en Haití y en mar abierto)
    lleno = np.zeros((ny * celda_px, nx * celda_px))
    lleno[:mapa.h, :mapa.w] = rd_px[:ny * celda_px, :nx * celda_px]
    t = lleno.reshape(ny, celda_px, nx, celda_px).mean(axis=(1, 3))
    peso_tierra = np.where(t > 0.03, np.clip(t * 1.4, 0.15, 1), 0)
    if esfuerzo is not None:
        ex, ey = mapa.a_px(esfuerzo["lon"], esfuerzo["lat"])
        jx = np.floor((ex - mapa.x) / celda_px).astype(int); jy = np.floor((ey - mapa.y) / celda_px).astype(int)
        v = (jx >= 0) & (jx < nx) & (jy >= 0) & (jy < ny)
        E = np.zeros((12, ny, nx))
        np.add.at(E, (esfuerzo["mes"][v] - 1, jy[v], jx[v]), esfuerzo["n"][v])
        E = np.stack([ndimage.gaussian_filter(e, sigma_celdas) for e in E])
        # E0: esfuerzo medio de una celda; evita que un reporte suelto en un sitio casi sin visitas domine el mapa
        x12 = np.r_[MES_DIA - 365, MES_DIA, MES_DIA + 365]
        for s in range(52):
            dia = s * 7 + 4
            k = int(np.searchsorted(x12, dia)) - 1; f = (dia - x12[k]) / (x12[k + 1] - x12[k])
            Es = (1 - f) * E[k % 12] + f * E[(k + 1) % 12]
            Dt[s] /= Es + Es[t > 0.03].mean()
        Ea = E.sum(0)
        anual /= Ea + Ea[t > 0.03].mean()
    anual *= peso_tierra
    anual /= max(anual.sum(), 1e-12)
    ref = np.median(conteo[conteo > 0]) if (conteo > 0).any() else 1
    for s in range(52):
        Dt[s] *= peso_tierra
        sm = Dt[s].sum()
        Dt[s] = Dt[s] / sm if sm > 0 else 0
        a = min(1.0, conteo[s] / (0.6 * ref)) if ref > 0 else 0
        Dt[s] = a * Dt[s] + (1 - a) * anual
        m = Dt[s].max()
        if m > 0:                                   # quita la neblina de celdas casi vacías
            Dt[s][Dt[s] < m * 0.02] = 0
    Dt /= np.maximum(Dt.sum(axis=(1, 2), keepdims=True), 1e-12)
    return {"D": Dt, "celda": celda_px, "conteo": conteo, "nx": nx, "ny": ny}


def _lse(X, axis):
    m = X.max(axis=axis, keepdims=True)
    return (m + np.log(np.exp(X - m).sum(axis=axis, keepdims=True))).squeeze(axis)


def _sinkhorn(a, b, C, eps, iters=80):
    """Transporte óptimo entrópico en dominio logarítmico (float32 para ir rápido)."""
    loga, logb = np.log(a + 1e-30).astype(np.float32), np.log(b + 1e-30).astype(np.float32)
    f = np.zeros(len(a), np.float32); g = np.zeros(len(b), np.float32)
    M = (-C / eps).astype(np.float32)
    for _ in range(iters):
        f = loga - _lse(M + g[None, :], 1)
        g = logb - _lse(M + f[:, None], 0)
    return np.exp(M + f[:, None] + g[None, :]).astype(np.float64)


def _a_zona(p, centro, zona, mapa):
    """Acerca al centro de su celda los puntos que caen fuera de `zona` y, si no basta, los lleva a su píxel más cercano."""
    def fuera(q):
        x = np.clip((q[:, 0] - mapa.x).astype(int), 0, mapa.w - 1); y = np.clip((q[:, 1] - mapa.y).astype(int), 0, mapa.h - 1)
        return ~zona["m"][y, x], y, x
    p = p.copy()
    d = p - centro
    for k in (0.6, 0.3, 0.0):
        f, y, x = fuera(p)
        if not f.any():
            return p
        p[f] = centro[f] + d[f] * k
    f, y, x = fuera(p)
    p[f] = np.c_[zona["ix"][y[f], x[f]] + mapa.x + 0.5, zona["iy"][y[f], x[f]] + mapa.y + 0.5]
    return p


def trayectorias(dens, mapa, n=5000, semana_ini=0, max_celdas=700, eps=0.006, semilla=2, progreso=None, zona_px=None):
    """Posiciones (53, n, 2) en píxeles del cuadro, una por semana (transporte óptimo entre semanas).
    Cada ave se sortea con la condición de volver a su celda de partida: pos[52] == pos[0] y el video cierra el ciclo.
    `zona_px`: máscara donde pueden estar las aves (RD)."""
    rng = np.random.default_rng(semilla)
    D, c, nx = dens["D"], dens["celda"], dens["nx"]
    escala = 400.0 / c
    zona = None
    if zona_px is not None:
        iy, ix = ndimage.distance_transform_edt(~zona_px, return_distances=False, return_indices=True)
        zona = {"m": zona_px, "iy": iy, "ix": ix}

    def soporte(s):
        v = D[s].ravel(); idx = np.flatnonzero(v > 0)
        if len(idx) > max_celdas:
            idx = np.sort(idx[np.argsort(v[idx])[::-1][:max_celdas]])
        p = v[idx] / v[idx].sum()
        yy, xx = np.divmod(idx, nx)
        return p, np.c_[xx, yy].astype(float)

    semanas = [(semana_ini + k) % 52 for k in range(53)]
    sop = [soporte(s) for s in semanas]
    def limpia(m):
        m[m < 1e-15] = 0                                 # los números diminutos frenan mucho las multiplicaciones
        return m

    # matrices de paso de una semana a la siguiente
    P = []
    for k in range(52):
        (pa, xa), (pb, xb) = sop[k], sop[k + 1]
        d2 = ((xa[:, None, :] - xb[None, :, :]) ** 2).sum(-1) / escala ** 2
        M = _sinkhorn(pa, pb, d2, eps)
        P.append(limpia((M / np.maximum(M.sum(1, keepdims=True), 1e-300)).astype(np.float32)))
        if progreso and k % 4 == 0:
            progreso((k + 1) / 52.0)
    # Cada ave debe volver a su celda x0 en la semana 52. V[k][x, x0] mide lo probable que es lograrlo desde x en la
    # semana k. Exigirlo cambia un poco el reparto de las semanas intermedias; phi[k] lo corrige por iteraciones
    # hasta que cada semana vuelve a tener su densidad.
    p0 = sop[0][0].astype(np.float32)
    phi = [np.ones(len(q[0]), np.float32) for q in sop]
    V = [None] * 53

    def atras():
        V[52] = np.eye(len(p0), dtype=np.float32)
        for k in range(51, -1, -1):
            v = P[k] @ (phi[k + 1][:, None] * V[k + 1])
            V[k] = limpia(v / np.maximum(v.max(0, keepdims=True), 1e-30))

    def adelante(corrige):
        """Reparto de cada semana con las condiciones puestas; devuelve su diferencia media con la densidad (0 a 1)."""
        A = np.eye(len(p0), dtype=np.float32)            # A[x0, x]: aves que salieron de x0 y van por x
        dif = 0.0
        for k in range(1, 52):
            A = (A @ P[k - 1]) * phi[k]
            q = A * V[k].T
            q = p0 @ (q / np.maximum(q.sum(1, keepdims=True), 1e-30))
            dif += 0.5 * np.abs(q - sop[k][0]).sum() / 51
            if corrige:
                r = np.clip(sop[k][0] / np.maximum(q, 1e-9), 0.05, 20).astype(np.float32)
                phi[k] = phi[k] * r / (phi[k] * r).max()
                A *= r
            A = limpia(A / np.maximum(A.max(1, keepdims=True), 1e-30))
        return dif

    # no siempre mejora en cada vuelta (hay grupos de sitios sin paso entre ellos): se guarda la mejor
    mejor = (np.inf, None)
    for vuelta in range(5):
        atras()
        dif = adelante(False)
        if dif < mejor[0]:
            mejor = (dif, [q.copy() for q in phi])
        if vuelta < 4:
            adelante(True)
    phi = mejor[1]
    atras()
    cel0 = rng.choice(len(p0), size=n, p=sop[0][0])
    cel = cel0.copy()
    off = np.clip(rng.normal(0, 0.40, size=(n, 2)), -1.0, 1.0)
    vaiven = rng.uniform(0, 2 * math.pi, size=(n, 2))        # para que las que van juntas no dibujen líneas paralelas
    pos = np.zeros((53, n, 2), np.float32)
    org = np.array([mapa.x, mapa.y], float)

    def poner(k, cel):
        centro = (sop[k][1][cel] + 0.5) * c + org
        q = centro + (off + 0.3 * np.sin(2 * math.pi * k / 52 * np.array([5, 7]) + vaiven)) * c
        return _a_zona(q, centro, zona, mapa) if zona else q

    pos[0] = poner(0, cel)
    for k in range(51):
        w = P[k][cel] * phi[k + 1] * V[k + 1][:, cel0].T
        cdf = np.cumsum(w, axis=1, dtype=np.float64)
        u = rng.random(n)[:, None] * cdf[:, -1:]
        cel = np.minimum((cdf <= u).sum(1), w.shape[1] - 1)
        pos[k + 1] = poner(k + 1, cel)
    pos[52] = pos[0]
    return {"pos": pos, "semanas": semanas, "diferencia": float(mejor[0])}


def _catmull(p0, p1, p2, p3, t):
    t2, t3 = t * t, t * t * t
    return 0.5 * ((2 * p1) + (-p0 + p2) * t + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t2 + (-p0 + 3 * p1 - 3 * p2 + p3) * t3)


def posicion_en(tray, s, fase, amp=1.6):
    """Posición en el tiempo s (semanas). Es cíclica: s y s + 52 dan lo mismo."""
    P = tray["pos"]
    s = s % 52.0
    i = int(np.floor(s)); t = s - i
    p = [P[j % 52] for j in (i - 1, i, i + 1, i + 2)]
    xy = _catmull(p[0], p[1], p[2], p[3], t)
    w = 2 * math.pi / 52.0
    return xy + amp * np.c_[np.sin(s * 52 * w + fase[:, 0]), np.cos(s * 42 * w + fase[:, 1])]


BANDAS_ALT = np.array([-500, 100, 300, 600, 900, 1200, 1500, 1900, 3300], float)


def _cuantiles(z, w, qs):
    o = np.argsort(z); z, w = z[o], w[o]
    c = (np.cumsum(w) - 0.5 * w) / w.sum()
    return np.interp(qs, c, z)


def altitud_mensual(datos, dem, esfuerzo=None, rd_dem=None, minimo=20, n_boot=300):
    """Mediana y cuartiles de la altura (m, del DEM) de los registros, por mes (cada mes con sus dos vecinos,
    pesos 1-2-1). NaN si hay menos de `minimo` registros. Con `esfuerzo`, cada registro pesa
    (superficie de su franja de altura en RD) / (reportes de todas las aves en esa franja y mes): lo que se
    esperaría si se observara por igual en toda RD. `cambio`: diferencia jun-ago menos dic-feb con su
    intervalo del 95 % (remuestreo por sitios)."""
    z = np.maximum(dem.muestrear(datos["lon"], datos["lat"]), 0)
    mes = np.asarray(datos["mes"])
    banda = np.clip(np.digitize(z, BANDAS_ALT) - 1, 0, 7)
    H = None
    if esfuerzo is not None and rd_dem is not None:
        # la franja de cada registro es la de su cuadrito de esfuerzo: así registro y esfuerzo se comparan en el mismo sitio
        ze = dem.muestrear(esfuerzo["lon"], esfuerzo["lat"])
        k = math.cos(math.radians(CENTRO_RD[1]))
        cerca = cKDTree(np.c_[esfuerzo["lon"] * k, esfuerzo["lat"]]).query(np.c_[np.asarray(datos["lon"]) * k, datos["lat"]])[1]
        banda = np.clip(np.digitize(ze[cerca], BANDAS_ALT) - 1, 0, 7)
        H = np.zeros((12, 8))
        np.add.at(H, (esfuerzo["mes"] - 1, np.clip(np.digitize(ze, BANDAS_ALT) - 1, 0, 7)), esfuerzo["n"])
        area = np.histogram(dem.Z[rd_dem], BANDAS_ALT)[0].astype(float)

    def pesos(meses, pm):
        """Peso de cada registro para un grupo de meses."""
        w = np.zeros(len(z))
        for m, q in zip(meses, pm):
            w[mes == m + 1] = q
        if H is not None:
            ef = sum(q * H[m] for m, q in zip(meses, pm))
            # el 2 % de la superficie se suma al esfuerzo: limita el peso de las franjas casi sin visitas
            a = area / area.sum()
            w = w * (a / (ef / ef.sum() + 0.02 * a))[banda]
        return w

    med, q1, q3, n, cruda = (np.full(12, np.nan) for _ in range(5))
    for m in range(12):
        n[m] = (mes == m + 1).sum()
        if n[m] >= 8:
            cruda[m] = np.median(z[mes == m + 1])
        w = pesos([(m - 1) % 12, m, (m + 1) % 12], [1, 2, 1]); i = w > 0
        if i.sum() >= minimo and n[m] >= 5:
            med[m], q1[m], q3[m] = _cuantiles(z[i], w[i], [0.5, 0.25, 0.75])
    cambio = None
    wi, wv = pesos([11, 0, 1], [1, 1, 1]), pesos([5, 6, 7], [1, 1, 1])
    if (wi > 0).sum() >= 30 and (wv > 0).sum() >= 30:
        dif = lambda a, b: _cuantiles(z[b > 0], b[b > 0], 0.5) - _cuantiles(z[a > 0], a[a > 0], 0.5)
        sit = np.unique(np.c_[datos["lon"], datos["lat"]].round(2), axis=0, return_inverse=True)[1].ravel()
        rng = np.random.default_rng(0); B = []
        for _ in range(n_boot):
            k = np.bincount(rng.integers(0, sit.max() + 1, sit.max() + 1), minlength=sit.max() + 1)[sit]
            if ((wi * k) > 0).any() and ((wv * k) > 0).any():
                B.append(dif(wi * k, wv * k))
        cambio = {"dif": float(dif(wi, wv)), "ic": [float(v) for v in np.percentile(B, [2.5, 97.5])],
                  "invierno": float(_cuantiles(z[wi > 0], wi[wi > 0], 0.5)), "verano": float(_cuantiles(z[wv > 0], wv[wv > 0], 0.5))}
    return {"mediana": med, "q1": q1, "q3": q3, "n": n, "z": z, "cruda": cruda, "corregida": H is not None, "cambio": cambio}


# ==========================================================================
# 7. Capas: pueblos, picos, montañas y ríos (GeoNames: nombre y posición; alturas del DEM)
# ==========================================================================
_FC_PICO = {"MT", "PK", "PKS", "HLL"}
_FC_SIERRA = {"MTS", "RDGE"}


def geonames(carpeta, pais="DO"):
    import requests
    f = os.path.join(carpeta, "%s.txt" % pais)
    if not os.path.exists(f):
        try:
            r = requests.get("https://download.geonames.org/export/dump/%s.zip" % pais, timeout=120)
            r.raise_for_status()
            open(f, "wb").write(zipfile.ZipFile(io.BytesIO(r.content)).read("%s.txt" % pais))
        except Exception as e:
            _aviso("Sin GeoNames (%s): uso la lista de respaldo." % repr(e)[:70]); return None
    return [r for r in csv.reader(open(f, encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE) if len(r) > 14]


def _lejos(lista, lon, lat, km):
    return all(math.hypot((lon - a) * 105.4, (lat - b) * 110.6) > km for _, a, b, *_ in lista)


def reunir_capas(carpeta, dem, rios, mapa, n_pueblos=14, n_picos=6):
    """Devuelve dict con pueblos [(nombre, lon, lat)], picos [(nombre, lon, lat, altura_dem)],
    montanas [(nombre, lon, lat)], rios [(nombre, lon, lat)]. Fuente de nombres: GeoNames o respaldo."""
    filas = geonames(carpeta) if carpeta else None
    dentro = lambda lo, la: mapa.lon0 + 0.05 < lo < mapa.lon1 - 0.05 and mapa.lat0 + 0.05 < la < mapa.lat1 - 0.05
    pueblos, picos_c, montanas = [], [], []
    if filas:
        for r in filas:
            try:
                lo, la, pop = float(r[5]), float(r[4]), int(r[14] or 0)
            except ValueError:
                continue
            nom, fc, code = r[1].strip(), r[6], r[7]
            if not nom or not dentro(lo, la):
                continue
            if fc == "P" and (pop > 0 or code in ("PPLA", "PPLC", "PPLA2")):
                pueblos.append((nom, lo, la, pop + (10 ** 6 if code in ("PPLC",) else 0) + (2 * 10 ** 5 if code == "PPLA" else 0)))
            elif fc == "T" and code in _FC_PICO:
                picos_c.append((nom, lo, la))
            elif fc == "T" and code in _FC_SIERRA and nom.split()[0] in ("Cordillera", "Sierra"):
                montanas.append((nom, lo, la))
        fuente = "GeoNames y lista propia"
    else:
        pueblos = [(n, lo, la, p) for n, la, lo, p in PUEBLOS_RESPALDO]
        fuente = "lista propia"
    rios_c = [(n, lo, la) for n, la, lo in RIOS_RESPALDO]    # ríos principales: el punto se ajusta a su cauce del DEM
    # pueblos: los más poblados, separados
    pueblos.sort(key=lambda t: -t[3])
    P = []
    for n, lo, la, p in pueblos:
        if _lejos(P, lo, la, 22):
            P.append((n, lo, la))
        if len(P) >= n_pueblos:
            break
    # picos: primero los principales, luego los más altos de GeoNames; la altura es la máxima del DEM cerca del punto
    picos = []
    for grupo, radio in (([(n, lo, la) for n, la, lo in PICOS_RESPALDO], 4.0), (picos_c, 1.5)):
        K = []
        for n, lo, la in grupo:
            h, lo2, la2 = dem.maximo_cerca(lo, la, radio)
            if h is not None and h > 300 and dentro(lo2, la2):
                K.append((n, lo2, la2, h))
        for t in sorted(K, key=lambda t: -t[3]):
            if len(picos) < n_picos and _lejos(picos, t[1], t[2], 18):
                picos.append(t)
    # altura final de cada pico elegido: máximo del DEM a resolución completa (90 m) a menos de 400 m de la cima
    picos = [(n, lo, la, altura_dem_90m(lo, la, h_mosaico=h)) for n, lo, la, h in picos]
    # montañas: primero las cordilleras y sierras principales, luego otras de GeoNames bien separadas
    M = [(n, lo, la) for n, la, lo in MONTANAS_RESPALDO if dentro(lo, la)]
    montanas.sort(key=lambda t: t[0] != "Sierra Martín García")
    for n, lo, la in montanas:
        if len(M) < 7 and n not in [t[0] for t in M] and _lejos(M, lo, la, 45):
            M.append((n, lo, la))
    # ríos: nombre puesto sobre el cauce del DEM más caudaloso cercano; uno por nombre (el de más caudal)
    R = {}
    for n, lo, la in rios_c:
        c = cauce_cercano(rios, lo, la, 8.0, 600.0) if rios else None
        if c and (n not in R or c[2] > R[n][2]):
            R[n] = c
    Rl = sorted(((n, v[0], v[1], v[2]) for n, v in R.items()), key=lambda t: -t[3])
    rios_l = []
    for t in Rl:
        if _lejos(rios_l, t[1], t[2], 25):
            rios_l.append(t)
        if len(rios_l) >= 7:
            break
    return {"pueblos": P, "picos": picos, "montanas": M, "rios": [(n, lo, la) for n, lo, la, _ in rios_l],
            "fuente": fuente}


# ==========================================================================
# 8. Dibujo
# ==========================================================================
def _fuente(dir_fuentes, peso, tam):
    tam = max(8, int(tam))
    nombres = {"black": ["Montserrat-ExtraBold.ttf", "Montserrat-Bold.ttf", "FiraSans-Bold.ttf", "FiraSans-Medium.ttf"],
               "bold": ["Montserrat-Bold.ttf", "FiraSans-Bold.ttf", "FiraSans-Medium.ttf"],
               "semibold": ["Montserrat-SemiBold.ttf", "FiraSans-Medium.ttf"],
               "medium": ["Montserrat-Medium.ttf", "FiraSans-Medium.ttf"],
               "regular": ["Montserrat-Regular.ttf", "FiraSans-Regular.ttf"],
               "light": ["Montserrat-Light.ttf", "FiraSans-Light.ttf"],
               "italic": ["Montserrat-Italic.ttf", "FiraSans-Italic.ttf", "FiraSans-Regular.ttf"]}
    for n in nombres.get(peso, []) + ["Montserrat-Regular.ttf", "FiraSans-Regular.ttf", "FiraSans-Medium.ttf"]:
        if os.path.exists(os.path.join(dir_fuentes, n)):
            return ImageFont.truetype(os.path.join(dir_fuentes, n), tam)
    return ImageFont.load_default(size=tam)


def _texto_sombra(dr, xy, txt, f, fill=(255, 255, 255, 235), sombra=(0, 0, 0, 170), anchor="la", r=2):
    x, y = xy
    for dx in (-r, 0, r):
        for dy in (-r, 0, r):
            if dx or dy:
                dr.text((x + dx, y + dy), txt, font=f, fill=sombra, anchor=anchor)
    dr.text((x, y), txt, font=f, fill=fill, anchor=anchor)


def _partir(dr, txt, f, ancho):
    """Parte un texto en líneas que caben en `ancho`."""
    lineas, act = [], ""
    for pal in txt.split():
        prueba = (act + " " + pal).strip()
        if dr.textlength(prueba, font=f) <= ancho or not act:
            act = prueba
        else:
            lineas.append(act); act = pal
    if act:
        lineas.append(act)
    return lineas


def nota_altura(info):
    """Qué dicen los reportes del cambio de altura (solo en altitudinales y nómadas): la dinámica de la tarjeta sale
    de la literatura y los reportes pueden no mostrarla."""
    c = info["altitud"].get("cambio")
    if info["tipo"] not in ("altitudinal", "nomada") or not c:
        return None
    if c["ic"][0] <= 0 <= c["ic"][1]:
        return "Dinámica según la literatura; estos reportes no muestran un cambio claro de altura entre invierno y verano."
    return "En estos reportes, en verano está unos %d m más %s que en invierno (entre %d y %d m)." % (
        round(abs(c["dif"]), -1), "arriba" if c["dif"] > 0 else "abajo", *sorted(round(abs(v), -1) for v in c["ic"]))


def capa_estatica(W, H, d, mapa, capas, opciones, infos, rios=None, costas=None):
    """RGBA con ríos, costas, etiquetas, cabecera, tarjeta(s), leyenda y créditos."""
    F = opciones["dir_fuentes"]; s = d["s"]
    capa = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    lin = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    dl = ImageDraw.Draw(lin)
    if opciones.get("rios") and rios:
        amax = max((a for _, _, a in rios["segmentos"]), default=1)
        for p, q, a in rios["segmentos"]:
            (x1, y1), (x2, y2) = mapa.a_px(*p), mapa.a_px(*q)
            t = math.log(a / 180.0 + 1) / math.log(amax / 180.0 + 1)
            dl.line([(float(x1), float(y1)), (float(x2), float(y2))], fill=(95, 150, 215, int(70 + 110 * t)),
                    width=max(1, int((0.8 + 2.0 * t) * s)))
    if costas:
        for a in costas:
            dl.line(a, fill=(160, 172, 190, 70), width=max(1, int(1.0 * s)))
    capa = Image.alpha_composite(capa, lin)
    dr = ImageDraw.Draw(capa)
    ocupado = []
    mx, my, mw, mh = mapa.x, mapa.y, mapa.w, mapa.h

    def en_mapa(px, py, m=30):
        return mx + m * s < px < mx + mw - m * s and my + 20 * s < py < my + mh - 20 * s

    def libre(caja):
        a0, b0, a1, b1 = caja
        for (c0, d0, c1, d1) in ocupado:
            if a0 < c1 and c0 < a1 and b0 < d1 and d0 < b1:
                return False
        ocupado.append(caja); return True

    def caja_txt(x, y, txt, f, anchor):
        b = dr.textbbox((x, y), txt, font=f, anchor=anchor)
        return (b[0] - 4, b[1] - 3, b[2] + 4, b[3] + 3)

    if opciones.get("mares", True):
        f = _fuente(F, "medium", 17 * s)
        for n, la, lo in MARES:
            px, py = mapa.a_px(lo, la)
            t = " ".join(n)
            if en_mapa(px, py, 120) and libre(caja_txt(float(px), float(py), t, f, "mm")):
                dr.text((float(px), float(py)), t, font=f, fill=(140, 155, 178, 150), anchor="mm")
    if opciones.get("picos") and capas:
        f = _fuente(F, "medium", 17 * s)
        for n, lo, la, h in capas["picos"]:
            px, py = mapa.a_px(lo, la)
            if not en_mapa(px, py):
                continue
            px, py = float(px), float(py)
            txt = "%s  %s m" % (n, format(h, ",").replace(",", " "))
            cj = caja_txt(px + 9 * s, py, txt, f, "lm")
            if not libre((px - 7 * s,) + cj[1:]):
                continue
            t = 6 * s
            dr.polygon([(px, py - t), (px - t, py + t * 0.8), (px + t, py + t * 0.8)], fill=(240, 228, 205, 230))
            _texto_sombra(dr, (px + 9 * s, py), txt, f, fill=(240, 228, 205, 230), anchor="lm", r=1)
    if opciones.get("pueblos", True) and capas:
        f = _fuente(F, "semibold", 19 * s)
        for n, lo, la in capas["pueblos"]:
            px, py = mapa.a_px(lo, la)
            if not en_mapa(px, py):
                continue
            px, py = float(px), float(py)
            izq = px > mx + mw * 0.82
            cj = caja_txt(px + (-9 if izq else 9) * s, py, n, f, "rm" if izq else "lm")
            if not libre((min(cj[0], px - 6 * s), cj[1], max(cj[2], px + 6 * s), cj[3])):
                continue
            r = 3.6 * s
            dr.ellipse([px - r, py - r, px + r, py + r], outline=(255, 255, 255, 235), width=max(1, int(1.5 * s)))
            _texto_sombra(dr, (px + (-9 if izq else 9) * s, py), n, f, anchor="rm" if izq else "lm", sombra=(0, 0, 0, 150))
    if opciones.get("montanas") and capas:
        f = _fuente(F, "medium", 15 * s)
        for n, lo, la in capas["montanas"]:
            px, py = mapa.a_px(lo, la)
            t = " ".join(n.upper())
            semi = dr.textlength(t, font=f) / 2 + 12 * s
            px = min(max(float(px), mx + semi), mx + mw - semi)
            for dy in (0, 22, -22, 40, -40):       # si choca con otra etiqueta, prueba un poco más abajo o arriba
                y = float(py) + dy * s
                if en_mapa(px, y, 20) and libre(caja_txt(px, y, t, f, "mm")):
                    _texto_sombra(dr, (px, y), t, f, fill=(232, 222, 200, 215), anchor="mm", r=1, sombra=(0, 0, 0, 150))
                    break
    if opciones.get("rios") and capas:
        f = _fuente(F, "italic", 15 * s)
        for n, lo, la in capas["rios"]:
            px, py = mapa.a_px(lo, la)
            if en_mapa(px, py, 60):
                cj = caja_txt(float(px), float(py) + 10 * s, n, f, "mt")
                if libre(cj):
                    _texto_sombra(dr, (float(px), float(py) + 10 * s), n, f, fill=(150, 195, 245, 225), anchor="mt", r=1,
                                  sombra=(0, 0, 0, 130))

    # ---- cabecera ----
    f1 = _fuente(F, "medium", 17 * s); f2 = _fuente(F, "semibold", 29 * s)
    hx, hy = d["titulo"]
    dr.text((hx, hy), " ".join("MAPA ANIMADO"), font=f1, fill=(200, 205, 215, 200), anchor="ls")
    c0 = tuple(int(v * 255) for v in infos[0]["color"])
    if d["vertical"]:
        _texto_sombra(dr, (hx, hy + 40 * s), "aves que se mueven", f2, anchor="ls", r=1)
        _texto_sombra(dr, (hx, hy + 78 * s), "dentro de ", f2, anchor="ls", r=1)
        a1 = dr.textlength("dentro de ", font=f2)
        _texto_sombra(dr, (hx + a1, hy + 78 * s), "RD", f2, fill=c0 + (255,), anchor="ls", r=1)
        fsub = _fuente(F, "regular", 19 * s)
        dr.text((hx, hy + 112 * s), opciones.get("subtitulo", "semana a semana, todo el año"), font=fsub,
                fill=(195, 200, 210, 215), anchor="ls")
    else:
        _texto_sombra(dr, (hx, hy + 36 * s), "aves que se mueven", _fuente(F, "semibold", 22 * s), anchor="ls", r=1)
        f3 = _fuente(F, "semibold", 22 * s)
        _texto_sombra(dr, (hx, hy + 68 * s), "dentro de ", f3, anchor="ls", r=1)
        _texto_sombra(dr, (hx + dr.textlength("dentro de ", font=f3), hy + 68 * s), "RD", f3, fill=c0 + (255,), anchor="ls", r=1)

    # ---- tarjeta ----
    fx, fy, pw, ph = d["foto"]
    if len(infos) == 1:
        info = infos[0]
        c = tuple(int(v * 255) for v in info["color"])
        borde = tuple(int(v) for v in (0.55 * np.array(c) + 0.45 * 255)) + (255,)
        foto = info.get("foto")
        if foto is not None:
            im = foto.convert("RGB")
            r_ = max(pw / im.width, ph / im.height)
            im = im.resize((int(im.width * r_ + 1), int(im.height * r_ + 1)), Image.LANCZOS)
            l, t = (im.width - pw) // 2, (im.height - ph) // 2
            im = im.crop((l, t, l + pw, t + ph))
            mask = Image.new("L", (pw, ph), 0)
            ImageDraw.Draw(mask).rounded_rectangle([0, 0, pw - 1, ph - 1], int(12 * s), fill=255)
            capa.paste(im, (fx, fy), mask)
        else:
            dr.rounded_rectangle([fx, fy, fx + pw, fy + ph], int(12 * s), fill=(22, 30, 42, 225))
            dr.text((fx + pw / 2, fy + ph / 2), "foto de la especie", font=_fuente(F, "light", 21 * s),
                    fill=(190, 195, 205, 170), anchor="mm")
        dr.rounded_rectangle([fx, fy, fx + pw, fy + ph], int(12 * s), outline=borde, width=max(2, int(3 * s)))
        if info.get("foto_credito"):
            fc = _fuente(F, "light", 12 * s)
            txt = info["foto_credito"]
            while dr.textlength(txt, font=fc) > pw - 16 * s and len(txt) > 20:
                txt = txt[:-4] + "…"
            dr.text((fx + pw - 8 * s, fy + ph - 8 * s), txt, font=fc, fill=(235, 235, 240, 210), anchor="rd")
        nx_, ny_ = d["nombre"]
        fT = _fuente(F, "black", (48 if d["vertical"] else 38) * s)
        nombre = info["nombre"].upper()
        ancho_max = d["ancho_texto"]
        while dr.textlength(nombre, font=fT) > ancho_max and fT.size > 18:
            fT = _fuente(F, "black", fT.size - 2)
        _texto_sombra(dr, (nx_, ny_), nombre, fT, anchor="la", r=2, sombra=(0, 0, 0, 140))
        yy = ny_ + fT.size + 10 * s
        fi = _fuente(F, "italic", 20 * s)
        dr.text((nx_, yy), info["cientifico"], font=fi, fill=(220, 222, 228, 235), anchor="la")
        yy += 30 * s
        fdin = _fuente(F, "regular", 21 * s)
        for ln in _partir(dr, info["dinamica"], fdin, ancho_max)[:3 if d["vertical"] else 2]:
            dr.text((nx_, yy), ln, font=fdin, fill=c + (245,), anchor="la"); yy += 27 * s
        nota = nota_altura(info)
        if nota and d["vertical"]:
            for ln in _partir(dr, nota, _fuente(F, "regular", 17 * s), ancho_max)[:2]:
                dr.text((nx_, yy + 4 * s), ln, font=_fuente(F, "regular", 17 * s), fill=(205, 208, 215, 225), anchor="la"); yy += 23 * s
    else:
        dr.rounded_rectangle([fx, fy, fx + pw, fy + ph], int(12 * s), fill=(16, 26, 40, 200), outline=(90, 100, 118, 200),
                             width=max(1, int(1.5 * s)))
        yy = fy + 18 * s
        fn = _fuente(F, "bold", 22 * s); fd = _fuente(F, "regular", 16 * s)
        alto_fila = (ph - 30 * s) / len(infos)
        for info in infos:
            c = tuple(int(v * 255) for v in info["color"])
            dr.ellipse([fx + 16 * s, yy + 4 * s, fx + 34 * s, yy + 22 * s], fill=c + (255,))
            dr.text((fx + 46 * s, yy), info["nombre"], font=fn, fill=(255, 255, 255, 250), anchor="la")
            y2 = yy + 30 * s
            for ln in _partir(dr, info["dinamica"], fd, pw - 62 * s)[:3]:
                dr.text((fx + 46 * s, y2), ln, font=fd, fill=(210, 214, 222, 235), anchor="la"); y2 += 21 * s
            yy += alto_fila
        nx_, ny_ = d["nombre"]
        fT = _fuente(F, "black", (40 if d["vertical"] else 32) * s)
        _texto_sombra(dr, (nx_, ny_), " · ".join(i["nombre"].upper() for i in infos) if d["vertical"] and len(infos) == 2
                      else "%d ESPECIES" % len(infos), fT, anchor="la", r=2, sombra=(0, 0, 0, 140))
        yy = ny_ + fT.size + 12 * s
        fdin = _fuente(F, "regular", 20 * s)
        for ln in _partir(dr, "Cada color es una especie; cuando una se va de la isla, sus aves salen del mapa "
                              "hacia el sur (Sudamérica) o hacia el norte (Norteamérica).", fdin, d["ancho_texto"])[:3]:
            dr.text((nx_, yy), ln, font=fdin, fill=(210, 214, 222, 235), anchor="la"); yy += 26 * s

    # ---- leyenda breve y créditos ----
    fl = _fuente(F, "regular", 17 * s)
    n_lin = sum(len(_partir(dr, l_, _fuente(F, "regular", (13.5 if d["vertical"] else 11.5) * s), d["ancho_texto"]))
                for l_ in opciones["creditos"])
    ly = min(d["creditos_y"], H - 12 * s - int((19 if d["vertical"] else 15) * s) * n_lin) - (16 * s)
    n_tot = sum(i["n_registros"] for i in infos)
    brillo = "dónde más se reporta, corregido por esfuerzo" if opciones.get("corregido") else "muchos reportes"
    ley = ("Brillo: %s · Líneas: cómo se reparten semana a semana · %%s reportes" % brillo if d["vertical"]
           else "Brillo: %s · %%s reportes" % brillo) % format(n_tot, ",").replace(",", " ")
    x_ley = d.get("x_panel", int(36 * s))
    for ln in _partir(dr, ley, fl, d["ancho_texto"])[:2][::-1]:
        dr.text((x_ley, ly), ln, font=fl, fill=(205, 208, 215, 225), anchor="ls"); ly -= 22 * s
    fc = _fuente(F, "regular", (13.5 if d["vertical"] else 11.5) * s)
    lineas = []
    for linea in opciones["creditos"]:
        lineas += _partir(dr, linea, fc, d["ancho_texto"])
    paso_c = int((19 if d["vertical"] else 15) * s)
    yc = min(d["creditos_y"], H - 12 * s - paso_c * len(lineas))
    for k, linea in enumerate(lineas):
        if d["vertical"]:
            dr.text((W / 2, yc + k * paso_c), linea, font=fc, fill=(180, 184, 195, 205), anchor="ma")
        else:
            dr.text((x_ley, yc + k * paso_c), linea, font=fc, fill=(180, 184, 195, 205), anchor="la")
    if opciones.get("marca_prueba"):
        fm = _fuente(F, "bold", 30 * s)
        dr.text((mx + mw - 30 * s, my + 30 * s), opciones["marca_prueba"], font=fm, fill=(255, 120, 100, 170), anchor="ra")
    return capa


def estacion(doy):
    if 80 <= doy < 172: return "PRIMAVERA"
    if 172 <= doy < 266: return "VERANO"
    if 266 <= doy < 355: return "OTOÑO"
    return "INVIERNO"


def grafico_base(d, infos, F):
    """Gráfico estático: altura mediana de los reportes por mes (líneas) y presencia relativa (barras)."""
    gx, gy, gw, gh = d["grafico"]; s = d["s"]
    im = Image.new("RGBA", (gw, gh), (0, 0, 0, 0))
    dr = ImageDraw.Draw(im)
    dr.rounded_rectangle([0, 0, gw - 1, gh - 1], int(12 * s), fill=(14, 24, 38, 205), outline=(80, 92, 112, 190),
                         width=max(1, int(1.2 * s)))
    ft = _fuente(F, "semibold", 16 * s); fe = _fuente(F, "regular", 13 * s)
    dr.text((14 * s, 12 * s), "Altura de los reportes", font=ft, fill=(235, 238, 245, 240), anchor="la")
    dr.text((14 * s, 32 * s), ("mediana corregida por dónde se observa, m (DEM)" if all(i["altitud"]["corregida"] for i in infos)
                               else "mediana por mes, m (DEM), sin corregir"), font=fe, fill=(185, 190, 202, 220), anchor="la")
    x0, x1 = 52 * s, gw - 14 * s
    y_top, y_bot = 60 * s, gh - 92 * s          # zona de la línea de altura
    b_top, b_bot = gh - 68 * s, gh - 26 * s      # zona de barras de presencia
    zs = np.concatenate([np.r_[i["altitud"]["q3"]] for i in infos])
    zmax = np.nanmax(zs) if np.isfinite(zs).any() else 1000
    zmax = max(400, math.ceil(zmax / 500.0) * 500)
    yz = lambda z: y_bot - (y_bot - y_top) * z / zmax
    xm = lambda m: x0 + (x1 - x0) * (m + 0.5) / 12.0
    for v in np.arange(0, zmax + 1, 500 if zmax <= 2000 else 1000):
        y = yz(v)
        dr.line([(x0, y), (x1, y)], fill=(120, 130, 150, 70), width=1)
        dr.text((x0 - 6 * s, y), "%d" % v, font=fe, fill=(170, 176, 190, 200), anchor="rm")
    for m in range(12):
        dr.text((xm(m), gh - 12 * s), INICIALES[m], font=fe, fill=(185, 190, 202, 220), anchor="mm")
    dr.text((x0, b_top - 4 * s), "presencia en RD (reportes / todas las aves)", font=fe, fill=(185, 190, 202, 210), anchor="ls")
    def tramos(*curvas):
        """Tramos seguidos sin NaN: [(x, v1, v2...)]. El año da la vuelta: en los bordes va el promedio dic-ene."""
        C = np.array(curvas, float)
        borde = (C[:, 11] + C[:, 0]) / 2
        filas = [(x0, *borde)] + [(xm(m), *C[:, m]) for m in range(12)] + [(x1, *borde)]
        out, act = [], []
        for f in filas:
            if np.isfinite(f).all():
                act.append(f)
            else:
                out.append(act); act = []
        return [t for t in out + [act] if len(t) > 1]

    nb = len(infos); bw = (x1 - x0) / 12.0 * 0.8 / nb
    for j, info in enumerate(infos):
        c = tuple(int(v * 255) for v in info["color"])
        alt = info["altitud"]
        if len(infos) == 1:
            for tr in tramos(alt["q1"], alt["q3"]):
                poli = [(x, yz(a)) for x, a, b in tr] + [(x, yz(b)) for x, a, b in tr[::-1]]
                capa_b = Image.new("RGBA", im.size, (0, 0, 0, 0))
                ImageDraw.Draw(capa_b).polygon(poli, fill=c + (55,))
                im.alpha_composite(capa_b); dr = ImageDraw.Draw(im)
        for tr in tramos(alt["mediana"]):
            dr.line([(x, yz(z)) for x, z in tr], fill=c + (255,), width=max(2, int(3 * s)), joint="curve")
        for m in range(12):
            if np.isfinite(alt["mediana"][m]):
                r = 3.2 * s
                x, y = xm(m), yz(alt["mediana"][m])
                dr.ellipse([x - r, y - r, x + r, y + r], fill=c + (255,))
        pres = info["presencia12"]
        for m in range(12):
            h = (b_bot - b_top) * float(pres[m])
            xa = xm(m) - (x1 - x0) / 12.0 * 0.4 + j * bw
            dr.rectangle([xa, b_bot - h, xa + bw - 1, b_bot], fill=c + (200,))
    return im, (x0, x1, y_top, b_bot)


def capa_reloj_y_marcador(W, H, d, doy, F, graf, geo_graf):
    """Estación y reloj (con mes y día), y la línea del día sobre el gráfico."""
    s = d["s"]
    capa = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    dr = ImageDraw.Draw(capa)
    ex, ey = d["estacion"]
    fE = _fuente(F, "black", (46 if d["vertical"] else 40) * s)
    libre_x = (d["titulo"][0] if d["vertical"] else W) - ex - 24 * s      # el mismo tamaño para las cuatro estaciones
    while dr.textlength("PRIMAVERA", font=fE) > libre_x and fE.size > 12:
        fE = _fuente(F, "black", fE.size - 1)
    _texto_sombra(dr, (ex, ey), estacion(doy), fE, anchor="ls", sombra=(0, 0, 0, 120))
    cx, cy, R = d["reloj"]
    dr.ellipse([cx - R, cy - R, cx + R, cy + R], outline=(205, 208, 215, 200), width=max(1, int(1.6 * s)))
    for k in range(12):
        a = 2 * math.pi * k / 12 - math.pi / 2
        r1, r2 = R - 6 * s, R + 6 * s
        dr.line([(cx + r1 * math.cos(a), cy + r1 * math.sin(a)), (cx + r2 * math.cos(a), cy + r2 * math.sin(a))],
                fill=(205, 208, 215, 210), width=max(1, int(1.6 * s)))
    fi = _fuente(F, "medium", 14 * s)
    for k, l in enumerate(INICIALES):
        a = 2 * math.pi * (k + 0.5) / 12 - math.pi / 2
        dr.text((cx + (R + 20 * s) * math.cos(a), cy + (R + 20 * s) * math.sin(a)), l, font=fi, fill=(200, 203, 210, 220), anchor="mm")
    a = 2 * math.pi * (doy - 1) / 365.0 - math.pi / 2
    px, py = cx + R * math.cos(a), cy + R * math.sin(a)
    qx, qy = cx + (R - 20 * s) * math.cos(a), cy + (R - 20 * s) * math.sin(a)
    dr.line([(px, py), (qx, qy)], fill=(255, 255, 255, 255), width=max(2, int(3 * s)))
    rr = 7 * s
    dr.ellipse([px - rr, py - rr, px + rr, py + rr], fill=(255, 255, 255, 255))
    fecha = dt.date(2021, 1, 1) + dt.timedelta(days=int(doy) - 1)
    fM = _fuente(F, "black", 29 * s); fD = _fuente(F, "semibold", 27 * s)
    dr.text((cx, cy - 14 * s), MESES[fecha.month - 1], font=fM, fill=(255, 255, 255, 255), anchor="mm")
    dr.text((cx, cy + 20 * s), str(fecha.day), font=fD, fill=(255, 255, 255, 255), anchor="mm")
    if graf is not None:
        gx, gy = d["grafico"][:2]
        capa.alpha_composite(graf, (gx, gy))
        x0, x1, y_top, b_bot = geo_graf
        xd = gx + x0 + (x1 - x0) * ((doy - 1) / 365.0)
        dr.line([(xd, gy + y_top - 6 * s), (xd, gy + b_bot)], fill=(255, 255, 255, 220), width=max(1, int(2 * s)))
    return capa


def _salpicar(H, W, x, y, w):
    """Suma puntos con peso w en una imagen (H, W), repartidos entre los 4 píxeles vecinos."""
    ok = (x >= 0) & (x < W - 1) & (y >= 0) & (y < H - 1) & (w > 0)
    x, y, w = x[ok], y[ok], w[ok]
    x0 = x.astype(np.int32); y0 = y.astype(np.int32)
    fx, fy = x - x0, y - y0
    k = y0 * W + x0
    a, b = w * (1 - fy), w * fy
    A = np.bincount(np.concatenate([k, k + 1, k + W, k + W + 1]),
                    np.concatenate([a * (1 - fx), a * fx, b * (1 - fx), b * fx]), minlength=H * W)
    return A.reshape(H, W).astype(np.float32)


class Capa_especie:
    """Partículas de una especie, con su presencia semanal y su salida del mapa."""

    def __init__(self, tray, abund52, tipo, color, mapa, semilla=7):
        self.tray, self.A, self.tipo = tray, np.asarray(abund52, float), tipo
        n = tray["pos"].shape[1]
        rng = np.random.default_rng(semilla)
        self.fase = rng.uniform(0, 2 * math.pi, size=(n, 2))
        self.u = rng.uniform(0.02, 0.98, n)
        sal = SALIDA.get(tipo)
        ang = rng.normal(0, 0.35, n)
        if sal == "sur":
            self.dir = np.c_[np.sin(ang), np.cos(ang)]
        elif sal == "norte":
            self.dir = np.c_[np.sin(ang), -np.cos(ang)]
        else:
            self.dir = None
        self.dist = 1.15 * max(mapa.h, mapa.w * 0.6)
        self.C = color_rgb(color) if isinstance(color, str) else np.asarray(color, np.float32)
        self.n = n

    def abund(self, s):
        """Presencia en el tiempo s (semanas desde el inicio del video)."""
        sem = (self.tray["semanas"][0] + s) % 52
        i = int(np.floor(sem)); t = sem - i
        return (1 - t) * self.A[i % 52] + t * self.A[(i + 1) % 52]

    def estado(self, s):
        xy = posicion_en(self.tray, s, self.fase)
        if self.dir is None:
            return xy, np.ones(self.n, np.float32)
        a = self.abund(s)
        v = np.clip((a - self.u) / 0.14 + 0.5, 0, 1)
        v = v * v * (3 - 2 * v)
        sal = (1 - v) ** 1.4
        xy = xy + self.dir * (sal * self.dist)[:, None]
        return xy, (v ** 0.6 + 0.25 * (1 - v) * (v > 0.02)).astype(np.float32)


def render_video(especies, W, H, d, bg, estatica, salida, segundos=50, fps=30, estela=22, dir_fuentes=".",
                 intensidad=1.0, solo_frames=None, progreso=None, crf=18, grafico=None, semana_ini=0, haiti=None):
    """`especies`: lista de Capa_especie. Dibuja y codifica en MP4 (o devuelve fotogramas sueltos).
    `haiti`: máscara (alto, ancho del mapa) donde no se dibuja ninguna ave."""
    total = int(segundos * fps)
    paso = 52.0 / total
    sub = 3
    doy0 = semana_ini * 7 + 1
    graf, geo = (grafico if grafico else (None, None))
    mx, my, mw, mh = d["mapa"]
    est = np.asarray(estatica, np.float32) / 255.0
    # lo que no cambia se compone una sola vez; en cada fotograma solo se rehace el mapa, el reloj y el gráfico
    a_ = est[..., 3:4]
    base = Image.fromarray((np.clip(bg * (1 - a_) + est[..., :3] * a_, 0, 1) * 255).astype(np.uint8), "RGB")
    M = np.s_[my:my + mh, mx:mx + mw]
    bg_m, est_a = bg[M].astype(np.float32), est[M][..., 3:4].copy()
    est_c = est[M][..., :3] * est_a
    # las estelas solo se ven dentro del mapa (las aves que se van salen por el borde y se apagan)
    yy, xx = np.mgrid[0:mh, 0:mw].astype(np.float32)
    dist = np.minimum.reduce([xx, mw - xx, yy, mh - yy])
    mascara = np.clip(dist / (70.0 * d["s"]), 0, 1)
    mascara = mascara * mascara * (3 - 2 * mascara)
    if haiti is not None:
        mascara = mascara * (1 - cv2.GaussianBlur(haiti.astype(np.float32), (0, 0), 0.8))
    mascara = mascara.astype(np.float32)
    wk = (1 - np.arange(1, estela) / float(estela)) ** 1.6
    mitad = (mw // 4, mh // 4)

    def capas_luz(e, f, cache):
        def pf(ff):
            if ff not in cache:
                cache[ff] = e.estado((ff % total) * paso)
            return cache[ff]
        for ff in [q for q in cache if not f - estela < q <= f]:
            del cache[ff]
        P = [pf(f - k) for k in range(estela)]
        xy = np.stack([p[0] for p in P]) - np.array([mx, my])          # (estela, n, 2)
        w = np.stack([p[1] for p in P])
        cab = _salpicar(mh, mw, xy[0, :, 0], xy[0, :, 1], w[0])
        X, Wt = [], []
        for j in range(sub):
            t = j / float(sub)
            X.append(xy[:-1] * (1 - t) + xy[1:] * t); Wt.append(w[1:] * (wk / sub)[:, None])
        X = np.concatenate(X).reshape(-1, 2); Wt = np.concatenate(Wt).ravel()
        A = _salpicar(mh, mw, X[:, 0], X[:, 1], Wt)
        gain = intensidad * (5000.0 / e.n) * (W * H) / (1080.0 * 1920.0)
        S = (A + cab) * gain
        nube = cv2.GaussianBlur(cv2.resize(S, mitad, interpolation=cv2.INTER_AREA), (0, 0), 4.0)
        nube = cv2.resize(nube, (mw, mh), interpolation=cv2.INTER_LINEAR)
        halo = cv2.GaussianBlur(S, (0, 0), 1.3)
        # donde se juntan muchas aves se baja la exposición, para que se sigan viendo las líneas y el color
        v = ((A + 1.6 * cab) * gain * 2.4 + halo * 1.3 + nube * 0.8) / (1 + 1.5 * nube)
        return (1 - np.exp(-v)) * mascara

    proc = err = None
    if solo_frames is None:
        import tempfile
        err = tempfile.TemporaryFile()
        proc = subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
                                 "-s", "%dx%d" % (W, H), "-r", str(fps), "-i", "-", "-c:v", "libx264",
                                 "-pix_fmt", "yuv420p", "-crf", str(crf), "-preset", "medium",
                                 "-movflags", "+faststart", salida], stdin=subprocess.PIPE, stderr=err)
    frames = solo_frames if solo_frames is not None else range(total)
    salidas = []
    caches = [dict() for _ in especies]
    # zonas del reloj y del gráfico: se redibujan solo cuando cambia el día
    cx, cy, R = d["reloj"]; s_ = d["s"]
    zonas = [(0 if d["vertical"] else d["estacion"][0] - int(8 * s_), max(0, d["estacion"][1] - int(60 * s_)),
              W, min(H, cy + R + int(36 * s_)))]
    if graf is not None:
        gx, gy, gw, gh = d["grafico"]; zonas.append((gx, gy, gx + gw, gy + gh))
    doy_ant, recortes = None, []
    try:
        for i, f in enumerate(frames):
            resto = np.ones((mh, mw), np.float32); suma = np.zeros((mh, mw), np.float32)
            col = np.zeros((mh, mw, 3), np.float32)
            for e, cache in zip(especies, caches):
                L = capas_luz(e, f, cache)
                claro = e.C + (1 - e.C) * 0.30
                col += L[..., None] * (e.C + (claro - e.C) * (L ** 3)[..., None])
                suma += L; resto *= 1 - L
            alfa = (1 - resto) * 0.96
            col /= np.maximum(suma, 1e-6)[..., None]
            img = bg_m + (col - bg_m) * alfa[..., None]
            img = img * (1 - est_a) + est_c
            out = base.copy()
            out.paste(Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8), "RGB"), (mx, my))
            doy = int((doy0 - 1 + f * paso * 7) % 365) + 1
            if doy != doy_ant:
                rel = capa_reloj_y_marcador(W, H, d, doy, dir_fuentes, graf, geo)
                recortes = [(z[:2], rel.crop(z)) for z in zonas]; doy_ant = doy
            for xy0, r in recortes:
                out.paste(r, xy0, r)
            if proc is not None:
                proc.stdin.write(out.tobytes())
            else:
                salidas.append(out)
            if progreso and (i % 10 == 0):
                progreso((i + 1) / len(frames), "fotograma %d de %d" % (i + 1, len(frames)))
        if proc is None:
            return salidas
        proc.stdin.close()
    except (BrokenPipeError, OSError):
        if proc is None:
            raise                                # ffmpeg se cerró antes de tiempo: el motivo se lee abajo
    except BaseException:                        # detenido por el usuario u otro error: no dejar ffmpeg corriendo
        if proc is not None:
            proc.kill(); proc.wait()
        raise
    cod = proc.wait()
    if cod != 0 or not os.path.exists(salida) or os.path.getsize(salida) == 0:
        err.seek(0); motivo = err.read().decode("utf-8", "replace").strip()[-300:]; err.close()
        raise RuntimeError("ffmpeg no pudo hacer el video: %s" % (motivo or "código %d" % cod))
    err.close()
    return salida


# ==========================================================================
# 9. Foto (iNaturalist, licencia abierta)
# ==========================================================================
LICENCIAS_OK = {"cc0": "CC0", "cc-by": "CC BY", "cc-by-sa": "CC BY-SA", "cc-by-nc": "CC BY-NC", "cc-by-nc-sa": "CC BY-NC-SA"}


def foto_inat(cientifico):
    import requests
    try:
        j = _get("https://api.inaturalist.org/v1/taxa", {"q": cientifico, "rank": "species", "per_page": 5})
        for t in j.get("results", []):
            if t.get("name", "").lower() != cientifico.lower():
                continue
            fotos = [{"photo": t.get("default_photo") or {}}]
            try:
                fotos += _get("https://api.inaturalist.org/v1/taxa/%d" % t["id"], {})["results"][0].get("taxon_photos", [])
            except Exception:
                pass
            for tp in fotos:
                ph = tp.get("photo") or {}
                lic = (ph.get("license_code") or "").lower()
                if lic in LICENCIAS_OK and ph.get("medium_url"):
                    url = ph.get("original_url") or ph["medium_url"].replace("medium", "large")
                    r = requests.get(url, timeout=60)
                    if r.status_code != 200:
                        r = requests.get(ph["medium_url"], timeout=60)
                    im = Image.open(io.BytesIO(r.content)).convert("RGB")
                    autor = (ph.get("attribution") or "").replace("(c) ", "© ").split(",")[0]
                    return im, "Foto: %s, %s, vía iNaturalist" % (autor, LICENCIAS_OK[lic])
    except Exception as e:
        _aviso("Sin foto de iNaturalist:", e)
    return None, None


# ==========================================================================
# 10. Todo junto
# ==========================================================================
def creditos(infos, consultado, fuente_esfuerzo, fuente_nombres, capas_on):
    nombres = ", ".join(i["cientifico"] for i in infos)
    a = infos[0].get("anios", ("", ""))
    if consultado == "datos de prueba":
        l1 = ("DATOS DE PRUEBA de %s: posiciones sorteadas sobre el DEM; solo los conteos por mes son reales "
              "(GBIF.org, consultados 23/12/2026)" % nombres)
    else:
        l1 = "Datos: registros de %s en RD vía GBIF.org (sobre todo eBird), %s–%s, consultados %s; CC0, CC BY y CC BY-NC" % (
            nombres, a[0], a[1], consultado)
    l2 = "Relieve, alturas y ríos: Copernicus DEM GLO-90 (© DLR/Airbus, ESA) · Costas: Natural Earth"
    if capas_on:
        l2 += " · Nombres: %s" % fuente_nombres
    fotos = [i["foto_credito"] for i in infos if i.get("foto_credito")]
    l3 = (fotos[0] + " · " if len(infos) == 1 and fotos else "") + "@elisaurysuárez"
    return [l1, l2, l3]


def preparar(lista, W=1080, H=1920, n_total=6000, semana_ini=0, capas=None, carpeta="/content/aves_dentro_rd",
             dir_fuentes=".", marca_prueba=None, progreso=None, esfuerzo=None, dem=None, paises=None,
             usar_presencia=True, corregir=True):
    """`lista`: [dict(nombre, cientifico, datos, tipo, color, dinamica, foto, foto_credito)].
    Devuelve todo lo necesario para render_video."""
    prog = progreso or (lambda f, t: None)
    capas = dict(capas or {})
    os.makedirs(carpeta, exist_ok=True)
    d = disenio(W, H)
    mapa = Mapa(d["mapa"])
    if dem is None:
        dem = descargar_dem(carpeta=carpeta, progreso=lambda f, t: prog(0.05 + 0.10 * f, t))
    if paises is None:
        paises = paises_ne(carpeta)
    prog(0.16, "fondo (relieve del DEM)")
    bg, tierra_px, zonas = fondo(W, H, mapa, dem, paises)
    # las aves pueden estar en RD y en una franja de ~2 km de agua (la costa de Natural Earth es aproximada), nunca en Haití
    r_km = max(1, int(round(2.0 / mapa.km_px)))
    zona_aves = (ndimage.distance_transform_edt(~zonas["rd"]) <= r_km) & ~zonas["haiti"]
    tierra_dem, rd_dem = mascaras_dem(dem, paises)
    rios = None
    if capas.get("rios"):
        prog(0.20, "ríos (acumulación de flujo sobre el DEM)")
        rios = rios_dem(dem, tierra_dem)
    if esfuerzo is None:
        esfuerzo, fuente_esf = esfuerzo_mensual(*lista[0]["datos"]["anios"])
    else:
        fuente_esf = "dado"
    esf_mapa = None
    if corregir:
        esf_mapa = esfuerzo_mapa(*lista[0]["datos"]["anios"], carpeta=carpeta, progreso=lambda f, t: prog(0.21 + 0.04 * f, t))
    infos, capas_esp = [], []
    n_cada = int(n_total / max(1, len(lista)))
    for k, e in enumerate(lista):
        prog(0.25 + 0.35 * k / len(lista), "%s: densidades y trayectorias" % e["nombre"])
        datos = limpiar_datos(e["datos"])
        pres12, n12 = presencia_mensual(datos, esfuerzo)
        dens = densidades_semanales(datos, mapa, zona_aves, esfuerzo=esf_mapa)
        tray = trayectorias(dens, mapa, n=n_cada, semana_ini=semana_ini, semilla=2 + k, zona_px=zona_aves,
                            progreso=lambda f, k=k: prog(0.25 + 0.35 * (k + f) / len(lista),
                                                         "%s: trayectorias, semana %d de 52" % (e["nombre"], int(f * 52))))
        A = abundancia_semanal(pres12, e["tipo"], usar_presencia)
        alt = altitud_mensual(datos, dem, esf_mapa, rd_dem)
        info = dict(nombre=e["nombre"], cientifico=e["cientifico"], color=color_rgb(e["color"]), color_hex=e["color"],
                    dinamica=e.get("dinamica", ""), foto=e.get("foto"), foto_credito=e.get("foto_credito"),
                    n_registros=int(len(datos["lat"])), presencia12=pres12, registros12=n12, altitud=alt,
                    tipo=e["tipo"], anios=datos.get("anios", ("", "")), quitados=datos.get("quitados", 0),
                    semanas_pocas=int((dens["conteo"] < 0.6 * np.median(dens["conteo"][dens["conteo"] > 0])).sum()))
        infos.append(info)
        capas_esp.append(Capa_especie(tray, A, e["tipo"], e["color"], mapa, semilla=7 + k))
    nombres = None
    if any(capas.get(c) for c in ("pueblos", "picos", "montanas", "rios")):
        prog(0.62, "capas (GeoNames y alturas del DEM)")
        if rios is None and capas.get("rios"):
            rios = rios_dem(dem, tierra_dem)
        nombres = reunir_capas(carpeta, dem, rios or {"acc": np.zeros((1, 1)), "res": 1, "lon0": 0, "lat1": 0}, mapa)
    consultado = lista[0]["datos"].get("consultado", dt.date.today().isoformat())
    capas["dir_fuentes"] = dir_fuentes
    capas["creditos"] = creditos(infos, consultado, fuente_esf, (nombres or {}).get("fuente", "GeoNames"),
                                 any(capas.get(c) for c in ("pueblos", "picos", "montanas", "rios")))
    capas["marca_prueba"] = marca_prueba
    capas["corregido"] = esf_mapa is not None
    prog(0.68, "tarjeta y gráfico")
    est = capa_estatica(W, H, d, mapa, nombres, capas, infos, rios=rios, costas=segmentos_costa(paises, mapa))
    graf = grafico_base(d, infos, dir_fuentes)
    diag = {"version": VERSION, "esfuerzo": fuente_esf, "corregido": esf_mapa is not None,
            "especies": [{"nombre": i["nombre"], "registros": i["n_registros"], "quitados_fuera_de_RD": i["quitados"],
                          "semanas_con_pocos_registros": i["semanas_pocas"], "cambio_altura": i["altitud"]["cambio"]} for i in infos]}
    return {"W": W, "H": H, "d": d, "mapa": mapa, "bg": bg, "estatica": est, "grafico": graf, "especies": capas_esp,
            "infos": infos, "nombres": nombres, "diag": diag, "semana_ini": semana_ini, "dem": dem, "haiti": zonas["haiti"]}


def mp4_a_gif(mp4, gif, ancho=480, fps=12, segundos=None, colores=128):
    dur = float(subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "default=nw=1:nk=1", mp4],
                               capture_output=True, text=True).stdout or 0)
    vel = (dur / float(segundos)) if (segundos and dur > segundos) else 1.0
    vf = ("setpts=PTS/%.4f,fps=%d,scale=%d:-2:flags=lanczos,split[a][b];[a]palettegen=max_colors=%d:stats_mode=diff[p];"
          "[b][p]paletteuse=dither=bayer:bayer_scale=4:diff_mode=rectangle") % (vel, fps, ancho, colores)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", mp4, "-vf", vf, "-loop", "0", gif], check=True)
    return os.path.getsize(gif) / 1e6
