#@title 3. Panel: elige las aves y genera el video { display-mode: "form" }
import os, sys, io, time, importlib
import ipywidgets as w
from IPython.display import display, Video, Image as IImage, clear_output
sys.path.insert(0, "/content")
import aves_dentro_rd as ad
importlib.reload(ad)

CARPETA = "/content/aves_dentro_rd"
os.makedirs(CARPETA, exist_ok=True)
FUENTES = "/content/fuentes"
OTRA = "Otra especie (escribe el nombre científico)"
TIPOS = {"Residente (se reparte por la isla)": "residente", "Sube y baja (altitudinal)": "altitudinal",
         "Nómada": "nomada", "De verano (se va al sur en otoño)": "verano",
         "De invierno (llega del norte en otoño)": "invierno"}
INICIOS = {"1 de enero": 0, "1 de marzo": 9, "1 de mayo": 17, "1 de julio": 26, "1 de septiembre": 35, "1 de noviembre": 44}
FORMATOS = {"Vertical 1080 × 1920 (reels)": (1080, 1920), "Horizontal 1920 × 1080": (1920, 1080),
            "Vertical 720 × 1280 (rápido)": (720, 1280)}
est = {"description_width": "160px"}
L = lambda ancho="540px": w.Layout(width=ancho)   # cada control con su propio Layout (si se comparte, ocultar uno oculta todos)

version = w.HTML("<small>Código del mapa: versión <b>%s</b></small>" % ad.VERSION)
modo = w.ToggleButtons(options=["Una especie", "Comparar varias"], value="Una especie", description="Modo", style=est)
especie = w.Dropdown(options=list(ad.ESPECIES) + [OTRA], value="Jilguero", description="Especie", style=est, layout=L())
dinamica = w.HTML()
otra_cient = w.Text(placeholder="p. ej. Turdus swalesi", description="Nombre científico", style=est, layout=L())
otra_nombre = w.Text(placeholder="p. ej. Zorzal de La Selle", description="Nombre en el mapa", style=est, layout=L())
otra_tipo = w.Dropdown(options=list(TIPOS), description="Dinámica", style=est, layout=L())
otra_texto = w.Text(placeholder="frase corta para la tarjeta", description="Frase de la tarjeta", style=est, layout=L())
preset = w.Dropdown(options=list(ad.PRESETS) + ["Elegir a mano"], description="Combinación", style=est, layout=L())
varias = w.SelectMultiple(options=list(ad.ESPECIES), value=["Jilguero", "Querebebé"], rows=6,
                          description="Especies (hasta 3)", style=est, layout=L())
anios = w.IntRangeSlider(value=(2000, 2025), min=1980, max=2026, description="Años de registros", style=est, layout=L())
formato = w.Dropdown(options=list(FORMATOS), description="Formato", style=est, layout=L())
inicio = w.Dropdown(options=list(INICIOS), value="1 de enero", description="Empieza el", style=est, layout=L())
duracion = w.IntSlider(value=50, min=15, max=90, description="Duración (s)", style=est, layout=L())
particulas = w.IntSlider(value=6000, min=2000, max=12000, step=500, description="Aves dibujadas", style=est, layout=L())
estela = w.IntSlider(value=22, min=6, max=40, description="Largo de la estela", style=est, layout=L())
intensidad = w.FloatSlider(value=1.0, min=0.4, max=2.5, step=0.1, description="Brillo", style=est, layout=L())
color_estela = w.ColorPicker(concise=False, value=ad.ESPECIES["Jilguero"]["color"], description="Color de las estelas",
                             style=est, layout=w.Layout(width="380px"))
nota_color = w.HTML()
llegadas = w.Checkbox(value=True, description="Llegadas y salidas según la presencia real en RD (verano e invierno)",
                      layout=w.Layout(width="600px"))
corregir = w.Checkbox(value=True, description="Corregir por dónde se observa más (reportes de todas las aves en GBIF)",
                      layout=w.Layout(width="600px"))
c_pueblos = w.Checkbox(value=True, description="Pueblos")
c_picos = w.Checkbox(value=True, description="Picos (altura del DEM)")
c_montanas = w.Checkbox(value=True, description="Montañas")
c_rios = w.Checkbox(value=True, description="Ríos")
c_mares = w.Checkbox(value=True, description="Nombres de mares")
c_foto = w.Checkbox(value=True, description="Foto de iNaturalist (licencia abierta)")
subir = w.FileUpload(accept="image/*", multiple=False, description="O sube tu foto")
credito_foto = w.Text(placeholder="Foto: tu nombre", description="Crédito de tu foto", style=est, layout=L())
salida_tipo = w.Dropdown(options=["MP4", "GIF", "MP4 y GIF"], value="MP4", description="Salida", style=est, layout=L())
gif_ancho = w.IntSlider(value=480, min=320, max=720, step=20, description="Ancho del GIF (px)", style=est, layout=L())
gif_fps = w.IntSlider(value=12, min=8, max=20, description="Cuadros/s del GIF", style=est, layout=L())
gif_seg = w.IntSlider(value=20, min=8, max=90, description="Duración del GIF (s)", style=est, layout=L())
b_vista = w.Button(description="Vista previa (3 fotogramas)", button_style="info", layout=w.Layout(width="250px"))
b_video = w.Button(description="Generar video", button_style="success", layout=w.Layout(width="250px"))
barra = w.FloatProgress(value=0, min=0, max=1, layout=L())
estado = w.Label("Listo.")
salida = w.Output()


def avisar(frac, txt):
    barra.value = min(max(frac, 0), 1); estado.value = txt


def elegidas():
    """Lista de (nombre, científico, tipo, color, frase)."""
    if modo.value == "Una especie":
        if especie.value == OTRA:
            c = otra_cient.value.strip()
            if not c:
                raise ValueError("Escribe el nombre científico.")
            return [((otra_nombre.value.strip() or c), c, TIPOS[otra_tipo.value], color_estela.value,
                     otra_texto.value.strip())]
        e = ad.ESPECIES[especie.value]
        return [(especie.value, e["cientifico"], e["tipo"], color_estela.value, e["dinamica"])]
    nombres = ad.PRESETS[preset.value] if preset.value in ad.PRESETS else list(varias.value)
    if not nombres:
        raise ValueError("Elige al menos una especie.")
    if len(nombres) > 3:
        raise ValueError("Elige hasta 3 especies para que se lean los colores.")
    cols = ad.colores_comparar(nombres)
    return [(n, ad.ESPECIES[n]["cientifico"], ad.ESPECIES[n]["tipo"], cols[n], ad.ESPECIES[n]["dinamica"])
            for n in nombres]


_dem = {}
_listo = {}


def preparar_todo():
    """Prepara el mapa; si nada cambió desde la vista previa, reutiliza lo ya calculado."""
    foto_subida = b""
    if subir.value:
        v = subir.value[0] if isinstance(subir.value, (list, tuple)) else list(subir.value.values())[0]
        foto_subida = bytes(v["content"])
    llave = (elegidas(), anios.value, formato.value, inicio.value, particulas.value, llegadas.value, corregir.value,
             c_pueblos.value, c_picos.value, c_montanas.value, c_rios.value, c_mares.value, c_foto.value,
             hash(foto_subida), credito_foto.value)
    if _listo.get("llave") != llave:
        _listo.clear()
        _listo["p"] = _preparar(foto_subida); _listo["llave"] = llave
    return _listo["p"]


def _preparar(foto_subida):
    W, H = FORMATOS[formato.value]
    lista = []
    sel = elegidas()
    for k, (nombre, cient, tipo, color, frase) in enumerate(sel):
        ruta = os.path.join(CARPETA, "%s_%d_%d.npz" % (cient.replace(" ", "_"), anios.value[0], anios.value[1]))
        if os.path.exists(ruta):
            datos = ad.cargar_datos(ruta)
        else:
            datos = ad.descargar_gbif(cient, anios.value[0], anios.value[1],
                                      progreso=lambda f, t: avisar(0.2 * (k + f) / len(sel), t))
            ad.guardar_datos(datos, ruta)
        print("%s (%s): %d registros en RD, %d-%d" % (nombre, cient, len(datos["lat"]), anios.value[0], anios.value[1]))
        if len(datos["lat"]) < 60:
            raise ValueError("GBIF tiene solo %d registros de %s en RD; prueba otros años u otra especie."
                             % (len(datos["lat"]), cient))
        foto, cred = None, None
        if len(sel) == 1:
            if foto_subida:
                from PIL import Image
                foto = Image.open(io.BytesIO(foto_subida)); cred = credito_foto.value.strip() or None
            elif c_foto.value:
                avisar(0.21, "Buscando foto en iNaturalist"); foto, cred = ad.foto_inat(cient)
        lista.append(dict(nombre=nombre, cientifico=cient, tipo=tipo, color=color, dinamica=frase, datos=datos,
                          foto=foto, foto_credito=cred))
    if "dem" not in _dem:
        _dem["dem"] = ad.descargar_dem(carpeta=CARPETA, progreso=lambda f, t: avisar(0.22 + 0.06 * f, t))
        _dem["paises"] = ad.paises_ne(CARPETA)
    capas = {"pueblos": c_pueblos.value, "picos": c_picos.value, "montanas": c_montanas.value,
             "rios": c_rios.value, "mares": c_mares.value}
    p = ad.preparar(lista, W=W, H=H, n_total=particulas.value, semana_ini=INICIOS[inicio.value], capas=capas,
                    carpeta=CARPETA, dir_fuentes=FUENTES, dem=_dem["dem"], paises=_dem["paises"],
                    usar_presencia=llegadas.value, corregir=corregir.value, progreso=lambda f, t: avisar(0.28 + 0.22 * f, t))
    dg = p["diag"]
    print("Diagnóstico v%s (esfuerzo: %s):" % (dg["version"], dg["esfuerzo"]))
    for e in dg["especies"]:
        print("  %s: %d registros dentro de RD, %d quitados fuera de la caja, %d semanas con pocos registros "
              "(se completan con la distribución del año)" % (e["nombre"], e["registros"], e["quitados_fuera_de_RD"],
                                                               e["semanas_con_pocos_registros"]))
        c = e["cambio_altura"]
        if c:
            print("     altura mediana: invierno %.0f m, verano %.0f m; diferencia %+.0f m (95 %%: %+.0f a %+.0f)" % (
                c["invierno"], c["verano"], c["dif"], *c["ic"]))
    print("  Corregido por dónde se observa: %s" % ("sí" if dg["corregido"] else "NO"))
    if p["nombres"]:
        print("  Nombres de las capas: %s · picos con altura del DEM: %s" % (
            p["nombres"]["fuente"], ", ".join("%s %d m" % (n, h) for n, _, _, h in p["nombres"]["picos"])))
    p["clave"] = "_".join(x[1].split()[0][:4] + x[1].split()[-1][:4] for x in sel) + "_%d_%d" % anios.value
    return p


def vista(_):
    with salida:
        clear_output()
        try:
            p = preparar_todo()
            total = duracion.value * 30
            frs = [int(total * x) for x in (0.10, 0.45, 0.80)]
            ims = ad.render_video(p["especies"], p["W"], p["H"], p["d"], p["bg"], p["estatica"], None,
                                  segundos=duracion.value, estela=estela.value, dir_fuentes=FUENTES,
                                  intensidad=intensidad.value, solo_frames=frs, grafico=p["grafico"],
                                  semana_ini=p["semana_ini"], haiti=p["haiti"],
                                  progreso=lambda f, t: avisar(0.5 + 0.5 * f, t))
            from PIL import Image
            ww, hh = ims[0].size
            k = 380.0 / max(ww, hh) * (1.6 if hh > ww else 1.0)
            hoja = Image.new("RGB", (int(ww * k) * 3, int(hh * k)))
            for i, im in enumerate(ims):
                hoja.paste(im.resize((int(ww * k), int(hh * k))), (i * int(ww * k), 0))
            ruta = os.path.join(CARPETA, "vista_previa_%s.jpg" % p["clave"])
            hoja.save(ruta, quality=90)
            avisar(1, "Vista previa lista: %s" % ruta)
            display(IImage(ruta))
        except Exception as e:
            avisar(0, "Error: %s" % e); raise


def video(_):
    with salida:
        clear_output()
        try:
            p = preparar_todo()
            ruta = os.path.join(CARPETA, "aves_dentro_rd_%s_%dx%d.mp4" % (p["clave"], p["W"], p["H"]))
            t0 = time.time()
            ad.render_video(p["especies"], p["W"], p["H"], p["d"], p["bg"], p["estatica"], ruta,
                            segundos=duracion.value, estela=estela.value, dir_fuentes=FUENTES,
                            intensidad=intensidad.value, grafico=p["grafico"], semana_ini=p["semana_ini"],
                            haiti=p["haiti"],
                            progreso=lambda f, t: avisar(0.5 + 0.5 * f, t + "  (%.0f s)" % (time.time() - t0)))
            listos = []
            if salida_tipo.value in ("GIF", "MP4 y GIF"):
                avisar(0.99, "Haciendo el GIF")
                gif = ruta[:-4] + ".gif"
                mb = ad.mp4_a_gif(ruta, gif, gif_ancho.value, gif_fps.value, gif_seg.value)
                listos.append(gif); display(IImage(gif)); print("GIF: %s (%.1f MB)" % (gif, mb))
            if salida_tipo.value in ("MP4", "MP4 y GIF"):
                listos.append(ruta); display(Video(ruta, embed=True, width=360 if p["H"] > p["W"] else 640))
            elif os.path.exists(ruta):
                os.remove(ruta)
            avisar(1, "Listo: " + ", ".join(os.path.basename(x) for x in listos))
            try:
                from google.colab import files
                for x in listos:
                    files.download(x)
            except Exception:
                pass
        except Exception as e:
            avisar(0, "Error: %s" % e); raise


b_vista.on_click(vista)
b_video.on_click(video)


def refrescar(*_):
    una = modo.value == "Una especie"
    for x in (especie, dinamica, color_estela, nota_color, c_foto, subir, credito_foto):
        x.layout.display = "" if una else "none"
    otra = una and especie.value == OTRA
    for x in (otra_cient, otra_nombre, otra_tipo, otra_texto):
        x.layout.display = "" if otra else "none"
    preset.layout.display = "none" if una else ""
    varias.layout.display = "" if (not una and preset.value == "Elegir a mano") else "none"
    if una and not otra:
        e = ad.ESPECIES[especie.value]
        dinamica.value = "<small><b>%s.</b> Fuente: %s</small>" % (e["dinamica"], e["fuente"])
        nota_color.value = "<small>Color: %s. Puedes cambiarlo.</small>" % e["color_nota"]
    elif otra:
        dinamica.value = ""; nota_color.value = "<small>Elige un color vivo, de ser posible el del ave.</small>"
    for x in (gif_ancho, gif_fps, gif_seg):
        x.layout.display = "" if salida_tipo.value != "MP4" else "none"


def cambio_especie(*_):
    if especie.value != OTRA:
        color_estela.value = ad.ESPECIES[especie.value]["color"]
    refrescar()


especie.observe(cambio_especie, "value")
for x in (modo, preset, salida_tipo):
    x.observe(refrescar, "value")
refrescar()

display(w.VBox([
    w.HTML("<h3 style='margin:4px 0'>Aves que se mueven dentro de República Dominicana</h3>"), version,
    modo, especie, dinamica, otra_cient, otra_nombre, otra_tipo, otra_texto, preset, varias, anios,
    w.HTML("<b>Video</b>"), formato, inicio, duracion, particulas, estela, w.HBox([color_estela, nota_color]),
    intensidad, llegadas, corregir, salida_tipo, gif_ancho, gif_fps, gif_seg,
    w.HTML("<b>Capas del mapa</b>"), w.HBox([c_pueblos, c_picos, c_montanas]), w.HBox([c_rios, c_mares]),
    w.HTML("<b>Foto de la tarjeta</b> (solo con una especie)"), c_foto, w.HBox([subir, credito_foto]),
    w.HBox([b_vista, b_video]), barra, estado, salida]))
