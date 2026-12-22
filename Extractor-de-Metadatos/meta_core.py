"""Lectura de los metadatos de cada tipo de archivo (funciones puras, sin ventana).

Para agregar un formato: una función `ruta -> Metadatos` y su extensión en LECTORES. Los valores se
muestran como los trae el archivo; no se agrega nada que no esté en él.
"""

from __future__ import annotations

import re
import struct
from pathlib import Path
from typing import NamedTuple

CAMPO_PNG = "Description"  # campo del .png donde nuestros programas dejan sus metadatos
MAX_LISTA = 20  # las listas más largas se resumen
MAX_TEXTO = 2000  # caracteres de un valor de texto


class Seccion(NamedTuple):
    """Un grupo de datos."""
    titulo: str
    datos: tuple[tuple[str, str], ...]  # (dato, valor); valor "" si es una línea suelta


class Metadatos(NamedTuple):
    """Lo que trae un archivo además de sus datos medidos."""
    ruta: Path
    formato: str
    principales: tuple[Seccion, ...]
    completos: tuple[Seccion, ...] = ()  # la lista completa, cuando `principales` es una selección


# --------------------------------------------------------------- texto


def limpio(valor) -> str:
    """El valor como texto de una línea: sin caracteres de control, y las listas y textos largos, resumidos."""
    if isinstance(valor, bytes):
        valor = valor.decode("latin-1").strip("\0 ")
    elif isinstance(valor, (list, tuple)):
        valor = ", ".join(map(str, valor)) if len(valor) <= MAX_LISTA else f"lista de {len(valor)} valores"
    texto = " ".join("".join(c if c.isprintable() else " " for c in str(valor)).split())
    return texto if len(texto) <= MAX_TEXTO else f"{texto[:MAX_TEXTO]}… ({len(texto)} caracteres)"


def _seccion(titulo: str, pares) -> Seccion:
    return Seccion(titulo, tuple((str(k), limpio(v)) for k, v in pares))


def _con_datos(secciones) -> tuple[Seccion, ...]:
    """Sin las secciones vacías."""
    return tuple(s for s in secciones if s.datos)


def texto(m: Metadatos, completo: bool = True) -> str:
    """Los metadatos como texto: una sección por bloque y una línea «dato = valor». Con `completo`, agrega la
    lista completa del archivo si la hay."""
    partes = [f"Archivo = {m.ruta.name}", f"Formato = {m.formato}"]
    for s in m.principales + (m.completos if completo else ()):
        partes += ["", f"[{s.titulo}]"] if s.titulo else [""]
        partes += [f"{k} = {v}" if v else k for k, v in s.datos]
    return "\n".join(partes) + "\n"


# ----------------------------------------------------- texto: VSM y otros


def _es_numero(t: str) -> bool:
    try:
        float(t.replace(",", "."))
        return True
    except ValueError:
        return False


def _es_fila(linea: str) -> bool:
    """True si la línea es de datos: solo números (dos o más, o uno solo)."""
    partes = [p for p in re.split(r"[\s;]+|,(?=\s)|,(?=\d+$)", linea.strip()) if p]
    return bool(partes) and all(map(_es_numero, partes))


def _vsm_dat(ruta: Path, lineas: list[str]) -> Metadatos:
    """Archivo madre del VSM Lake Shore (.dat): secciones entre asteriscos con líneas «Clave valor». Una clave sola
    seguida de números es una lista. «Experiment Data» es la medición: no se incluye."""
    secciones: dict[str, dict] = {}
    actual, lista = "", None
    for linea in map(str.strip, lineas):
        cab = re.fullmatch(r"\*{3,}\s*(.+?)\s*\*{3,}", linea)
        if cab:
            actual, lista = cab.group(1), None
            secciones.setdefault(actual, {})
        elif not linea or not actual or actual == "Experiment Data":
            continue
        elif lista is not None and _es_numero(linea):
            lista.append(linea)
        else:
            clave, _, valor = linea.partition(" ")
            lista = [] if not valor.strip() else None
            secciones[actual][clave] = valor.strip() if lista is None else lista
    return Metadatos(ruta, "VSM Lake Shore (.dat)", _con_datos(
        _seccion(t, d.items()) for t, d in secciones.items()))


def _pares(linea: str) -> list[tuple[str, str]]:
    """«Clave: valor» de una línea; si hay varios separados por espacios («kV: 200  Azimuth: 0»), cada uno. Una
    línea sin esa forma queda entera."""
    t = re.sub(r"\s*:\s+", ": ", linea)
    partes = re.split(r"\s{2,}|\t", t)
    pares = []
    for x in partes if all(":" in p for p in partes) else [t]:
        clave, sep, valor = x.partition(": ")
        if not sep and "\\" not in x:
            clave, sep, valor = x.partition(":")
        pares.append((clave.strip(), valor) if sep and clave.strip() and valor.strip() else (limpio(x), ""))
    return pares


def leer_texto(ruta: Path) -> Metadatos:
    """.dat del VSM o cualquier texto: el encabezado, es decir, las líneas que no son filas de números."""
    b = ruta.read_bytes()
    try:
        lineas = b.decode("utf-8-sig").splitlines()
    except UnicodeDecodeError:
        lineas = b.decode("latin-1").splitlines()
    if any(re.fullmatch(r"\*{3,}\s*(Units|Setup)\s*\*{3,}", x.strip()) for x in lineas):
        return _vsm_dat(ruta, lineas)
    datos, filas = [], 0
    for linea in lineas:
        t = linea.strip().lstrip("#").strip()
        if _es_fila(t):
            filas += 1
        elif t and re.search(r"\w", t):
            datos += _pares(t)
    return Metadatos(ruta, "texto", _con_datos((
        _seccion("Contenido", [("Filas de números", filas)]), _seccion("Encabezado", datos))))


# -------------------------------------------------------- difractograma


def leer_raw(ruta: Path) -> Metadatos:
    """.raw de Bruker, versión RAW1.01. Las posiciones son las de `leer_raw` del Indexador de difractogramas."""
    b = ruta.read_bytes()
    if b[:7] != b"RAW1.01" or len(b) < 1016:
        raise ValueError("No es un .raw de Bruker versión RAW1.01, o está incompleto.")

    def num(pos, formato):
        return struct.unpack_from("<" + formato, b, pos)[0]

    def txt(pos, largo):
        return b[pos:pos + largo].split(b"\0")[0].decode("latin-1").strip()

    n, inicio, paso = num(716, "I"), num(728, "d"), num(888, "d")
    general = [("Muestra (identificador del equipo)", txt(326, 60)), ("Comentario", txt(386, 160)),
               ("Fecha (como figura en el archivo)", txt(16, 10)), ("Hora", txt(26, 10)),
               ("Operador", txt(36, 72)), ("Sitio", txt(108, 218))]
    tubo = [("Ánodo", txt(608, 4)), ("Longitud de onda Kα1 (Å)", f"{num(624, 'd'):.5f}"),
            ("Longitud de onda Kα2 (Å)", f"{num(632, 'd'):.5f}"),
            ("Longitud de onda Kα media (Å)", f"{num(616, 'd'):.5f}"),
            ("Longitud de onda Kβ (Å)", f"{num(640, 'd'):.5f}"),
            ("Relación de intensidad Kα2/Kα1", f"{num(648, 'd'):.2f}"),
            ("Tensión (kV)", num(936, "I")), ("Corriente (mA)", num(940, "I"))]
    barrido = [("2θ inicial (°)", f"{inicio:.4f}"), ("2θ final (°)", f"{inicio + paso * (n - 1):.4f}"),
               ("Paso (° 2θ)", f"{paso:.5f}"), ("Cantidad de puntos", n),
               ("Tiempo por paso declarado (s)", f"{num(904, 'f'):.1f}"),
               ("Radio del goniómetro (mm)", f"{num(564, 'f'):.1f}"),
               ("Rendija de divergencia (°)", f"{num(568, 'f'):.2f}"), ("Rangos de medición", num(12, "I"))]
    return Metadatos(ruta, "difractograma Bruker RAW1.01", _con_datos((
        _seccion("Medición", [(k, v) for k, v in general if v]), _seccion("Tubo", tubo),
        _seccion("Barrido", barrido))))


# ----------------------------------------------------------------- EDS

SIMBOLOS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr "
            "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta "
            "W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm").split()


def leer_spc(ruta: Path) -> Metadatos:
    """Espectro .spc de EDAX (binario)."""
    b = ruta.read_bytes()
    try:
        anio, dia, mes, minuto, hora, _, segundo = struct.unpack_from("<hbbbbbb", b, 16)
        canales, = struct.unpack_from("<h", b, 32)
        ev, = struct.unpack_from("<i", b, 384)
        vivo, = struct.unpack_from("<f", b, 456)
        resolucion, = struct.unpack_from("<f", b, 472)
        azimut, elevacion = struct.unpack_from("<2f", b, 508)
        kv, = struct.unpack_from("<f", b, 532)
        cantidad, = struct.unpack_from("<h", b, 638)
        z = struct.unpack_from(f"<{min(max(cantidad, 0), 48)}H", b, 640)
    except struct.error as e:
        raise ValueError("No es un .spc de EDAX o está dañado.") from e
    if canales < 10 or not 0 < ev <= 100 or not (1 <= mes <= 12 and 1 <= dia <= 31):
        raise ValueError("No es un .spc de EDAX o es de una versión desconocida.")
    datos = [("Etiqueta", b[64:320].split(b"\0")[0]), ("Fecha", f"{anio}-{mes:02d}-{dia:02d}"),
             ("Hora", f"{hora:02d}:{minuto:02d}:{segundo:02d}"), ("Tensión (kV)", f"{kv:g}"),
             ("Tiempo vivo (s)", f"{vivo:.2f}"), ("Canales", canales), ("Energía por canal (eV)", ev),
             ("Resolución del detector (eV)", f"{resolucion:.2f}"), ("Azimut (°)", f"{azimut:g}"),
             ("Elevación (°)", f"{elevacion:g}"),
             ("Elementos marcados", ", ".join(dict.fromkeys(SIMBOLOS[i - 1] for i in z if 1 <= i <= len(SIMBOLOS))))]
    return Metadatos(ruta, "espectro EDS de EDAX (.spc)", (
        _seccion("Medición", [(k, v) for k, v in datos if v not in (b"", "")]),))


# ------------------------------------------------- Digital Micrograph

# Datos principales de un .dm3/.dm4: (nombre, ruta dentro de la imagen). Se muestran los que el archivo trae.
PRINCIPALES_DM = (
    ("Sesión", (("Muestra", "ImageTags.Session Info.Specimen"), ("Operador", "ImageTags.Session Info.Operator"),
                ("Microscopio", "ImageTags.Session Info.Microscope"),
                ("Fecha", "ImageTags.DataBar.Acquisition Date"), ("Hora", "ImageTags.DataBar.Acquisition Time"))),
    ("Microscopio", (("Tensión", "ImageTags.Microscope Info.Formatted Voltage"),
                     ("Modo de iluminación", "ImageTags.Microscope Info.Illumination Mode"),
                     ("Modo de imagen", "ImageTags.Microscope Info.Imaging Mode"),
                     ("Magnificación indicada", "ImageTags.Microscope Info.Formatted Indicated Mag"),
                     ("Magnificación real", "ImageTags.Microscope Info.Actual Magnification"),
                     ("Inclinación α", "ImageTags.Microscope Info.Stage Position.Stage Alpha"),
                     ("Inclinación β", "ImageTags.Microscope Info.Stage Position.Stage Beta"))),
    ("Cámara", (("Cámara", "ImageTags.DataBar.Device Name"), ("Binning", "ImageTags.DataBar.Binning"),
                ("Tiempo de exposición (s)", "ImageTags.DataBar.Exposure Time (s)"),
                ("Procesamiento", "ImageTags.Acquisition.Parameters.High Level.Processing"))),
)


def leer_dm(ruta: Path) -> Metadatos:
    """.dm3/.dm4 de Digital Micrograph: los datos principales de la imagen (no de la miniatura) y la lista completa."""
    from ncempy.io import dm

    with dm.fileDM(str(ruta)) as f:
        todos = {k.lstrip("."): v for k, v in f.allTags.items()}
    numeros = {int(m[1]) for k in todos if (m := re.match(r"ImageList\.(\d+)\.", k))}
    if not numeros:
        raise ValueError("El archivo no tiene imágenes.")
    raiz = f"ImageList.{max(numeros, key=lambda i: sum(k.startswith(f'ImageList.{i}.ImageTags.') for k in todos))}."

    def dato(nombre):
        return todos.get(raiz + nombre)

    imagen = [("Nombre", dato("Name"))]
    ancho, alto = dato("ImageData.Dimensions.1"), dato("ImageData.Dimensions.2")
    if ancho and alto:
        imagen.append(("Tamaño (px)", f"{ancho} × {alto}"))
    escala, unidad = dato("ImageData.Calibrations.Dimension.1.Scale"), limpio(
        dato("ImageData.Calibrations.Dimension.1.Units") or "")
    if escala and unidad:
        imagen.append((f"Tamaño de píxel ({unidad})", f"{float(escala):.6g}"))
    secciones = [_seccion("Imagen", [(k, v) for k, v in imagen if v])]
    for titulo, campos in PRINCIPALES_DM:
        pares = [(n, limpio(dato(c))) for n, c in campos if dato(c) is not None]
        secciones.append(_seccion(titulo, [(k, v) for k, v in pares if v]))
    completos = [(k, v) for k, v in todos.items() if "unread. Encoded" not in str(v)]  # sin los bloques de datos
    return Metadatos(ruta, f"Digital Micrograph ({ruta.suffix.lower()})", _con_datos(secciones),
                     (_seccion("Lista completa del archivo", completos),))


# ------------------------------------------------------------ imágenes


def _aplanar(d: dict, antes: str = "") -> list[tuple[str, object]]:
    """Un diccionario con otros adentro, como pares: {"Beam": {"HV": 5}} → ("Beam.HV", 5)."""
    pares = []
    for k, v in d.items():
        pares += _aplanar(v, f"{antes}{k}.") if isinstance(v, dict) else [(f"{antes}{k}", v)]
    return pares


def _grados(v) -> float:
    g, m, s = map(float, v)
    return g + m / 60 + s / 3600


PRINCIPALES_EXIF = {"Make": "Marca", "Model": "Modelo", "Software": "Programa", "DateTimeOriginal": "Fecha",
                    "ExposureTime": "Tiempo de exposición (s)", "FNumber": "Número f", "ISOSpeedRatings": "ISO",
                    "FocalLength": "Distancia focal (mm)"}


def _exif(im) -> tuple[list[Seccion], list[Seccion]]:
    """(cámara y ubicación (GPS), si están; todos los campos EXIF)."""
    from PIL import ExifTags
    e = im.getexif()
    saltear = {"ExifOffset", "GPSInfo", "MakerNote", "ImageWidth", "ImageLength"}
    pares = [(ExifTags.TAGS.get(k, f"Campo {k}"), v) for k, v in [*e.items(), *e.get_ifd(0x8769).items()]]
    gps = e.get_ifd(0x8825)
    lugar = []
    try:
        for nombre, ref, valor in (("Latitud (°)", 1, 2), ("Longitud (°)", 3, 4)):
            if valor in gps:
                signo = -1 if str(gps.get(ref, "")).upper() in ("S", "W") else 1
                lugar.append((nombre, f"{signo * _grados(gps[valor]):.6f}"))
        if 6 in gps:
            lugar.append(("Altitud (m)", f"{float(gps[6]):.1f}"))
    except (TypeError, ValueError, ZeroDivisionError):
        lugar = []
    pares = [(k, v) for k, v in pares if k not in saltear and limpio(v) not in ("", "nan")]
    todos = dict(pares)
    camara = [(nombre, f"{float(todos[k]):.4g}" if "(" in nombre or k == "FNumber" else todos[k])
              for k, nombre in PRINCIPALES_EXIF.items() if k in todos]
    return ([_seccion("Cámara", camara), _seccion("Ubicación (GPS)", lugar)],
            [_seccion("Lista completa del archivo (EXIF)", pares)])


def _de_nuestros_programas(texto_png: str) -> list[Seccion]:
    """El texto que dejan nuestros programas en sus .png, separado en secciones."""
    secciones, titulo, datos = [], "Figura", []
    for linea in texto_png.splitlines():
        cab = re.fullmatch(r"\[(.+)\]", linea)
        if cab:
            secciones.append(Seccion(titulo, tuple(datos)))
            titulo, datos = cab.group(1), []
        elif linea.strip():
            k, _, v = linea.partition(" = ")
            datos.append((k, v))
    return secciones + [Seccion(titulo, tuple(datos))]


def leer_imagen(ruta: Path) -> Metadatos:
    """.png o .jpg: tamaño y resolución, los textos que trae y los datos de la cámara."""
    from PIL import Image

    with Image.open(ruta) as im:
        propios = im.info.get(CAMPO_PNG, "") if im.format == "PNG" else ""
        basico = [("Tamaño (px)", f"{im.width} × {im.height}"), ("Modo de color", im.mode)]
        if im.info.get("dpi"):
            basico.append(("Resolución (ppp)", " × ".join(f"{float(x):.0f}" for x in im.info["dpi"])))
        es_nuestro = propios.startswith("Programa = ")
        textos = [(k, v) for k, v in im.info.items() if isinstance(v, str) and v.strip()
                  and not (es_nuestro and k == CAMPO_PNG)]
        secciones = (_de_nuestros_programas(propios) if es_nuestro else []) + [
            _seccion("Imagen", basico), _seccion("Textos del archivo", textos)]
        principales, completos = _exif(im)
        return Metadatos(ruta, f"imagen {im.format}", _con_datos(secciones + principales), _con_datos(completos))


def leer_tif(ruta: Path) -> Metadatos:
    """.tif: datos básicos y lo que dejaron el microscopio (FEI/Thermo, Zeiss) o ImageJ. La lista completa son
    todos los campos del archivo."""
    import tifffile

    with tifffile.TiffFile(ruta) as t:
        p = t.pages[0]
        campos = {x.name: x.value for x in p.tags.values()}
        basico = [("Tamaño (px)", f"{p.imagewidth} × {p.imagelength}"), ("Bits por muestra", campos.get("BitsPerSample")),
                  ("Páginas", len(t.pages))]
        basico += [(n, campos.get(c)) for n, c in (("Descripción", "ImageDescription"), ("Programa", "Software"),
                                                   ("Fecha", "DateTime"), ("Equipo", "Model"), ("Autor", "Artist"))]
        origen = "imagen TIFF"
        extra = []
        for titulo, hay, datos in (("FEI/Thermo", t.is_fei, t.fei_metadata), ("Zeiss SmartSEM", t.is_sem, t.sem_metadata),
                                   ("ImageJ", t.is_imagej, t.imagej_metadata)):
            if hay and datos:
                origen = f"imagen TIFF de {titulo}"
                extra.append(_seccion(titulo, _aplanar(datos)))
        completos = [(k, v) for k, v in campos.items() if k not in ("StripOffsets", "StripByteCounts", "TileOffsets",
                                                                    "TileByteCounts")]
    return Metadatos(ruta, origen, _con_datos([_seccion("Imagen", [(k, v) for k, v in basico if v]), *extra]),
                     (_seccion("Lista completa del archivo", completos),))


# --------------------------------------------------------------- todos

LECTORES = {
    ".dat": leer_texto, ".txt": leer_texto, ".xy": leer_texto,
    ".raw": leer_raw, ".spc": leer_spc, ".dm3": leer_dm, ".dm4": leer_dm,
    ".tif": leer_tif, ".tiff": leer_tif, ".png": leer_imagen, ".jpg": leer_imagen, ".jpeg": leer_imagen,
}


def leer(ruta: str | Path) -> Metadatos:
    """Los metadatos de un archivo, según su extensión. ValueError si no se puede leer."""
    ruta = Path(ruta)
    lector = LECTORES.get(ruta.suffix.lower())
    if lector is None:
        raise ValueError(f"Formato «{ruta.suffix}» no disponible. Se leen: {', '.join(LECTORES)}.")
    try:
        return lector(ruta)
    except (ValueError, OSError):
        raise
    except Exception as e:  # noqa: BLE001 - los lectores externos lanzan errores de muchos tipos
        raise ValueError(f"El archivo está dañado o es de una versión desconocida ({e}).") from e
