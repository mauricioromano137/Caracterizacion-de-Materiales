"""Funciones de cálculo para medir distancias sobre la FFT de una imagen.

Todas las funciones son puras: reciben datos y devuelven datos nuevos,
sin modificar sus argumentos ni guardar estado. La interfaz gráfica
(fft_gui.py) solo las llama y dibuja lo que devuelven. Las funciones
`dibujar_*` agregan elementos a un eje de matplotlib y devuelven la
lista de lo que agregaron, para poder borrarlo después.

Criterio de medición: cada línea es un DIÁMETRO, trazado entre un spot y
su opuesto (pasando por el centro de la FFT). El radio es la mitad del
diámetro y la distancia interplanar es d = 1 / radio. Medir entre spots
opuestos evita depender de dónde está exactamente el centro de la FFT:
un error al marcar el centro no cambia la distancia entre los dos spots.

Unidades: si la imagen trae calibración (por ejemplo un .dm3), la FFT
se expresa en nm⁻¹ y d en nm. Si no la trae (un .png o .tif sin
metadatos), se usa px⁻¹ y px.
"""

from __future__ import annotations

import csv
from pathlib import Path
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

# Formatos que se pueden abrir
FORMATOS_DM: tuple[str, ...] = (".dm3", ".dm4")
FORMATOS_RASTER: tuple[str, ...] = (".tif", ".tiff", ".png", ".jpg", ".jpeg", ".bmp")
FORMATOS: tuple[str, ...] = FORMATOS_DM + FORMATOS_RASTER

# Percentiles para el contraste de la imagen y de la FFT
PERCENTILES_IMAGEN: tuple[float, float] = (0.5, 99.5)
PERCENTILES_FFT: tuple[float, float] = (50.0, 99.95)

# Colores por defecto de las líneas, en orden (se repiten si hay más)
COLORES: tuple[str, ...] = (
    "#e6194b", "#3cb44b", "#ffe119", "#4363d8", "#f58231", "#911eb4",
    "#46f0f0", "#f032e6", "#bcf60c", "#fabebe", "#008080", "#e6beff",
)
# Paletas para colorear líneas y picos: "Distintos" usa COLORES; las demás
# son mapas de color de matplotlib, de los que se toman PASOS_PALETA colores
PALETAS: tuple[str, ...] = ("Distintos", "turbo", "viridis", "plasma", "cool", "spring",
                            "autumn", "rainbow", "Set1", "tab10", "Dark2")
PASOS_PALETA: int = 8
OPACIDAD_DEFECTO: float = 1.0
ANCHO_DEFECTO: float = 2.0
# Tamaño de letra por defecto (puntos) de las etiquetas de resultados y de las barras de escala
TAM_RESULTADOS: float = 10.0
TAM_ESCALA: float = 12.0
# Detección automática de picos: cuántos como máximo y umbral en desvíos del ruido
MAX_PICOS: int = 8
UMBRAL_SIGMAS: float = 5.0

# Conversión de unidades de longitud a nm
_A_NM: dict[str, float] = {"nm": 1.0, "µm": 1e3, "um": 1e3, "Å": 0.1, "A": 0.1, "pm": 1e-3}


class Imagen(NamedTuple):
    """Imagen cargada: datos 2D y tamaño de píxel."""

    datos: np.ndarray  # 2D, float64
    pixel: float  # tamaño de píxel en `unidad`
    unidad: str  # "nm" o "px"
    ruta: Path


class Roi(NamedTuple):
    """Zona rectangular, en índices de píxel [fila0:fila1, col0:col1].

    Si `poligono` no es None, la ROI es libre: el contorno (x = columna,
    y = fila, en píxeles de la imagen) y el rectángulo es el que lo contiene.
    """

    fila0: int
    fila1: int
    col0: int
    col1: int
    poligono: tuple[tuple[float, float], ...] | None = None


class Fft(NamedTuple):
    """FFT centrada de una zona, lista para mostrar."""

    magnitud: np.ndarray  # log(1 + |F|), centrada
    extent: tuple[float, float, float, float]  # para imshow, en 1/unidad
    unidad: str  # unidad de longitud de la imagen ("nm" o "px")


@dataclass(frozen=True, eq=False)
class Mancha:
    """Región segmentada de un pico de la FFT (uno de los dos spots del par).

    `mascara` es un recorte booleano de la FFT y `extent` su ubicación en
    unidades de frecuencia (como en imshow, origin="upper"). `senal` es la
    altura del pico sobre el fondo, en desvíos estándar del ruido.
    """

    mascara: np.ndarray
    extent: tuple[float, float, float, float]
    senal: float

    def opuesta(self) -> Mancha:
        """La mancha del spot opuesto (simétrica respecto del centro)."""
        l, r, b, t = self.extent
        return Mancha(self.mascara[::-1, ::-1], (-r, -l, -t, -b), self.senal)


class Linea(NamedTuple):
    """Diámetro trazado sobre la FFT, en unidades de frecuencia.

    `mancha` es None si la línea se trazó a mano, o la región del pico si
    la encontró la detección automática.
    """

    x0: float
    y0: float
    x1: float
    y1: float
    color: str = COLORES[0]
    ancho: float = ANCHO_DEFECTO
    mancha: Mancha | None = None


def unidad_reciproca(unidad: str) -> str:
    """Texto de la unidad recíproca para mostrar (nm -> nm⁻¹)."""
    return f"{unidad}⁻¹"


# ---------------------------------------------------------------- carga


def _leer_dm(ruta: Path) -> tuple[np.ndarray, float, str]:
    """Lee un .dm3/.dm4 y su tamaño de píxel (pasado a nm si se puede)."""
    from ncempy.io import dm

    with dm.fileDM(str(ruta)) as f:
        ds = f.getDataset(0)
    datos = np.asarray(ds["data"], dtype=np.float64)
    pixel = float(ds["pixelSize"][-1])
    unidad = str(ds["pixelUnit"][-1]).strip()
    if unidad in _A_NM and pixel > 0:
        return datos, pixel * _A_NM[unidad], "nm"
    return datos, 1.0, "px"


def _leer_raster(ruta: Path) -> tuple[np.ndarray, float, str]:
    """Lee un .tif/.png/... en escala de grises, con su calibración si la trae."""
    from PIL import Image as PILImage

    with PILImage.open(ruta) as im:
        datos = np.asarray(im.convert("F"), dtype=np.float64)
    pixel_nm = calibracion_tiff(ruta) if ruta.suffix.lower() in (".tif", ".tiff") else None
    return (datos, pixel_nm, "nm") if pixel_nm else (datos, 1.0, "px")


def _a_nm(valor: float, unidad: str) -> float | None:
    """Pasa una longitud a nm; None si la unidad no se reconoce."""
    unidad = unidad.strip()
    unidad = {"micron": "µm", "microns": "µm", "nanometer": "nm", "nanometers": "nm"}.get(unidad, unidad)
    factores = {**_A_NM, "m": 1e9, "mm": 1e6, "cm": 1e7, "µ": 1e3, "u": 1e3}
    # tifffile a veces decodifica mal la 'µ': 2 letras terminadas en 'm' -> µm
    if unidad not in factores and len(unidad) == 2 and unidad.endswith("m"):
        unidad = "µm"
    f = factores.get(unidad)
    return valor * f if f is not None else None


def calibracion_tiff(ruta: Path) -> float | None:
    """Tamaño de píxel en nm leído del TIFF, o None si no lo trae.

    Reconoce los metadatos de FEI/Thermo (tag 34682), Zeiss SmartSEM
    (tag 34118) e ImageJ/Fiji (unidad + resolución).
    """
    try:
        import tifffile

        with tifffile.TiffFile(ruta) as tif:
            if tif.is_fei and tif.fei_metadata:
                barrido = tif.fei_metadata.get("Scan") or tif.fei_metadata.get("EScan") or {}
                if barrido.get("PixelWidth"):
                    return float(barrido["PixelWidth"]) * 1e9  # viene en metros
            if tif.is_sem and tif.sem_metadata:
                entrada = tif.sem_metadata.get("ap_image_pixel_size")
                if entrada and len(entrada) >= 3:
                    return _a_nm(float(entrada[1]), str(entrada[2]))
            if tif.is_imagej and tif.imagej_metadata:
                unidad = str(tif.imagej_metadata.get("unit", "")).strip()
                tag = tif.pages[0].tags.get("XResolution")
                if unidad and unidad not in ("pixel", "pixels") and tag:
                    num, den = tag.value
                    if num > 0:
                        return _a_nm(den / num, unidad)  # resolución = píxeles por unidad
    except Exception:  # noqa: BLE001 - sin metadatos legibles: se pide a mano
        return None
    return None


def con_calibracion(img: Imagen, pixel: float, unidad: str) -> Imagen:
    """Copia de la imagen con un tamaño de píxel nuevo (pasado a nm)."""
    pixel_nm = _a_nm(pixel, unidad)
    if not pixel_nm or pixel_nm <= 0:
        raise ValueError(f"Tamaño de píxel no válido: {pixel} {unidad}")
    return img._replace(pixel=pixel_nm, unidad="nm")


def a_2d(datos: np.ndarray) -> np.ndarray:
    """Devuelve un array 2D: si es una pila, toma el primer cuadro."""
    while datos.ndim > 2:
        datos = datos[0]
    if datos.ndim != 2:
        raise ValueError(f"La imagen no es 2D (shape {datos.shape}).")
    return datos


def cargar_imagen(ruta: str | Path) -> Imagen:
    """Carga una imagen de microscopía con su calibración, si la tiene."""
    ruta = Path(ruta)
    ext = ruta.suffix.lower()
    if ext not in FORMATOS:
        raise ValueError(f"Formato '{ext}' no soportado. Válidos: {', '.join(FORMATOS)}")
    lector = _leer_dm if ext in FORMATOS_DM else _leer_raster
    datos, pixel, unidad = lector(ruta)
    return Imagen(a_2d(datos), pixel, unidad, ruta)


# ------------------------------------------------------------ contraste


def limites_contraste(datos: np.ndarray, percentiles: tuple[float, float]) -> tuple[float, float]:
    """Valores (vmin, vmax) para mostrar una imagen con buen contraste."""
    lo, hi = np.percentile(datos, percentiles)
    return (float(lo), float(hi)) if hi > lo else (float(datos.min()), float(datos.max()) + 1e-12)


# ------------------------------------------------------------------ ROI


def roi_desde_esquinas(x0: float, y0: float, x1: float, y1: float, forma: tuple[int, int]) -> Roi:
    """Convierte dos esquinas (x=columna, y=fila) en una Roi recortada a la imagen."""
    filas, cols = forma
    c0, c1 = sorted((int(round(x0)), int(round(x1))))
    f0, f1 = sorted((int(round(y0)), int(round(y1))))
    return Roi(max(f0, 0), min(f1, filas), max(c0, 0), min(c1, cols))


def roi_desde_poligono(vertices, forma: tuple[int, int]) -> Roi:
    """ROI libre a partir del contorno dibujado (x = columna, y = fila)."""
    filas, cols = forma
    v = np.clip(np.asarray(vertices, dtype=float), [-0.5, -0.5], [cols - 0.5, filas - 0.5])
    f0, f1 = int(np.floor(v[:, 1].min() + 0.5)), int(np.ceil(v[:, 1].max() + 0.5))
    c0, c1 = int(np.floor(v[:, 0].min() + 0.5)), int(np.ceil(v[:, 0].max() + 0.5))
    return Roi(max(f0, 0), min(f1, filas), max(c0, 0), min(c1, cols),
               tuple((float(x), float(y)) for x, y in v))


def mascara_roi(roi: Roi) -> np.ndarray | None:
    """Píxeles del rectángulo de la ROI que caen dentro del contorno (None si es rectangular)."""
    if roi.poligono is None:
        return None
    from matplotlib.path import Path as Camino

    ff, cc = np.mgrid[roi.fila0:roi.fila1, roi.col0:roi.col1]
    puntos = np.column_stack([cc.ravel(), ff.ravel()])
    return Camino(roi.poligono).contains_points(puntos).reshape(ff.shape)


def roi_completa(forma: tuple[int, int]) -> Roi:
    """Roi que abarca toda la imagen."""
    return Roi(0, forma[0], 0, forma[1])


def recortar(datos: np.ndarray, roi: Roi) -> np.ndarray:
    """Devuelve la zona de la imagen indicada por la Roi."""
    return datos[roi.fila0:roi.fila1, roi.col0:roi.col1]


def roi_valida(roi: Roi, minimo: int = 16) -> bool:
    """True si la zona tiene al menos `minimo` píxeles por lado (y de área, si es libre)."""
    if (roi.fila1 - roi.fila0) < minimo or (roi.col1 - roi.col0) < minimo:
        return False
    m = mascara_roi(roi)
    return m is None or m.sum() >= minimo * minimo


# ------------------------------------------------------------------ FFT


def ventana_hann(forma: tuple[int, int]) -> np.ndarray:
    """Ventana de Hann 2D: atenúa los bordes y evita la cruz en la FFT."""
    return np.outer(np.hanning(forma[0]), np.hanning(forma[1]))


def borde_suave(mascara: np.ndarray) -> np.ndarray:
    """Peso 1 adentro del contorno que baja a 0 en el borde (coseno), y 0 afuera.

    Hace con una ROI libre lo que la ventana de Hann con un rectángulo: sin
    el salto brusco en el borde no aparecen rayas falsas en la FFT.
    """
    from scipy.ndimage import distance_transform_edt

    ancho = max(4.0, 0.08 * min(mascara.shape))
    d = distance_transform_edt(mascara)
    return 0.5 - 0.5 * np.cos(np.pi * np.clip(d / ancho, 0.0, 1.0))


def calcular_fft(zona: np.ndarray, pixel: float, unidad: str, hann: bool = True,
                 mascara: np.ndarray | None = None) -> Fft:
    """FFT 2D centrada de una zona, con su escala en frecuencia.

    El eje x es la frecuencia horizontal y el eje y la vertical, ambos
    en 1/unidad. Así, una línea dibujada sobre la FFT mide directamente
    en nm⁻¹ (o px⁻¹). Con `mascara` (ROI libre) solo cuenta lo de adentro
    del contorno, con borde suave (en lugar de la ventana de Hann).
    """
    if mascara is not None:
        datos = (zona - zona[mascara].mean()) * borde_suave(mascara)
    else:
        datos = zona - zona.mean()
        if hann:
            datos = datos * ventana_hann(datos.shape)
    magnitud = np.log1p(np.abs(np.fft.fftshift(np.fft.fft2(datos))))
    filas, cols = zona.shape
    # Paso en frecuencia: 1 / (N * tamaño de píxel)
    dkx, dky = 1.0 / (cols * pixel), 1.0 / (filas * pixel)
    kx0, ky0 = -(cols // 2) * dkx, -(filas // 2) * dky
    # Bordes de los píxeles para imshow (origin="upper": y crece hacia abajo)
    extent = (kx0 - dkx / 2, kx0 + (cols - 0.5) * dkx,
              ky0 + (filas - 0.5) * dky, ky0 - dky / 2)
    return Fft(magnitud, extent, unidad)


# ---------------------------------------------------- detección de picos


class Senal(NamedTuple):
    """FFT preparada para buscar picos (se calcula una vez por FFT)."""

    s: np.ndarray  # FFT suavizada menos su fondo
    mediana: float  # nivel típico del fondo
    sigma: float  # desvío del ruido (robusto)
    ventana: int  # tamaño típico de un spot, en píxeles de la FFT
    validos: np.ndarray  # fuera del centro y lejos de los bordes
    xs: np.ndarray  # frecuencia x de cada columna
    ys: np.ndarray  # frecuencia y de cada fila
    dx: float
    dy: float


def analizar_senal(fft: Fft) -> Senal:
    """Resta a la FFT un fondo muy suavizado (el halo del centro) y estima el ruido."""
    from scipy.ndimage import gaussian_filter

    m = fft.magnitud
    filas, cols = m.shape
    n = min(filas, cols)
    s = gaussian_filter(m, max(1.0, n / 1400)) - gaussian_filter(m, max(4.0, n / 130))
    # Distancia al centro relativa a la frecuencia máxima de cada eje
    rr = np.hypot((np.arange(filas)[:, None] - filas // 2) / (filas / 2),
                  (np.arange(cols)[None, :] - cols // 2) / (cols / 2))
    validos = (rr > 0.05) & (rr < 0.95)
    mediana = float(np.median(s[validos]))
    sigma = 1.4826 * float(np.median(np.abs(s[validos] - mediana))) or 1e-12
    l, r, b, t_ = fft.extent
    dx, dy = (r - l) / cols, (b - t_) / filas
    xs = l + (np.arange(cols) + 0.5) * dx
    ys = t_ + (np.arange(filas) + 0.5) * dy
    return Senal(s, mediana, sigma, max(5, int(n / 136) | 1), validos, xs, ys, dx, dy)


def _maximo_subpixel(s: np.ndarray, f: int, c: int) -> tuple[float | None, float | None]:
    """Posición del máximo con decimales: parábola por el píxel y sus vecinos en cada eje."""
    if not (0 < f < s.shape[0] - 1 and 0 < c < s.shape[1] - 1):
        return None, None
    df = s[f - 1, c] - 2 * s[f, c] + s[f + 1, c]
    dc = s[f, c - 1] - 2 * s[f, c] + s[f, c + 1]
    if df >= 0 or dc >= 0:
        return None, None
    return (f + 0.5 * (s[f - 1, c] - s[f + 1, c]) / df,
            c + 0.5 * (s[f, c - 1] - s[f, c + 1]) / dc)


def _segmentar(sen: Senal, f: int, c: int) -> tuple[float, float, Mancha] | None:
    """Región del pico con máximo en (fila f, columna c) y su posición.

    La región es la zona conectada por encima de la mitad de la altura
    del pico (como un ancho a media altura); sirve para dibujarlo y para
    saber su tamaño. La posición sale de ajustar una parábola al máximo
    (precisión mejor que un píxel), que no se corre si la mancha es
    irregular. Devuelve None si la región es alargada o enorme: no es un spot.
    """
    from scipy.ndimage import label

    s = sen.s
    filas, cols = s.shape
    alto = s[f, c] - sen.mediana
    if alto <= 0:
        return None
    nivel = sen.mediana + alto / 2
    m = 3 * sen.ventana  # recorte alrededor del pico
    f0, f1 = max(f - m, 0), min(f + m + 1, filas)
    c0, c1 = max(c - m, 0), min(c + m + 1, cols)
    recorte = s[f0:f1, c0:c1]
    etiquetas, _ = label(recorte > nivel)
    mascara = etiquetas == etiquetas[f - f0, c - c0]
    filas_m, cols_m = np.nonzero(mascara)
    a, b = filas_m.min(), filas_m.max() + 1
    i, j = cols_m.min(), cols_m.max() + 1
    alto_m, ancho_m = b - a, j - i
    if max(alto_m, ancho_m) > 3 * min(alto_m, ancho_m) or max(alto_m, ancho_m) >= 2 * m:
        return None
    fp, cp = _maximo_subpixel(s, f, c)
    if fp is None:  # el punto no es un máximo: centroide pesado por la intensidad
        peso = np.where(mascara, recorte - nivel, 0.0)
        ff, cc = np.indices(recorte.shape)
        fp, cp = f0 + (peso * ff).sum() / peso.sum(), c0 + (peso * cc).sum() / peso.sum()
    x = float(np.interp(cp, np.arange(cols), sen.xs))
    y = float(np.interp(fp, np.arange(filas), sen.ys))
    extent = (sen.xs[c0 + i] - sen.dx / 2, sen.xs[c0 + j - 1] + sen.dx / 2,
              sen.ys[f0 + b - 1] + sen.dy / 2, sen.ys[f0 + a] - sen.dy / 2)
    return x, y, Mancha(mascara[a:b, i:j], extent, float(alto / sen.sigma))


def detectar_picos(fft: Fft, max_picos: int = MAX_PICOS, umbral: float = UMBRAL_SIGMAS,
                   senal: Senal | None = None) -> list[tuple[float, float, Mancha]]:
    """Busca los spots de toda la FFT y segmenta cada uno.

    Toma los máximos locales que superan `umbral` desvíos del ruido, fuera
    del centro y lejos de los bordes, y segmenta cada uno (ver _segmentar).
    La FFT de una imagen real es simétrica respecto del centro: cada spot
    tiene su opuesto exacto. Por eso se busca solo en la mitad superior y
    se devuelve un spot por par. Devuelve [(x, y, mancha)], del más
    intenso al más débil. `senal` evita recalcular analizar_senal(fft).
    """
    from scipy.ndimage import maximum_filter

    sen = senal or analizar_senal(fft)
    s = sen.s
    filas, cols = s.shape
    mitad_superior = np.zeros_like(sen.validos)
    mitad_superior[:filas // 2, :] = True
    mitad_superior[filas // 2, cols // 2 + 1:] = True
    es_max = (s == maximum_filter(s, size=sen.ventana)) & sen.validos & mitad_superior
    es_max &= s > sen.mediana + umbral * sen.sigma
    fs, cs = np.nonzero(es_max)
    picos = []
    for k in np.argsort(s[fs, cs])[::-1]:
        if len(picos) == max_picos:
            break
        pico = _segmentar(sen, fs[k], cs[k])
        if pico is not None:
            picos.append(pico)
    return picos


def pico_en_punto(fft: Fft, x: float, y: float, radio: int | None = None,
                  senal: Senal | None = None) -> tuple[float, float, Mancha] | None:
    """El pico más intenso a menos de `radio` píxeles de la FFT del punto (x, y).

    Es para elegir un pico con un clic: se busca el máximo cerca del clic y
    se lo segmenta igual que en detectar_picos, sin exigir un umbral (su
    señal queda en mancha.senal). Devuelve None si ahí no hay un spot.
    """
    sen = senal or analizar_senal(fft)
    filas, cols = sen.s.shape
    radio = radio or sen.ventana
    c = int(round((x - sen.xs[0]) / sen.dx))
    f = int(round((y - sen.ys[0]) / sen.dy))
    f0, f1 = max(f - radio, 0), min(f + radio + 1, filas)
    c0, c1 = max(c - radio, 0), min(c + radio + 1, cols)
    if f0 >= f1 or c0 >= c1:
        return None
    ff, cc = np.indices((f1 - f0, c1 - c0))
    disco = np.hypot(ff + f0 - f, cc + c0 - c) <= radio
    zona = np.where(disco & sen.validos[f0:f1, c0:c1], sen.s[f0:f1, c0:c1], -np.inf)
    if not np.isfinite(zona).any():
        return None
    k = np.unravel_index(np.argmax(zona), zona.shape)
    return _segmentar(sen, f0 + k[0], c0 + k[1])


def mismo_pico(linea: Linea, x: float, y: float, tolerancia: float) -> bool:
    """True si (x, y) es uno de los dos spots de la línea (o muy cerca)."""
    return min(np.hypot(linea.x1 - x, linea.y1 - y), np.hypot(linea.x0 - x, linea.y0 - y)) <= tolerancia


def lineas_de_picos(picos: list[tuple[float, float, Mancha]], primer_color: int = 0,
                    ancho: float = ANCHO_DEFECTO, paleta: str = PALETAS[0]) -> tuple[Linea, ...]:
    """Un diámetro por pico: del spot opuesto (-x, -y) al spot (x, y)."""
    return tuple(Linea(-x, -y, x, y, color_de(primer_color + i, paleta), ancho, m)
                 for i, (x, y, m) in enumerate(picos))


# -------------------------------------------------------------- medidas


def diametro(linea: Linea) -> float:
    """Largo de la línea (el diámetro) en unidades de frecuencia."""
    return float(np.hypot(linea.x1 - linea.x0, linea.y1 - linea.y0))


def angulo(linea: Linea) -> float:
    """Ángulo del diámetro en grados, de 0 a 180.

    Se mide desde la horizontal, en sentido antihorario tal como se ve
    en pantalla. Un diámetro no tiene sentido (da igual por cuál spot se
    empiece), por eso el ángulo se lleva al rango [0, 180). En la FFT el
    eje y crece hacia abajo, por eso se invierte su signo.
    """
    return float(np.degrees(np.arctan2(-(linea.y1 - linea.y0), linea.x1 - linea.x0)) % 180.0)


def medir(linea: Linea) -> dict[str, float]:
    """Diámetro, radio (= diámetro / 2), d (= 1 / radio) y ángulo."""
    diam = diametro(linea)
    radio = diam / 2
    return {
        "diametro": diam,
        "radio": radio,
        "d": 1.0 / radio if radio > 0 else float("inf"),
        "angulo": angulo(linea),
    }


def distancia_a_segmento(p: tuple[float, float], a: tuple[float, float],
                         b: tuple[float, float]) -> float:
    """Distancia del punto p al segmento ab (en las unidades de los puntos)."""
    p, a, b = (np.asarray(v, dtype=float) for v in (p, a, b))
    ab = b - a
    largo2 = float(ab @ ab)
    t = 0.0 if largo2 == 0 else float(np.clip((p - a) @ ab / largo2, 0.0, 1.0))
    return float(np.hypot(*(p - (a + t * ab))))


def linea_mas_cercana(p: tuple[float, float], segmentos: list[tuple[tuple, tuple]],
                      tolerancia: float) -> int:
    """Índice del segmento más cercano a p, o -1 si ninguno está a menos de `tolerancia`."""
    if not segmentos:
        return -1
    dist = [distancia_a_segmento(p, a, b) for a, b in segmentos]
    i = int(np.argmin(dist))
    return i if dist[i] <= tolerancia else -1


def color_de(indice: int, paleta: str = PALETAS[0]) -> str:
    """Color de la línea número `indice` (desde 0) según la paleta elegida.

    En los mapas continuos se toman PASOS_PALETA colores parejos, sin el
    extremo más oscuro (se perdería sobre el fondo negro de la FFT).
    """
    if paleta == PALETAS[0]:
        return COLORES[indice % len(COLORES)]
    import matplotlib
    from matplotlib.colors import to_hex

    mapa = matplotlib.colormaps[paleta]
    if getattr(mapa, "N", 256) <= 20:  # paletas de colores sueltos (Set1, tab10...)
        return to_hex(mapa(indice % mapa.N))
    return to_hex(mapa(0.2 + 0.8 * (indice % PASOS_PALETA) / (PASOS_PALETA - 1)))


def recolorear(lineas: tuple[Linea, ...], paleta: str) -> tuple[Linea, ...]:
    """Las mismas líneas con los colores de otra paleta, en orden."""
    return tuple(ln._replace(color=color_de(i, paleta)) for i, ln in enumerate(lineas))


def cambiar_linea(lineas: tuple[Linea, ...], indice: int, **campos) -> tuple[Linea, ...]:
    """Copia de las líneas con la número `indice` modificada (color, ancho...)."""
    return tuple(ln._replace(**campos) if i == indice else ln for i, ln in enumerate(lineas))


def texto_medidas(m: dict[str, float], unidad: str) -> str:
    """Texto corto con radio, d y ángulo de una línea (sin número: la identifica el color)."""
    return (f"r = {m['radio']:.4g} {unidad_reciproca(unidad)}   "
            f"d = {m['d']:.4g} {unidad}   {m['angulo']:.1f}°")


def tabla_resultados(lineas: list[Linea], unidad: str) -> list[dict[str, object]]:
    """Una fila por línea con número, color, extremos y medidas."""
    filas = []
    for i, ln in enumerate(lineas):
        m = medir(ln)
        filas.append({
            "linea": i + 1,
            "color": ln.color,
            "ancho": ln.ancho,
            "x0": ln.x0, "y0": ln.y0, "x1": ln.x1, "y1": ln.y1,
            f"diametro_1/{unidad}": m["diametro"],
            f"radio_1/{unidad}": m["radio"],
            f"d_{unidad}": m["d"],
            "angulo_grados": m["angulo"],
            "deteccion": "automatica" if ln.mancha else "manual",
            "senal_sigmas": round(ln.mancha.senal, 1) if ln.mancha else "",
        })
    return filas


# --------------------------------------------------------------- dibujo


def _contorno(ancho: float = 3.0):
    """Borde negro para que un texto o una línea blanca se vean sobre la imagen."""
    import matplotlib.patheffects as pe

    return [pe.withStroke(linewidth=ancho, foreground="black")]


def dibujar_lineas(ax, lineas, unidad: str, resaltada: int = -1,
                   tam_texto: float = TAM_RESULTADOS,
                   opacidad: float = OPACIDAD_DEFECTO) -> list:
    """Dibuja las líneas y, arriba a la derecha, sus medidas en el mismo color.

    Las líneas trazadas a mano se dibujan como segmento; los picos
    detectados, solo como su región pintada (los dos spots del par), con
    la `opacidad` elegida.

    `resaltada` es el índice de una línea a dibujar más gruesa (la que
    está seleccionada en la tabla), o -1. `tam_texto` es el tamaño de
    letra de las etiquetas, en puntos. Devuelve los artistas creados.
    """
    artistas = []
    for i, ln in enumerate(lineas):
        ancho = ln.ancho * (2 if i == resaltada else 1)
        if ln.mancha is not None:
            # Pico detectado: se pinta su región, sin línea (no tapa el spot ni los
            # armónicos que caen en la misma dirección)
            for mancha in (ln.mancha, ln.mancha.opuesta()):
                artistas += dibujar_mancha(ax, mancha, ln.color, opacidad)
        else:
            (l,) = ax.plot([ln.x0, ln.x1], [ln.y0, ln.y1], color=ln.color, lw=ancho,
                           path_effects=_contorno(ancho + 1.5), solid_capstyle="round")
            artistas.append(l)
        # Etiqueta arriba a la derecha, una debajo de la otra
        e = ax.annotate(texto_medidas(medir(ln), unidad), xy=(1, 1),
                        xycoords="axes fraction", xytext=(-6, -6 - 1.9 * tam_texto * i),
                        textcoords="offset points", ha="right", va="top",
                        color=ln.color, fontsize=tam_texto, fontweight="bold",
                        bbox=dict(boxstyle="square,pad=0.2", fc="black", ec="none", alpha=0.6))
        artistas.append(e)
    return artistas


def dibujar_mancha(ax, mancha: Mancha, color: str, opacidad: float = OPACIDAD_DEFECTO) -> list:
    """Pinta la región de un pico con el color de su etiqueta, sin borde.

    `opacidad` va de 0 (transparente) a 1 (color lleno).
    """
    from matplotlib.colors import to_rgba

    rgba = np.zeros(mancha.mascara.shape + (4,))
    rgba[mancha.mascara] = to_rgba(color, opacidad)
    return [ax.imshow(rgba, extent=mancha.extent, origin="upper",
                      interpolation="nearest", zorder=1.5)]


TITULO_PICOS = "Picos y mediciones"


def preparar_panel_picos(ax, fft: Fft) -> None:
    """Panel donde aparecen los picos elegidos: fondo negro del tamaño de la FFT y el centro marcado.

    Sobre fondo negro los picos se ven aunque sean chicos, y la FFT queda
    limpia en su propio panel para compararla.
    """
    ax.imshow(np.zeros((2, 2)), cmap="gray", vmin=0, vmax=1, extent=fft.extent)
    ax.set_autoscale_on(False)
    ax.plot([0], [0], marker="+", ms=12, mew=1.2, color="0.6")
    ax.set_title(TITULO_PICOS)
    ax.set_axis_off()


def largo_redondo(objetivo: float) -> float:
    """Mayor valor 1, 2 o 5 x 10^n que no supera `objetivo`."""
    exp = np.floor(np.log10(objetivo))
    return max(m * 10 ** exp for m in (1, 2, 5) if m * 10 ** exp <= objetivo)


def dibujar_barra_reciproca(ax, unidad: str, tam: float = TAM_ESCALA) -> list:
    """Barra de escala en nm⁻¹ abajo a la izquierda, según el zoom actual."""
    x0, x1 = ax.get_xlim()
    yb, yt = ax.get_ylim()  # (abajo, arriba) en pantalla
    ancho_x, alto_y = x1 - x0, yt - yb
    largo = largo_redondo(abs(ancho_x) / 5)
    xa = x0 + 0.05 * ancho_x
    ya = yb + 0.06 * alto_y
    grosor = 0.45 * tam  # el grosor de la barra acompaña al tamaño del texto
    (barra,) = ax.plot([xa, xa + largo], [ya, ya], color="white", lw=grosor,
                       solid_capstyle="butt", path_effects=_contorno(grosor + 2))
    texto = ax.annotate(f"{largo:g} {unidad_reciproca(unidad)}", (xa + largo / 2, ya),
                        xytext=(0, grosor), textcoords="offset points",
                        color="white", ha="center", va="bottom", fontsize=tam,
                    fontweight="bold", path_effects=_contorno(2))
    return [barra, texto]


def dibujar_barra_escala(ax, img: Imagen, tam: float = TAM_ESCALA) -> list:
    """Barra de escala (nm o µm) abajo a la izquierda de la imagen original.

    Devuelve los artistas creados (vacío si la imagen no tiene escala).
    """
    if img.unidad == "px":
        return []
    filas, cols = img.datos.shape
    largo = largo_redondo(cols * img.pixel / 8)  # en nm
    # Desde 1 µm se escribe en µm: "500 nm", pero "2 µm" en vez de "2000 nm"
    texto = f"{largo / 1000:g} µm" if largo >= 1000 else f"{largo:g} nm"
    x0, y0 = 0.05 * cols, 0.93 * filas
    grosor = 0.45 * tam
    (barra,) = ax.plot([x0, x0 + largo / img.pixel], [y0, y0], color="white", lw=grosor,
                       solid_capstyle="butt", path_effects=_contorno(grosor + 2))
    etiqueta = ax.annotate(texto, (x0 + largo / img.pixel / 2, y0), xytext=(0, grosor),
                           textcoords="offset points", color="white", ha="center",
                           va="bottom", fontsize=tam, fontweight="bold",
                           path_effects=_contorno(2))
    return [barra, etiqueta]


def dibujar_roi(ax, roi: Roi) -> list:
    """Contorno amarillo que marca la ROI sobre la imagen original."""
    from matplotlib.patches import Polygon, Rectangle

    if roi.poligono is not None:
        return [ax.add_patch(Polygon(roi.poligono, closed=True, fill=False, ec="yellow", lw=2))]
    return [ax.add_patch(Rectangle((roi.col0 - 0.5, roi.fila0 - 0.5), roi.col1 - roi.col0,
                                   roi.fila1 - roi.fila0, fill=False, ec="yellow", lw=2))]


# -------------------------------------------------------------- guardado


def guardar_csv(filas: list[dict[str, object]], destino: Path) -> Path:
    """Guarda la tabla de resultados en CSV (separador coma, UTF-8)."""
    if not filas:
        raise ValueError("No hay líneas para guardar.")
    with open(destino, "w", newline="", encoding="utf-8-sig") as f:
        escritor = csv.DictWriter(f, fieldnames=list(filas[0].keys()))
        escritor.writeheader()
        for fila in filas:
            escritor.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in fila.items()})
    return destino


def figura_resultados(img: Imagen, roi: Roi, fft: Fft, lineas: list[Linea], limites_fft=None,
                      tam_resultados: float = TAM_RESULTADOS, tam_escala: float = TAM_ESCALA,
                      opacidad: float = OPACIDAD_DEFECTO):
    """Figura de tres paneles: imagen original (ROI marcada), FFT limpia y
    picos/mediciones (sobre fondo negro, con el mismo zoom que la FFT).

    `limites_fft` = (xmin, xmax, ymin, ymax) para guardar la FFT con el
    mismo zoom que se ve en pantalla; si es None se muestra entera.
    Devuelve la figura de matplotlib (sin mostrarla).
    """
    from matplotlib.figure import Figure

    fig = Figure(figsize=(22, 8), dpi=120)
    ax_img, ax_fft, ax_picos = fig.subplots(1, 3)
    fig.suptitle(img.ruta.stem, fontsize=15)

    vmin, vmax = limites_contraste(img.datos, PERCENTILES_IMAGEN)
    ax_img.imshow(img.datos, cmap="gray", vmin=vmin, vmax=vmax)
    dibujar_roi(ax_img, roi)
    ax_img.set_title("Imagen original (ROI en amarillo)")
    ax_img.set_axis_off()
    dibujar_barra_escala(ax_img, img, tam_escala)

    fvmin, fvmax = limites_contraste(fft.magnitud, PERCENTILES_FFT)
    ax_fft.imshow(fft.magnitud, cmap="gray", vmin=fvmin, vmax=fvmax, extent=fft.extent)
    ax_fft.set_autoscale_on(False)
    ax_fft.set_title("FFT de la ROI")
    ax_fft.set_axis_off()
    preparar_panel_picos(ax_picos, fft)
    for ax in (ax_fft, ax_picos):
        if limites_fft is not None:
            ax.set_xlim(limites_fft[0], limites_fft[1])
            ax.set_ylim(limites_fft[2], limites_fft[3])
        dibujar_barra_reciproca(ax, img.unidad, tam_escala)
    dibujar_lineas(ax_picos, lineas, img.unidad, tam_texto=tam_resultados, opacidad=opacidad)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.88, bottom=0.02, wspace=0.04)
    return fig


CAMPO_PNG = "Description"  # campo de texto del .png donde van los metadatos
PPP_PDF = 300  # resolución de las imágenes dentro del .pdf (los textos y las líneas son vectores)


def guardar_figura(fig, ruta: Path, ppp: int, metadatos: str) -> Path:
    """Guarda la figura en `ruta` (.png, con `metadatos` adentro) y, con el mismo nombre, en un .pdf para LaTeX."""
    ruta = Path(ruta)
    fig.savefig(ruta, dpi=ppp, metadata={CAMPO_PNG: metadatos})
    fig.savefig(ruta.with_name(ruta.name[:-len(ruta.suffix)] + ".pdf"), dpi=PPP_PDF)
    return ruta


def texto_metadatos(figura: str, bloques) -> str:
    """Metadatos de una figura: programa, qué figura es, fecha y un bloque por (título, [(dato, valor)])."""
    from datetime import datetime
    partes = ["Programa = Medidor de redes HRTEM", f"Figura = {figura}",
              f"Guardado = {datetime.now():%Y-%m-%d %H:%M}"]
    for titulo, datos in bloques:
        partes += ["", f"[{titulo}]"] + [f"{a} = {b}" for a, b in datos]
    return "\n".join(partes) + "\n"


def bloques_medicion(img: Imagen, roi: Roi, lineas: list[Linea], hann: bool) -> list:
    """La imagen, la zona de análisis y lo medido en cada línea, para `texto_metadatos`."""
    def n(v, dec):
        return f"{v:.{dec}f}".replace(".", ",")
    filas, cols = img.datos.shape
    ancho, alto = roi.col1 - roi.col0, roi.fila1 - roi.fila0
    con_escala = img.unidad != "px"
    imagen = [("Archivo", img.ruta.name), ("Tamaño (px)", f"{cols} × {filas}"),
              ("Tamaño de píxel", f"{img.pixel:.6g} {img.unidad}".replace(".", ",") if con_escala else "sin escala")]
    zona = [("Forma", "libre (se da el rectángulo que la contiene)" if roi.poligono is not None else "rectangular"),
            ("Columnas (px)", f"{roi.col0} a {roi.col1}"), ("Filas (px)", f"{roi.fila0} a {roi.fila1}")]
    if con_escala:
        zona.append((f"Tamaño ({img.unidad})", f"{n(ancho * img.pixel, 2)} × {n(alto * img.pixel, 2)}"))
    zona.append(("Ventana de Hann", "sí" if hann else "no"))
    u = img.unidad
    medidas = [(f"Línea {i}", f"{n(m['radio'], 4)}; {n(m['d'], 4)}; {n(m['angulo'], 2)}; "
                              f"{'automática' if ln.mancha else 'manual'}")
               for i, ln in enumerate(lineas, 1) for m in (medir(ln),)]
    return [("Imagen", imagen), ("Zona de análisis (ROI)", zona),
            (f"Mediciones: distancia al centro ({unidad_reciproca(u)}); d ({u}); ángulo (°); detección", medidas)]


def guardar_resultados(img: Imagen, roi: Roi, fft: Fft, lineas: list[Linea], carpeta: Path,
                       limites_fft=None, tam_resultados: float = TAM_RESULTADOS,
                       tam_escala: float = TAM_ESCALA, opacidad: float = OPACIDAD_DEFECTO,
                       hann: bool = True) -> Path:
    """Crea `carpeta` (no tiene que existir) y guarda ahí la tabla CSV y la figura (.png y .pdf)."""
    carpeta = Path(carpeta)
    tabla = tabla_resultados(lineas, img.unidad)
    fig = figura_resultados(img, roi, fft, lineas, limites_fft, tam_resultados, tam_escala, opacidad)
    carpeta.mkdir(parents=True)
    guardar_csv(tabla, carpeta / f"{img.ruta.stem}_mediciones.csv")
    guardar_figura(fig, carpeta / f"{img.ruta.stem}_FFT.png", 120, texto_metadatos(
        "Imagen, FFT y mediciones", bloques_medicion(img, roi, lineas, hann)))
    return carpeta
