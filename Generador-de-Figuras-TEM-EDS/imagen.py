"""Lectura de imágenes de microscopía, barra de escala y huella del archivo.

Copia de las partes de `fft_core.py` y `fft_analisis.py` de Medidor-de-Redes-HRTEM: si se corrige
algo acá, corregirlo también allá.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import NamedTuple

import numpy as np

FORMATOS_DM: tuple[str, ...] = (".dm3", ".dm4")
FORMATOS_RASTER: tuple[str, ...] = (".tif", ".tiff", ".png", ".jpg", ".jpeg", ".bmp")
FORMATOS: tuple[str, ...] = FORMATOS_DM + FORMATOS_RASTER
# Conversión de unidades de longitud a nm
_A_NM: dict[str, float] = {"nm": 1.0, "µm": 1e3, "um": 1e3, "Å": 0.1, "A": 0.1, "pm": 1e-3}


class Imagen(NamedTuple):
    """Imagen cargada: datos 2D y tamaño de píxel."""

    datos: np.ndarray  # 2D, float64
    pixel: float  # tamaño de píxel en `unidad`
    unidad: str  # "nm" o "px"
    ruta: Path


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


def limites_contraste(datos: np.ndarray, percentiles: tuple[float, float]) -> tuple[float, float]:
    """Valores (vmin, vmax) para mostrar una imagen con buen contraste."""
    lo, hi = np.percentile(datos, percentiles)
    return (float(lo), float(hi)) if hi > lo else (float(datos.min()), float(datos.max()) + 1e-12)


def _contorno(ancho: float = 3.0):
    """Borde negro para que un texto o una línea blanca se vean sobre la imagen."""
    import matplotlib.patheffects as pe

    return [pe.withStroke(linewidth=ancho, foreground="black")]


def largo_redondo(objetivo: float) -> float:
    """Mayor valor 1, 2 o 5 x 10^n que no supera `objetivo`."""
    exp = np.floor(np.log10(objetivo))
    return max(m * 10 ** exp for m in (1, 2, 5) if m * 10 ** exp <= objetivo)


def dibujar_barra_escala(ax, img: Imagen, tam: float = 12.0) -> list:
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


def huella(ruta: str | Path) -> dict:
    """Tamaño y código SHA-1 de un archivo, para reconocerlo aunque se mueva."""
    ruta = Path(ruta)
    return {"bytes": ruta.stat().st_size, "sha1": hashlib.sha1(ruta.read_bytes()).hexdigest()}


def es_la_imagen(ruta: str | Path, imagen: dict) -> bool:
    """True si el archivo existe y es el mismo que se analizó."""
    ruta = Path(ruta)
    return (ruta.is_file() and ruta.stat().st_size == imagen["bytes"]
            and huella(ruta)["sha1"] == imagen["sha1"])


def buscar_imagen(imagen: dict, ruta_analisis: str | Path) -> Path | None:
    """La imagen original: donde estaba, junto al análisis o una carpeta más arriba."""
    original, carpeta = Path(imagen["ruta"]), Path(ruta_analisis).resolve().parent
    lugares = (original, carpeta / original.name, carpeta.parent / original.name)
    return next((r for r in lugares if es_la_imagen(r, imagen)), None)
