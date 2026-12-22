"""De .dm3/.dm4 a .png: lectura, contraste, barra de escala y metadatos (funciones puras, sin ventana).

La lectura y la barra de escala siguen el mismo criterio que Medidor-de-Redes-HRTEM.
"""

from __future__ import annotations

import re
from datetime import datetime
from pathlib import Path
from typing import NamedTuple

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from PIL.PngImagePlugin import PngInfo

PROGRAMA = "Convertidor de DM3"
CAMPO_PNG = "Description"  # el mismo campo en todos los programas; lo lee Extractor-de-Metadatos
FORMATOS = (".dm3", ".dm4")
_A_NM = {"nm": 1.0, "µm": 1e3, "um": 1e3, "Å": 0.1, "A": 0.1, "pm": 1e-3}

# Datos del microscopio que pasan al .png: (nombre, ruta dentro de la imagen). Solo los que el archivo trae.
DATOS_DM = (
    ("Muestra", "Session Info.Specimen"), ("Operador", "Session Info.Operator"),
    ("Microscopio", "Session Info.Microscope"), ("Fecha", "DataBar.Acquisition Date"),
    ("Hora", "DataBar.Acquisition Time"), ("Tensión", "Microscope Info.Formatted Voltage"),
    ("Modo de iluminación", "Microscope Info.Illumination Mode"),
    ("Modo de imagen", "Microscope Info.Imaging Mode"),
    ("Magnificación indicada", "Microscope Info.Formatted Indicated Mag"),
    ("Cámara", "DataBar.Device Name"), ("Binning", "DataBar.Binning"),
    ("Tiempo de exposición (s)", "DataBar.Exposure Time (s)"),
)


class Imagen(NamedTuple):
    """Una imagen de microscopía."""
    ruta: Path
    cuentas: np.ndarray  # 2D
    pixel_nm: float | None  # None si el archivo no trae la calibración en una unidad de longitud
    datos: tuple[tuple[str, str], ...]  # datos del microscopio (nombre, valor)


class Opciones(NamedTuple):
    """Cómo se convierte."""
    oscuros: float = 0.1  # % de píxeles que van a negro
    claros: float = 0.1  # % de píxeles que van a blanco
    barra: bool = True


def leer(ruta: str | Path) -> Imagen:
    """Abre un .dm3 o .dm4. Si es una pila de imágenes, toma la primera. ValueError si no se puede leer."""
    from ncempy.io import dm

    ruta = Path(ruta)
    if ruta.suffix.lower() not in FORMATOS:
        raise ValueError("no es un .dm3 ni un .dm4.")
    try:
        with dm.fileDM(str(ruta)) as f:
            ds = f.getDataset(0)
            tags = {k.lstrip("."): v for k, v in f.allTags.items()}
        cuentas = np.asarray(ds["data"], dtype=np.float64)
        pixel, unidad = float(ds["pixelSize"][-1]), str(ds["pixelUnit"][-1]).strip()
    except OSError:
        raise
    except Exception as e:  # noqa: BLE001 - ncempy lanza errores de muchos tipos
        raise ValueError(f"el archivo está dañado o es de una versión desconocida ({e}).") from e
    while cuentas.ndim > 2:
        cuentas = cuentas[0]
    if cuentas.ndim != 2 or not np.isfinite(cuentas).all():
        raise ValueError("no contiene una imagen de dos dimensiones.")
    return Imagen(ruta, cuentas, pixel * _A_NM[unidad] if unidad in _A_NM and pixel > 0 else None, _datos(tags))


def _datos(tags: dict) -> tuple[tuple[str, str], ...]:
    """Los DATOS_DM que trae el archivo, tomados de la imagen y no de la miniatura."""
    cuantos: dict[str, int] = {}
    for k in tags:
        if m := re.match(r"ImageList\.\d+\.ImageTags\.", k):
            cuantos[m[0]] = cuantos.get(m[0], 0) + 1
    if not cuantos:
        return ()
    raiz = max(cuantos, key=cuantos.get)
    pares = ((n, " ".join(str(tags.get(raiz + c, "")).split())) for n, c in DATOS_DM)
    return tuple((n, v) for n, v in pares if v)


def limites(cuentas: np.ndarray, op: Opciones) -> tuple[float, float]:
    """(cuentas que van a negro, cuentas que van a blanco), según el % de píxeles de cada extremo."""
    negro, blanco = np.percentile(cuentas, (op.oscuros, 100 - op.claros))
    return float(negro), float(blanco)


def a_grises(cuentas: np.ndarray, negro: float, blanco: float) -> np.ndarray:
    """Cuentas → 256 grises: 0 hasta `negro`, 255 desde `blanco` y proporcional entre los dos."""
    if blanco <= negro:  # imagen de un solo valor
        return np.zeros(cuentas.shape, np.uint8)
    return np.rint(np.clip((cuentas - negro) / (blanco - negro), 0, 1) * 255).astype(np.uint8)


def largo_redondo(objetivo: float) -> float:
    """El mayor 1, 2 o 5 × 10ⁿ que no supera `objetivo`."""
    exp = np.floor(np.log10(objetivo))
    return float(max(m * 10 ** exp for m in (1, 2, 5) if m * 10 ** exp <= objetivo))


def _fuente(alto: int):
    try:
        return ImageFont.truetype("arialbd.ttf", alto)
    except OSError:
        return ImageFont.load_default(alto)


def dibujar_barra(im: Image.Image, pixel_nm: float) -> str:
    """Barra de escala blanca con borde negro, abajo a la izquierda. Devuelve el largo escrito."""
    ancho, alto = im.size
    largo = largo_redondo(ancho * pixel_nm / 8)
    texto = f"{largo / 1000:g} µm" if largo >= 1000 else f"{largo:g} nm"
    d, borde = ImageDraw.Draw(im), max(1, round(ancho / 700))
    x, y, grosor, px = round(0.05 * ancho), round(0.94 * alto), max(2, round(ancho / 130)), round(largo / pixel_nm)
    d.rectangle((x - borde, y - borde, x + px - 1 + borde, y + grosor - 1 + borde), fill=0)
    d.rectangle((x, y, x + px - 1, y + grosor - 1), fill=255)
    d.text((x + px / 2, y - 2 * borde), texto, fill=255, font=_fuente(max(10, round(ancho / 28))), anchor="mb",
           stroke_width=borde, stroke_fill=0)
    return texto


def convertir(img: Imagen, op: Opciones) -> tuple[Image.Image, str]:
    """(imagen de 8 bits con todos los píxeles del original, metadatos como texto)."""
    negro, blanco = limites(img.cuentas, op)
    im = Image.fromarray(a_grises(img.cuentas, negro, blanco))
    barra = dibujar_barra(im, img.pixel_nm) if op.barra and img.pixel_nm else None
    partes = [f"Programa = {PROGRAMA}", f"Guardado = {datetime.now():%Y-%m-%d %H:%M}",
              "", "[Imagen original]", f"Archivo = {img.ruta.name}",
              f"Tamaño original (px) = {im.width} × {im.height}"]
    if img.pixel_nm:
        partes.append(f"Tamaño de píxel (nm) = {img.pixel_nm:.6g}")
    partes += [f"{n} = {v}" for n, v in img.datos]
    partes += ["", "[Conversión]", f"Negro (cuentas) = {negro:.6g}", f"Blanco (cuentas) = {blanco:.6g}",
               f"Píxeles más oscuros recortados (%) = {op.oscuros:g}",
               f"Píxeles más claros recortados (%) = {op.claros:g}"]
    if barra:
        partes.append(f"Barra de escala = {barra}")
    return im, "\n".join(partes)


def guardar(im: Image.Image, metadatos: str, ruta: Path) -> None:
    """Escribe el .png con sus metadatos adentro."""
    info = PngInfo()
    info.add_itxt(CAMPO_PNG, metadatos)
    im.save(ruta, "PNG", pnginfo=info)
