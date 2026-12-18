"""Archivo de análisis (.anahrtem): pasa el estado de la ventana a datos simples y de vuelta.

Funciones puras, sin ventana. La imagen original no se incluye (son muy pesadas): se guarda
su ruta y una huella (tamaño y SHA-1) para reconocerla.
"""

from __future__ import annotations

import base64
import hashlib
from pathlib import Path

import numpy as np

import fft_core as fc

EXTENSION = ".anahrtem"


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


def _de_linea(ln: fc.Linea) -> dict:
    """Pasa una línea medida a datos simples, para guardarla."""
    d = ln._asdict()
    if ln.mancha is not None:
        d["mancha"] = {"forma": ln.mancha.mascara.shape, "extent": ln.mancha.extent,
                       "senal": ln.mancha.senal,
                       "bits": base64.b64encode(np.packbits(ln.mancha.mascara)).decode("ascii")}
    return d


def _a_linea(d: dict) -> fc.Linea:
    """Inversa de _de_linea."""
    m = d["mancha"]
    if m is not None:
        bits = np.frombuffer(base64.b64decode(m["bits"]), np.uint8)
        mascara = np.unpackbits(bits, count=int(np.prod(m["forma"]))).astype(bool)
        m = fc.Mancha(mascara.reshape(m["forma"]), tuple(m["extent"]), m["senal"])
    return fc.Linea(**(d | {"mancha": m}))


def empaquetar(estado: dict) -> dict:
    """Todo el análisis en datos simples, para guardarlo en un archivo."""
    img = estado["img"]
    return {"imagen": {"ruta": str(img.ruta), "pixel": img.pixel, "unidad": img.unidad,
                       **huella(img.ruta)},
            "roi": estado["roi"]._asdict(), "hann": estado["hann"],
            "lineas": [_de_linea(ln) for ln in estado["lineas"]]}


def desempaquetar(datos: dict, ruta_imagen: str | Path) -> dict:
    """El estado de la ventana, con la FFT recalculada."""
    img = fc.cargar_imagen(ruta_imagen)._replace(pixel=datos["imagen"]["pixel"],
                                                 unidad=datos["imagen"]["unidad"])
    r = datos["roi"]
    roi = fc.Roi(**(r | {"poligono": r["poligono"] and tuple(map(tuple, r["poligono"]))}))
    fft = fc.calcular_fft(fc.recortar(img.datos, roi), img.pixel, img.unidad, datos["hann"],
                          fc.mascara_roi(roi))
    return {"img": img, "roi": roi, "fft": fft, "hann": datos["hann"],
            "lineas": tuple(_a_linea(d) for d in datos["lineas"])}


def mismas_lineas(a, b) -> bool:
    """Compara solo la posición: el color y el espesor no cambian el indexado."""
    return [ln[:4] for ln in a] == [ln[:4] for ln in b]
