"""Dónde guardar un análisis (una carpeta por análisis, sin pisar nunca la anterior) y
escritura del archivo de análisis, que se puede volver a abrir.

El diálogo se abre en la carpeta del archivo analizado y sugiere el nombre de la carpeta
nueva. Si ya existe una con ese nombre, se usa _1, _2, _3…
También sabe dónde está la base de fases (.cif) de esta computadora: se anota en carpetas.ini, al
lado de las carpetas de los programas. Ese archivo no se sube a GitHub.
(Este archivo es igual en Medidor-de-Redes-HRTEM, Indexador-de-Difractogramas y Generador-de-Figuras-TEM-EDS.)
"""

from __future__ import annotations

import configparser
import json
import tempfile
import zipfile
from pathlib import Path
from tkinter import filedialog, messagebox


def con_extension(base: Path, ext: str) -> Path:
    """Agrega la extensión sin tocar los puntos del nombre (Fe0.5 -> Fe0.5.png)."""
    return base.with_name(base.name + ext)


def base_libre(base: str | Path, extensiones=("",)) -> Path:
    """La misma ruta, o con _1, _2, _3… si ya existe con alguna de las extensiones.

    Para una carpeta alcanza con la extensión vacía.
    """
    base = Path(base)
    n, libre = 1, base
    while any(con_extension(libre, e).exists() for e in extensiones):
        libre = base.with_name(f"{base.name}_{n}")
        n += 1
    return libre


def pedir_carpeta(padre, origen: str | Path, sufijo: str) -> Path | None:
    """Pregunta nombre y lugar de la carpeta del análisis. No la crea.

    Devuelve siempre una ruta que no existe, o None si se cancela.
    """
    origen = Path(origen)
    sugerida = base_libre(origen.with_name(origen.stem + sufijo))
    elegida = filedialog.asksaveasfilename(
        parent=padre, title="Guardar análisis: nombre de la carpeta nueva",
        initialdir=str(origen.parent), initialfile=sugerida.name,
        filetypes=[("Carpeta del análisis", "*")], confirmoverwrite=False)
    return base_libre(elegida) if elegida else None


def pedir_archivo(padre, origen: str | Path, nombre: str, ext: str, titulo: str) -> Path | None:
    """Pregunta dónde guardar un archivo suelto; sugiere un nombre libre."""
    origen = Path(origen)
    elegida = filedialog.asksaveasfilename(
        parent=padre, title=titulo, initialdir=str(origen.parent), defaultextension=ext,
        initialfile=con_extension(base_libre(origen.with_name(nombre), (ext,)), ext).name,
        filetypes=[(ext.lstrip(".").upper(), f"*{ext}")])
    if not elegida:
        return None
    ruta = Path(elegida)
    if ruta.exists() and origen.exists() and ruta.samefile(origen):
        messagebox.showerror("Guardar", "Ese es el archivo original: elegí otro nombre.",
                             parent=padre)
        return None
    return ruta


# ------------------------------------------------- archivo de análisis
#
# Es un .zip con otra extensión: analisis.json (todo el estado) y los archivos que hacen
# falta para volver a abrirlo.

VERSION = 1


def escribir_analisis(ruta: str | Path, programa: str, datos: dict,
                      archivos: dict[str, bytes]) -> Path:
    """Guarda el análisis. Escribe aparte y reemplaza al final: si falla, no arruina el anterior."""
    ruta = Path(ruta)
    texto = json.dumps({"programa": programa, "version": VERSION, **datos},
                       ensure_ascii=False, indent=1, default=lambda v: v.tolist())  # numpy
    nuevo = con_extension(ruta, ".tmp")
    try:
        with zipfile.ZipFile(nuevo, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr("analisis.json", texto)
            for nombre, contenido in archivos.items():
                z.writestr(nombre, contenido)
        nuevo.replace(ruta)
    finally:
        nuevo.unlink(missing_ok=True)
    return ruta


def leer_analisis(ruta: str | Path, programa: str) -> tuple[dict, dict[str, bytes]]:
    """(datos, archivos incluidos) de un análisis guardado."""
    try:
        with zipfile.ZipFile(ruta) as z:
            datos = json.loads(z.read("analisis.json"))
            archivos = {n: z.read(n) for n in z.namelist() if n != "analisis.json"}
    except (zipfile.BadZipFile, KeyError, ValueError) as e:
        raise ValueError("No es un archivo de análisis o está dañado.") from e
    if datos.get("programa") != programa:
        raise ValueError(f"Este análisis es del analizador {datos.get('programa')}.")
    if datos["version"] > VERSION:
        raise ValueError("Este análisis se guardó con una versión más nueva del programa.")
    return datos, archivos


# ------------------------------------------------------ base de fases

CONFIGURACION = Path(__file__).resolve().parent.parent / "carpetas.ini"


def carpeta_fases() -> Path | None:
    """La carpeta de fichas .cif anotada en carpetas.ini, o None si no hay o ya no existe."""
    ini = configparser.ConfigParser()
    ini.read(CONFIGURACION, encoding="utf-8")
    texto = ini.get("carpetas", "fases", fallback="").strip()
    return Path(texto) if texto and Path(texto).is_dir() else None


def anotar_carpeta_fases(carpeta: str | Path) -> Path:
    """Guarda en carpetas.ini la carpeta de fichas de esta computadora."""
    ini = configparser.ConfigParser()
    ini.read(CONFIGURACION, encoding="utf-8")
    if not ini.has_section("carpetas"):
        ini.add_section("carpetas")
    ini.set("carpetas", "fases", str(Path(carpeta)))
    with open(CONFIGURACION, "w", encoding="utf-8") as f:
        f.write("; Carpetas de esta computadora. No se sube a GitHub.\n")
        ini.write(f)
    return Path(carpeta)


def pedir_carpeta_fases(padre) -> Path | None:
    """La carpeta de fichas; si no está anotada, la pregunta y la anota. None si se cancela."""
    actual = carpeta_fases()
    if actual is not None:
        return actual
    messagebox.showinfo("Base de fases", "Elegí la carpeta con tus fichas .cif (tu base de fases). "
                        "Se anota en carpetas.ini y no se vuelve a preguntar en esta computadora.",
                        parent=padre)
    c = filedialog.askdirectory(parent=padre, title="Carpeta con tus fichas .cif")
    return anotar_carpeta_fases(c) if c else None


def leer_desde(contenido: bytes, nombre: str, lector):
    """Aplica `lector(ruta)` a un archivo incluido en el análisis."""
    with tempfile.TemporaryDirectory() as carpeta:
        ruta = Path(carpeta) / Path(nombre).name
        ruta.write_bytes(contenido)
        return lector(ruta)
