"""Búsqueda de fases en COD (Crystallography Open Database, www.crystallography.net).

1. Se pide la lista de fichas: con solo esos elementos o parte (una consulta por combinación),
   con todos esos y hasta N más, o por el nombre o la celda (una sola consulta).
2. Con la celda de cada ficha (sin bajarla) se ve qué tan bien caen sus líneas en los picos.
3. Se bajan de a una las mejores, para compararlas con intensidades (xrd_core.sugerir). Si
   entre las últimas sigue habiendo fases buenas o parciales, se siguen bajando de a BLOQUE.

A COD solo se le manda lo que se escribe para buscar y números de ficha. Las respuestas se guardan
en %LOCALAPPDATA%\\analizador-xrd\\cod (nombre anterior del programa) para no pedirlas dos veces.
"""

from __future__ import annotations

import http.client
import json
import math
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from itertools import combinations
from pathlib import Path
from typing import NamedTuple

import numpy as np

import cristal as cr
import xrd_core as dx

SERVIDOR = "www.crystallography.net"
CACHE = Path(os.environ.get("LOCALAPPDATA", Path.home())) / "analizador-xrd" / "cod"  # conserva lo ya descargado
PAUSA = 0.5  # s entre pedidos: COD corta a quien pide muy seguido
DIAS_CACHE = 30  # la lista de fichas se vuelve a pedir después de esto
MAX_ELEMENTOS = 8  # es lo que admite la búsqueda de COD
MAX_FICHAS = 1500  # por combinación de elementos (los orgánicos tienen miles)
MAX_FICHAS_OTROS = 3000  # en una búsqueda «todos estos y hasta N más»
OTROS_DEFECTO = 2  # N: cuántos elementos más puede tener la ficha
BLOQUE = 10  # fichas que se agregan a la comparación si entre las últimas hubo buenas
MAX_VECES = 3  # se comparan hasta 3 veces las «Fichas a comparar»
VOLUMEN_MAX = 5000.0  # Å³: con celdas más grandes coincide cualquier pico
AMBIENTE_K = (250.0, 350.0)
AMBIENTE_KPA = 1000.0


class Entrada(NamedTuple):
    """Una ficha de COD, sin las posiciones atómicas."""
    codigo: str
    formula: str
    nombre: str
    grupo: str
    celda: tuple[float, ...]
    volumen: float
    cita: str
    ambiente: bool  # medida a presión y temperatura ambiente (o sin indicar)
    puntaje: float = 0.0  # coincidencia de la celda con los picos
    parecidas: int = 1  # fichas casi iguales que representa


class SinConexion(Exception):
    """No se pudo llegar al servidor de COD."""
    pass


# ------------------------------------------------------------- consultas


class Servidor:
    """Pedidos a COD de a uno, con pausa y reintentos. Usa el proxy de Windows, si hay."""

    def __init__(self):
        self.ultimo = 0.0

    def pedir(self, camino: str, intentos: int = 4) -> bytes:
        pedido = urllib.request.Request(f"https://{SERVIDOR}{camino}",
                                        headers={"User-Agent": "python-urllib"})
        for i in range(intentos):
            time.sleep(max(0.0, self.ultimo + PAUSA - time.time()))
            try:
                with urllib.request.urlopen(pedido, timeout=40) as r:
                    return r.read()
            except urllib.error.HTTPError as e:
                error = f"respondió con el error {e.code}"
                if e.code == 404:
                    break
            except (OSError, http.client.HTTPException) as e:
                motivo = getattr(e, "reason", e)
                error = f"no responde ({type(motivo).__name__})"
            finally:
                self.ultimo = time.time()
            if i < intentos - 1:
                time.sleep(2 ** i)
        raise SinConexion(f"COD {error}")


def combinaciones(elementos) -> tuple[tuple[str, ...], ...]:
    """Fe, Co, O -> Fe; Co; O; Co-Fe; … ; Co-Fe-O."""
    el = sorted(elementos)
    return tuple(c for n in range(1, len(el) + 1) for c in combinations(el, n))


def _num(v) -> float | None:
    """Número de un texto de COD, o None."""
    try:
        return float(re.sub(r"\(.*", "", str(v)))
    except ValueError:
        return None


def _entrada(d: dict) -> Entrada | None:
    """None si no sirve para calcular el difractograma."""
    celda = tuple(_num(d[k]) for k in ("a", "b", "c", "alpha", "beta", "gamma"))
    if None in celda or "has coordinates" not in (d["flags"] or "") or d["duplicateof"]:
        return None
    temp = _num(d["diffrtemp"] or d["celltemp"])
    pres = _num(d["diffrpressure"] or d["cellpressure"])
    autor = (d["authors"] or "").split(",")[0].split(";")[0].strip()
    return Entrada(
        d["file"], (d["formula"] or "").strip("- "), d["mineral"] or d["chemname"] or "",
        d["sg"] or "?", celda, abs(float(np.linalg.det(cr.matriz_celda(*celda)))),
        ", ".join(t for t in (autor, d["year"] or "") if t),
        (temp is None or AMBIENTE_K[0] <= temp <= AMBIENTE_K[1])
        and (pres is None or pres <= AMBIENTE_KPA))


def _consultar(nombre: str, consulta: str, servidor: Servidor, contar: bool = True,
               limite: int = MAX_FICHAS) -> tuple[Entrada, ...]:
    """Las fichas que devuelve COD, o la copia local si tiene menos de DIAS_CACHE días.

    Antes se cuentan (si `contar`): con más de `limite` no se piden, porque la respuesta
    sería enorme.
    """
    archivo = CACHE / "listas" / f"{nombre}.json"
    if archivo.is_file() and time.time() - archivo.stat().st_mtime < DIAS_CACHE * 86400:
        crudas = json.loads(archivo.read_text(encoding="utf-8"))
    else:
        if contar:
            total = int(servidor.pedir(f"/cod/result?format=count&{consulta}"))
            if total > limite:
                raise ValueError(f"{nombre}: {total} fichas, son demasiadas (hasta {limite}).")
        datos = servidor.pedir(f"/cod/result?format=json&{consulta}")
        crudas = json.loads(datos)
        archivo.parent.mkdir(parents=True, exist_ok=True)
        archivo.write_bytes(datos)
    return tuple(e for e in map(_entrada, crudas) if e)


def listar(elementos: tuple[str, ...], servidor: Servidor) -> tuple[Entrada, ...]:
    """Fichas que tienen exactamente esos elementos."""
    n = len(elementos)
    consulta = "&".join(f"el{i}={e}" for i, e in enumerate(elementos, 1)) + \
        f"&strictmin={n}&strictmax={n}"
    return _consultar("-".join(elementos), consulta, servidor, {"C", "H"} <= set(elementos))


def listar_con_otros(elementos: tuple[str, ...], otros: int, servidor: Servidor
                     ) -> tuple[Entrada, ...]:
    """Fichas que tienen todos esos elementos y hasta `otros` más. Una sola consulta.

    Es como la búsqueda del sitio de COD, con dos límites para que no sean miles: la cantidad
    de elementos más y el volumen de la celda (hasta VOLUMEN_MAX).
    """
    el = sorted(elementos)
    consulta = "&".join(f"el{i}={e}" for i, e in enumerate(el, 1)) + \
        f"&strictmax={len(el) + otros}&vmax={VOLUMEN_MAX:g}"
    return _consultar(f"{'-'.join(el)} y hasta {otros} mas", consulta, servidor,
                      limite=MAX_FICHAS_OTROS)


def listar_por(texto: str, celda: dict[str, float], margen: float, servidor: Servidor
               ) -> tuple[Entrada, ...]:
    """Fichas con ese texto (nombre, mineral o título) y con esos lados de celda ± margen %.

    `celda` tiene los lados que se conocen, p. ej. {"a": 3.11, "c": 22.6}. No importan los
    elementos: una fase de la misma estructura con otros metales también sirve para indexar.
    """
    partes = [("text", texto)] if texto else []
    for lado, v in celda.items():
        partes += [(f"{lado}min", f"{v * (1 - margen / 100):.4f}"),
                   (f"{lado}max", f"{v * (1 + margen / 100):.4f}")]
    consulta = urllib.parse.urlencode(partes)
    return _consultar("por " + re.sub(r"[^\w.-]+", " ", consulta)[:100], consulta, servidor)


def elementos_de(e: Entrada) -> set[str]:
    """Los elementos de la fórmula de la ficha."""
    return set(re.findall(r"[A-Z][a-z]?", e.formula))


def con_elementos(entradas, elementos: frozenset[str]) -> tuple[Entrada, ...]:
    """Solo las que no tienen otros elementos. Sin elementos, todas."""
    return tuple(e for e in entradas if not elementos or elementos_de(e) <= elementos)


def con_otros(entradas, elementos: frozenset[str], otros: int) -> tuple[Entrada, ...]:
    """Solo las que tienen todos esos elementos y hasta `otros` más. Sin elementos, todas."""
    return tuple(e for e in entradas if not elementos or (
        elementos <= elementos_de(e) and len(elementos_de(e) - elementos) <= otros))


def nombre_archivo(e: Entrada) -> str:
    """Código de COD y fórmula, sin los símbolos que Windows no acepta en un nombre."""
    formula = re.sub(r"[^A-Za-z0-9.()+-]", "", e.formula)
    return f"{e.codigo}-{formula}.cif" if formula else f"{e.codigo}.cif"


def bajar(e: Entrada, servidor: Servidor) -> Path:
    """La ficha .cif, de la copia local o de COD."""
    ruta = CACHE / nombre_archivo(e)
    if not ruta.is_file():
        datos = servidor.pedir(f"/cod/{int(e.codigo)}.cif")
        if b"_cell_length_a" not in datos:
            raise ValueError("la respuesta no es una ficha .cif")
        ruta.parent.mkdir(parents=True, exist_ok=True)
        ruta.write_bytes(datos)
    return ruta


# ------------------------------------------- preselección por la celda


def lineas_de_celda(e: Entrada, dmin: float) -> tuple[np.ndarray, np.ndarray]:
    """(d, parte que depende de c) posibles: solo la celda y el centrado, no otras extinciones."""
    B = np.linalg.inv(cr.matriz_celda(*e.celda)).T
    lados = [range(-int(v / dmin) - 1, int(v / dmin) + 2) for v in e.celda[:3]]
    h, k, l = (m.ravel() for m in np.meshgrid(*lados, indexing="ij"))
    centrado = {
        "I": (h + k + l) % 2 == 0, "A": (k + l) % 2 == 0, "B": (h + l) % 2 == 0,
        "C": (h + k) % 2 == 0, "F": ((h + k) % 2 == 0) & ((k + l) % 2 == 0),
        "R": ((-h + k + l) % 3 == 0) | (abs(e.celda[5] - 120) > 0.1),
    }.get(e.grupo.strip()[:1], np.ones(len(h), bool))
    hkl = np.stack([h, k, l], 1)[centrado]
    g = np.linalg.norm(hkl @ np.asarray(B).T, axis=1)
    ok = (g > 1e-6) & (g <= 1 / dmin)
    g, cuales = np.unique(np.round(g[ok], 5), return_index=True)
    return 1 / g, dx.parte_del_eje_c(hkl[ok][cuales], 1 / g, e.celda[2])


def puntaje_celda(e: Entrada, picos, tolerancia: float) -> float:
    """Cuánto mejor que por azar caen las líneas de la celda en los picos.

    Cada pico que coincide suma −log10(p), con p la probabilidad de que una línea caiga ahí
    por casualidad (celdas grandes: muchas líneas, p ≈ 1, no suma). Se resta lo esperado
    por azar. Se usa el mejor corrimiento dentro de la tolerancia: común, o con a y c por
    separado si la celda lo permite y así explica PICOS_POR_EJE picos más, como en
    xrd_core.corrimiento_comun.
    """
    if e.volumen > VOLUMEN_MAX or not picos:
        return 0.0
    dp = np.array([p.d for p in picos])
    d, parte_c = lineas_de_celda(e, float(dp.min()) * 0.94)
    if len(d) == 0:
        return 0.0
    vent = dx._ventana(np.array([p.dos_theta for p in picos]))
    dif = 100 * (dp[:, None] / d[None, :] - 1)
    azar = 1 - np.exp(-np.maximum((np.abs(dif) < 6).sum(axis=1), 0.5) / 12 * 2 * vent)
    suma = -np.log10(np.maximum(azar, 1e-9))
    i, j = np.nonzero(np.abs(dif) <= tolerancia + 0.1 + vent[:, None])  # las demás no llegan
    cerca, w, margen = dif[i, j], parte_c[j], vent[i]

    def probar(a: float, c: float) -> tuple[float, int]:
        """(puntaje, picos que coinciden) con ese corrimiento, en %."""
        esperado = a if a == c else 100 * (
            ((1 - w) / (1 + a / 100) ** 2 + w / (1 + c / 100) ** 2) ** -0.5 - 1)
        vistos = np.unique(i[np.abs(cerca - esperado) <= margen])
        return float(suma[vistos].sum()), len(vistos)

    mejor = max(probar(c, c) for c in np.arange(-tolerancia, tolerancia + 0.05, 0.1))
    if dx.un_eje_distinto(e.celda):
        prueba = np.arange(-tolerancia, tolerancia + 0.1, 0.2)
        libre = max(probar(a, c) for a in prueba for c in prueba)
        if libre[1] >= mejor[1] + dx.PICOS_POR_EJE:
            mejor = max(mejor, libre)
    return mejor[0] - float((azar * suma).sum())


def _clase(e: Entrada) -> tuple:
    """Igual para fichas casi iguales: misma composición, grupo y volumen (1,5 %)."""
    n = {el: float(c or 1) for el, c in re.findall(r"([A-Z][a-z]?)([\d.]*)", e.formula)}
    total = sum(n.values()) or 1
    return (tuple(sorted((el, round(20 * c / total)) for el, c in n.items())),
            re.sub(r"\s|:.*", "", e.grupo), round(math.log(e.volumen) / 0.015))


def preseleccionar(entradas, picos, tolerancia: float, solo_ambiente: bool = True,
                   todas: bool = False) -> tuple[Entrada, ...]:
    """Una ficha por clase, de la que mejor cae en los picos a la que peor.

    Se dejan afuera las que no caen mejor que por azar, salvo con `todas`.
    """
    clases: dict[tuple, list[Entrada]] = {}
    for e in entradas:
        if e.ambiente or not solo_ambiente:
            e = e._replace(puntaje=puntaje_celda(e, picos, tolerancia))
            clases.setdefault(_clase(e), []).append(e)
    mejores = [max(g, key=lambda e: e.puntaje)._replace(parecidas=len(g)) for g in clases.values()]
    return tuple(sorted((e for e in mejores if todas or e.puntaje > 0), key=lambda e: -e.puntaje))


def hay_buenas(r: dx.Sugerencias, fases) -> bool:
    """True si alguna de esas fases está entre las sugeridas como buena o parcial."""
    ids = {id(f) for f in fases}
    return any(id(s.fase) in ids and s.calidad != "pobre" for s in r.lista)
