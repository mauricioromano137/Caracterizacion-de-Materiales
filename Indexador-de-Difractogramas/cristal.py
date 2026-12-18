"""Lectura de fases cristalinas (.cif) y cálculo de sus reflexiones. Funciones puras.

Copia de la parte correspondiente de fft_indexado.py (analizador de HRTEM), para que cada
programa funcione solo con su carpeta. Si se corrige algo acá, corregirlo también allá.

Factor de dispersión f ≈ número atómico: sirve para saber qué reflexiones están permitidas
y cuáles son intensas, no para intensidades cuantitativas.
"""

from __future__ import annotations

import itertools
import math
import re
from pathlib import Path
from typing import NamedTuple

import numpy as np

UMBRAL_PROHIBIDA = 1e-3  # |F|² relativo al máximo por debajo del cual es prohibida

_ELEMENTOS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At "
    "Rn Fr Ra Ac Th Pa U Np Pu"
).split()
NUMERO_ATOMICO = {s: i + 1 for i, s in enumerate(_ELEMENTOS)}

# Colores parecidos a los de VESTA


class Fase(NamedTuple):
    """Lo que se usa de una ficha .cif."""
    nombre: str
    formula: str  # declarada en el .cif
    grupo: str  # Hermann-Mauguin
    celda: tuple[float, float, float, float, float, float]  # a b c (Å), α β γ (°)
    A: np.ndarray  # filas: vectores a, b, c en cartesianas (Å)
    B: np.ndarray  # filas: a*, b*, c* en cartesianas (Å⁻¹, sin 2π)
    rotaciones: np.ndarray  # (n, 3, 3) partes de rotación de la simetría
    elementos: tuple[str, ...]  # de cada átomo de la celda
    fraccionarias: np.ndarray  # (n, 3) posiciones en la celda
    ocupacion: np.ndarray  # (n,)
    aviso: str  # "" si la ficha parece correcta
    ruta: Path
    referencia: str = ""  # p. ej. "COD 5910063 (Wyckoff, 1931)"


def _tokens(texto: str) -> list[str]:
    """Tokens de un .cif: respeta comillas y bloques de texto entre ';'."""
    tokens, bloque = [], None
    for linea in texto.splitlines():
        if bloque is not None:
            if linea.startswith(";"):
                tokens.append("\n".join(bloque))
                bloque = None
            else:
                bloque.append(linea)
            continue
        if linea.startswith(";"):
            bloque = [linea[1:]]
            continue
        if linea.lstrip().startswith("#"):
            continue
        for t in re.findall(r"'[^']*'(?=\s|$)|\"[^\"]*\"(?=\s|$)|\S+", linea):
            tokens.append(t[1:-1] if t[0] in "'\"" and len(t) > 1 else t)
    return tokens


def _leer_campos(texto: str) -> tuple[dict[str, str], list[dict[str, list[str]]]]:
    """Separa los campos sueltos y los bloques loop_ de un .cif."""
    tk = _tokens(texto)
    campos, bucles, i = {}, [], 0
    while i < len(tk):
        t = tk[i]
        if t.lower() == "loop_":
            i += 1
            nombres = []
            while i < len(tk) and tk[i].startswith("_"):
                nombres.append(tk[i].lower())
                i += 1
            valores = []
            while i < len(tk) and not (tk[i].startswith("_") or tk[i].lower() == "loop_"
                                       or tk[i].lower().startswith("data_")):
                valores.append(tk[i])
                i += 1
            n = len(nombres)
            filas = len(valores) // n if n else 0
            bucles.append({nom: valores[j::n][:filas] for j, nom in enumerate(nombres)})
        elif t.startswith("_"):
            if i + 1 < len(tk) and not tk[i + 1].startswith("_") and tk[i + 1].lower() != "loop_":
                campos[t.lower()] = tk[i + 1]
                i += 2
            else:
                campos[t.lower()] = ""
                i += 1
        else:
            i += 1
    return campos, bucles


def _numero(s: str) -> float | None:
    """'8.35(2)' -> 8.35; '?' o '.' -> None."""
    s = re.sub(r"\(\d+\)$", "", s.strip())
    try:
        return float(s)
    except ValueError:
        return None


def _operacion(texto: str) -> tuple[np.ndarray, np.ndarray]:
    """'x+1/4,-z,y+1/4' -> (R, t) con x' = R·x + t."""
    s = texto.lower().replace(" ", "")
    partes = s.split(",")
    if len(partes) != 3 or not all(re.fullmatch(r"[-+xyz0-9/.*]+", p) for p in partes):
        raise ValueError(f"Operación de simetría no reconocida: {texto}")

    def valor(expr: str, x: float, y: float, z: float) -> float:
        expr = re.sub(r"(\d)([xyz])", r"\1*\2", expr)
        return float(eval(expr, {"__builtins__": {}}, {"x": x, "y": y, "z": z}))  # noqa: S307

    t = np.array([valor(p, 0, 0, 0) for p in partes])
    R = np.array([[valor(p, *e) - t[i] for e in np.eye(3)] for i, p in enumerate(partes)])
    return np.rint(R), t


def matriz_celda(a, b, c, al, be, ga) -> np.ndarray:
    """Vectores de la celda (filas) en cartesianas: a sobre x, b en el plano xy."""
    al, be, ga = np.radians([al, be, ga])
    cx = np.cos(be)
    cy = (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    cz = np.sqrt(max(1 - cx**2 - cy**2, 0.0))
    return np.array([[a, 0, 0], [b * np.cos(ga), b * np.sin(ga), 0], [c * cx, c * cy, c * cz]])


def _elemento(s: str) -> str:
    """'Fe1', 'Fe3+', 'O2-' -> 'Fe', 'Fe', 'O'."""
    m = re.match(r"([A-Z][a-z]?)", s.strip().capitalize() if s[:1].islower() else s.strip())
    if not m:
        return s
    return m.group(1) if m.group(1) in NUMERO_ATOMICO else m.group(1)[0]


def _sin_repetidos(pos: np.ndarray, tol: float = 2e-3) -> np.ndarray:
    """Saca los átomos que la simetría pone dos veces en el mismo lugar."""
    pos = pos % 1.0
    elegidos = []
    for p in pos:
        if not any(np.all(np.abs((p - q + 0.5) % 1.0 - 0.5) < tol) for q in elegidos):
            elegidos.append(p)
    return np.array(elegidos)


def _formula(texto: str) -> dict[str, float]:
    """Cantidad de átomos de cada elemento, de un texto como «Co Fe2 O4»."""
    return {el: float(n) if n else 1.0
            for el, n in re.findall(r"([A-Z][a-z]?)\s*([\d.]*)", texto)}


def texto_formula(cuentas: dict[str, float]) -> str:
    """{'Co': 8, 'Fe': 16, 'O': 32} -> 'Co Fe2 O4' (dividido por el menor)."""
    m = min(cuentas.values())
    partes = []
    for el, n in cuentas.items():
        v = n / m
        v = f"{v:.2f}".rstrip("0").rstrip(".")
        partes.append(el if v == "1" else f"{el}{v}")
    return " ".join(partes)


def _controlar_formula(declarada: str, cuentas: dict[str, float]) -> str:
    """Aviso si la fórmula que generan los átomos no coincide con la declarada."""
    dec = _formula(declarada)
    if not dec:
        return ""
    def proporciones(d):
        tot = sum(d.values())
        return {k: v / tot for k, v in d.items()}
    p1, p2 = proporciones(dec), proporciones(cuentas)
    if set(p1) != set(p2) or any(abs(p1[k] - p2[k]) > 0.02 for k in p1):
        return (f"Los átomos generados dan {texto_formula(cuentas)}, pero la ficha declara "
                f"{declarada}: revisar el origen o las posiciones del .cif. Las distancias d "
                "están bien; las intensidades y la estructura dibujada, no.")
    return ""


def leer_cif(ruta: str | Path) -> Fase:
    """Lee la ficha y genera todos los átomos de la celda con sus operaciones de simetría."""
    ruta = Path(ruta)
    campos, bucles = _leer_campos(ruta.read_text(encoding="utf-8", errors="replace"))

    def campo(*nombres, defecto=""):
        for n in nombres:
            if campos.get(n, "").strip() not in ("", "?", "."):
                return campos[n]
        return defecto

    celda = tuple(_numero(campo(f"_cell_length_{x}", defecto="nan")) for x in "abc") + \
        tuple(_numero(campo(f"_cell_angle_{x}", defecto="90")) for x in ("alpha", "beta", "gamma"))
    if any(v is None or math.isnan(v) for v in celda):
        raise ValueError("El .cif no tiene los parámetros de red completos.")

    ops_txt, atomos = ["x,y,z"], None
    for b in bucles:
        for nom in ("_symmetry_equiv_pos_as_xyz", "_space_group_symop_operation_xyz"):
            if nom in b:
                ops_txt = b[nom]
        if "_atom_site_fract_x" in b:
            atomos = b
    if atomos is None:
        raise ValueError("El .cif no tiene posiciones atómicas (_atom_site_fract_x).")
    ops = [_operacion(o) for o in ops_txt]

    etiquetas = atomos.get("_atom_site_type_symbol") or atomos.get("_atom_site_label")
    occ_txt = atomos.get("_atom_site_occupancy", ["1"] * len(etiquetas))
    elementos, fracc, ocup = [], [], []
    for i, et in enumerate(etiquetas):
        x = np.array([_numero(atomos[f"_atom_site_fract_{c}"][i]) for c in "xyz"])
        pos = _sin_repetidos(np.array([R @ x + t for R, t in ops]))
        el = _elemento(et)
        occ = _numero(occ_txt[i]) or 1.0
        elementos += [el] * len(pos)
        fracc.append(pos)
        ocup += [occ] * len(pos)
    fracc = np.vstack(fracc)

    cuentas: dict[str, float] = {}
    for el, o in zip(elementos, ocup):
        cuentas[el] = cuentas.get(el, 0.0) + o
    formula = campo("_chemical_formula_sum", "_chemical_formula_structural")
    nombre = campo("_chemical_name_mineral", "_chemical_name_systematic",
                   "_chemical_formula_structural", defecto=ruta.stem)
    grupo = campo("_symmetry_space_group_name_h-m", "_space_group_name_h-m_alt", defecto="?")
    numero = campo("_space_group_it_number", "_symmetry_int_tables_number")
    if numero:
        grupo = f"{grupo} (n.º {numero})"

    # Ficha de referencia: base de datos y número, primer autor y año
    base = next((f"{nom} {campo(c)}" for c, nom in (
        ("_cod_database_code", "COD"), ("_database_code_icsd", "ICSD"),
        ("_database_code_amcsd", "AMCSD"), ("_database_code_pdf", "PDF")) if campo(c)), "")
    autores = next((b["_publ_author_name"] for b in bucles if "_publ_author_name" in b),
                   [campos["_publ_author_name"]] if campo("_publ_author_name") else [])
    autor = autores[0].split(",")[0].strip() if autores else ""
    if len(autores) > 1:
        autor += " et al."
    cita = ", ".join(x for x in (autor, campo("_journal_year")) if x)
    referencia = f"{base} ({cita})" if base and cita else (base or cita or ruta.name)

    A = matriz_celda(*celda)
    rot = np.unique(np.array([R for R, _ in ops]).astype(int), axis=0)
    return Fase(nombre=nombre, formula=formula or texto_formula(cuentas), grupo=grupo,
                celda=celda, A=A, B=np.linalg.inv(A).T, rotaciones=rot,
                elementos=tuple(elementos), fraccionarias=fracc, ocupacion=np.array(ocup),
                aviso=_controlar_formula(formula, cuentas) if formula else "", ruta=ruta,
                referencia=referencia)


def texto_celda(fase: Fase) -> str:
    """Lados y ángulos de la celda, para mostrar."""
    a, b, c, al, be, ga = fase.celda
    n = lambda v: f"{v:.4g}".replace(".", ",")  # noqa: E731
    if abs(a - b) < 1e-4 and abs(b - c) < 1e-4 and all(abs(x - 90) < 1e-3 for x in (al, be, ga)):
        return f"a = {n(a)} Å"
    texto = f"a = {n(a)}  b = {n(b)}  c = {n(c)} Å"
    if not all(abs(x - 90) < 1e-3 for x in (al, be, ga)):
        texto += f";  α = {n(al)}°  β = {n(be)}°  γ = {n(ga)}°"
    return texto


# --------------------------------------------------------- reflexiones

class Reflexiones(NamedTuple):
    """Planos (hkl) de una fase, con su distancia y su intensidad."""
    h3: np.ndarray  # (n, 3) enteros: índices × 3
    g: np.ndarray  # (n, 3) vector recíproco cartesiano (Å⁻¹)
    d: np.ndarray  # (n,) Å
    f2: np.ndarray  # (n,) |F|² relativo al máximo (las fracciones heredan el de su madre)
    tipo: tuple[str, ...]  # "permitida", "prohibida" o "fraccion"
    etiqueta: tuple[str, ...]


def _hkl_txt(h) -> str:
    """Escribe un hkl para mostrar, también si es una fracción de 1/3."""
    return "(" + " ".join(str(int(v)) for v in h) + ")"


def reflexiones(fase: Fase, gmax: float, prohibidas: bool = False,
                fracciones: bool = False) -> Reflexiones:
    """Todas las reflexiones con 1/d ≤ gmax (Å⁻¹)."""
    lim = [int(math.ceil(gmax * np.linalg.norm(v))) for v in fase.A]
    hkl = np.array([h for h in itertools.product(*(range(-n, n + 1) for n in lim)) if any(h)])
    g = hkl @ fase.B
    norma = np.linalg.norm(g, axis=1)
    dentro = norma <= gmax
    hkl, g, norma = hkl[dentro], g[dentro], norma[dentro]
    f = np.array([NUMERO_ATOMICO.get(e, 26) for e in fase.elementos]) * fase.ocupacion
    F = np.exp(2j * np.pi * hkl @ fase.fraccionarias.T) @ f
    f2 = np.abs(F) ** 2
    f2 = f2 / f2.max()
    permitida = f2 > UMBRAL_PROHIBIDA

    h3, gs, ds, f2s, tipos, etqs = [], [], [], [], [], []
    vistos = set()
    for h, gv, n, fv, ok in zip(hkl, g, norma, f2, permitida):
        if ok or prohibidas:
            h3.append(3 * h); gs.append(gv); ds.append(1 / n); f2s.append(fv)
            tipos.append("permitida" if ok else "prohibida"); etqs.append(_hkl_txt(h))
            vistos.add(tuple(3 * h))
    if fracciones:
        for h, gv, n, fv, ok in zip(hkl, g, norma, f2, permitida):
            if not ok:
                continue
            for k in (1, 2):
                clave = tuple(k * h)
                if all(v % 3 == 0 for v in clave) or clave in vistos:
                    continue
                vistos.add(clave)
                h3.append(k * h); gs.append(k * gv / 3); ds.append(3 / (k * n)); f2s.append(fv)
                tipos.append("fraccion"); etqs.append(f"{k}/3 {_hkl_txt(h)}")
    return Reflexiones(np.array(h3, dtype=int), np.array(gs), np.array(ds), np.array(f2s),
                       tuple(tipos), tuple(etqs))
