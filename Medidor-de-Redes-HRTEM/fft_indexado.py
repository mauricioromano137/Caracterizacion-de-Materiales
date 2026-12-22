"""Indexado de la FFT con una fase cristalina (.cif). Funciones puras, sin interfaz.

Flujo:
    fase = leer_cif(ruta)                       # celda, simetría, átomos
    refl = reflexiones(fase, gmax, ...)         # hkl, d, |F|², tipo
    med = medidas_de_lineas(lineas, paso)       # r, ángulo y tamaño de cada pico
    sols = buscar_zonas(fase, refl, med, ...)   # ejes de zona ordenados
    fig = figura_indexado(fase, refl, med, sols[0], ...)

Convenciones:
- Las mediciones vienen en nm⁻¹ (como la FFT); la fase trabaja en Å.
  1/d [Å⁻¹] = r [nm⁻¹] / 10.
- Los ángulos son los de la tabla de mediciones: desde la horizontal, antihorario
  tal como se ve en pantalla, de 0 a 180°.
- Las reflexiones fraccionarias (1/3, 2/3 de una permitida) se guardan con índices
  ×3 (`h3`), así la ley de zona h·u + k·v + l·w = 0 se evalúa con enteros.
- Factor de dispersión f ≈ número atómico: alcanza para saber qué reflexiones están
  permitidas y cuáles son intensas, no para intensidades cuantitativas (en TEM,
  además, la difracción es dinámica).
"""

from __future__ import annotations

import itertools
import math
import re
from pathlib import Path
from typing import NamedTuple

import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle

import fft_core as fc
from guardado import base_libre, con_extension

CALIBRACION_DEFECTO = 2.0  # error de calibración, en %
TOL_ANGULO_DEFECTO = 3.0  # grados
MAX_INDICE_ZONA = 15  # descartar ejes de zona [uvw] con índices mayores
UMBRAL_PROHIBIDA = 1e-3  # |F|² relativo al máximo por debajo del cual es prohibida
MAX_SOLUCIONES = 20
RADIO_RED_DEFECTO = 1.35  # radio de la red dibujada, en parámetros de red

_ELEMENTOS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At "
    "Rn Fr Ra Ac Th Pa U Np Pu"
).split()
NUMERO_ATOMICO = {s: i + 1 for i, s in enumerate(_ELEMENTOS)}

# Colores parecidos a los de VESTA
COLOR_ELEMENTO = {
    "O": "#e02020", "Fe": "#b5710a", "Co": "#2828a0", "Ni": "#9aa0a3", "Ba": "#00a000",
    "Ti": "#78caff", "Zn": "#8f8f81", "Mn": "#a7089d", "Cu": "#2247dc", "Al": "#81b2d6",
    "Si": "#1b3bfa", "Mg": "#fb7b15", "Ca": "#5a96bd", "Sr": "#2ecc40", "Cr": "#00009e",
    "La": "#5ab9a8", "Nd": "#b8afc4", "Sm": "#8f75c2", "C": "#7a4a2a", "N": "#b0b9e6",
    "H": "#dddddd", "S": "#e0d000", "Cl": "#31fc02", "Na": "#f9dc3c", "K": "#a121f6",
}
RADIO_DIBUJO = {"O": 0.32, "H": 0.18, "C": 0.28, "N": 0.3, "F": 0.3}  # Å; el resto 0.46


# ------------------------------------------------------------------ .cif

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


# ------------------------------------------------------------ medidas

class Medida(NamedTuple):
    """Una línea de la FFT: distancia al centro, ángulo y margen."""
    r: float  # nm⁻¹
    angulo: float  # grados, [0, 180)
    dr: float  # radio del pico (nm⁻¹): define la tolerancia en d
    color: str
    senal: float  # σ; las manuales van primero (se las trazó a propósito)


def paso_fft(fft: fc.Fft) -> float:
    """Cuánto vale un píxel de la FFT, en horizontal (1/nm)."""
    l, r, _, _ = fft.extent
    return abs(r - l) / fft.magnitud.shape[1]


def medidas_de_lineas(lineas, paso: float) -> list[Medida]:
    """Pasa las líneas de la FFT a distancia, ángulo y margen de error."""
    salida = []
    for ln in lineas:
        m = fc.medir(ln)
        if ln.mancha is not None:
            l, r, b, t = ln.mancha.extent
            alto, ancho = ln.mancha.mascara.shape
            area = ln.mancha.mascara.sum() * abs(r - l) / ancho * abs(t - b) / alto
            dr, senal = max(math.sqrt(area / math.pi), paso), ln.mancha.senal
        else:
            dr, senal = paso, 1e9
        salida.append(Medida(m["radio"], m["angulo"], dr, ln.color, senal))
    return salida


def tolerancia_relativa(m: Medida, calibracion_pct: float) -> float:
    """Δd/d = Δr/r + error de calibración."""
    return m.dr / m.r + calibracion_pct / 100


def candidatos(refl: Reflexiones, m: Medida, calibracion_pct: float) -> np.ndarray:
    """Planos de la ficha cuya d coincide con la medida, dentro de la tolerancia."""
    d_med = 10 / m.r  # Å
    tol = tolerancia_relativa(m, calibracion_pct)
    return np.nonzero(np.abs(refl.d - d_med) / refl.d <= tol)[0]


# ------------------------------------------------------- eje de zona

class Asignacion(NamedTuple):
    """El plano que le tocó a una línea, y cuánto difiere de lo medido."""
    indice: int  # en Reflexiones
    etiqueta: str
    tipo: str
    d_teo: float  # Å
    dif_pct: float  # (d medido - d teórico) / d teórico
    ang_teo: float
    err_ang: float


class Solucion(NamedTuple):
    """Un eje de zona posible, con el plano de cada línea."""
    uvw: tuple[int, int, int]
    e1: np.ndarray  # base del plano de la zona (cartesianas)
    e2: np.ndarray
    n: np.ndarray  # dirección del eje de zona (cartesianas), hacia el observador
    theta1: float  # ángulo en pantalla de e1
    asignaciones: tuple[Asignacion | None, ...]
    explicadas: int
    err_d: float  # media de |dif %|
    err_ang: float  # media, grados
    reindice: np.ndarray | None = None  # h3 @ reindice = hkl en la forma presentada


def dif_angular(a, b):
    """Diferencia entre direcciones (sin sentido), en [0, 90]."""
    return np.abs((np.asarray(a) - b + 90.0) % 180.0 - 90.0)


def _reducir(v: np.ndarray) -> np.ndarray:
    """Divide los índices por su divisor común: (2 2 0) pasa a (1 1 0)."""
    g = math.gcd(*[int(abs(x)) for x in v])
    return v // g if g else v


def canonica(fase: Fase, uvw) -> tuple[int, ...]:
    """Representante común de las direcciones equivalentes por simetría (y ±)."""
    v = np.asarray(uvw)
    return max(tuple(int(x) for x in s * R @ v) for R in fase.rotaciones for s in (1, -1))


def angulo_en_pantalla(g: np.ndarray, sol_e1, sol_e2, theta1) -> np.ndarray:
    """Ángulo con que se vería cada plano en la FFT, con la orientación de la solución."""
    return (theta1 + np.degrees(np.arctan2(g @ sol_e2, g @ sol_e1))) % 180.0


def _evaluar(refl, medidas, cands, tol_d, uvw, e1, e2, theta1, tol_ang):
    """Prueba un eje de zona: qué líneas explica y con cuánto error."""
    asign, errs_d, errs_a = [], [], []
    for k, m in enumerate(medidas):
        c = cands[k]
        c = c[(refl.h3[c] @ uvw) == 0] if len(c) else c
        if not len(c):
            asign.append(None)
            continue
        ang = angulo_en_pantalla(refl.g[c], e1, e2, theta1)
        ea = dif_angular(ang, m.angulo)
        dif = (10 / m.r - refl.d[c]) / refl.d[c]
        costo = ea / tol_ang + np.abs(dif) / tol_d[k]
        j = int(np.argmin(costo))
        if ea[j] > tol_ang:
            asign.append(None)
            continue
        i = int(c[j])
        asign.append(Asignacion(i, refl.etiqueta[i], refl.tipo[i], float(refl.d[i]),
                                float(100 * dif[j]), float(ang[j]), float(ea[j])))
        errs_d.append(abs(100 * dif[j]))
        errs_a.append(float(ea[j]))
    return asign, errs_d, errs_a


def buscar_zonas(fase: Fase, refl: Reflexiones, medidas: list[Medida],
                 calibracion_pct: float = CALIBRACION_DEFECTO,
                 tol_ang: float = TOL_ANGULO_DEFECTO, max_indice: int = MAX_INDICE_ZONA,
                 max_pares: int = 6) -> list[Solucion]:
    """Ejes de zona compatibles con las mediciones, del mejor al peor.

    Se toman pares de líneas no paralelas (las de más señal primero); para cada
    par de hkl candidatos cuyo ángulo coincide con el medido, el eje de zona es
    g1 × g2 y se verifica cuántas de las demás líneas caen en esa zona con el
    ángulo correcto.
    """
    cands = [candidatos(refl, m, calibracion_pct) for m in medidas]
    tol_d = [tolerancia_relativa(m, calibracion_pct) for m in medidas]
    orden = sorted(range(len(medidas)), key=lambda i: -medidas[i].senal)
    pares = [(i, j) for i, j in itertools.combinations(orden, 2)
             if dif_angular(medidas[i].angulo, medidas[j].angulo) >= 8.0
             and len(cands[i]) and len(cands[j])][:max_pares]

    mejores: dict[tuple, tuple[float, Solucion]] = {}
    for i, j in pares:
        mi, mj = medidas[i], medidas[j]
        phi = float(dif_angular(mi.angulo, mj.angulo))
        G2 = refl.g[cands[j]]
        n2 = np.linalg.norm(G2, axis=1)
        for a in cands[i]:
            g1 = refl.g[a]
            cos = np.clip(G2 @ g1 / (n2 * np.linalg.norm(g1)), -1, 1)
            ang = np.degrees(np.arccos(cos))
            ang = np.minimum(ang, 180 - ang)
            for b in cands[j][np.abs(ang - phi) <= tol_ang]:
                uvw = _reducir(np.cross(refl.h3[a], refl.h3[b]))
                if not np.any(uvw) or np.max(np.abs(uvw)) > max_indice:
                    continue
                n = np.cross(refl.g[a], refl.g[b])
                n /= np.linalg.norm(n)
                e1 = g1 / np.linalg.norm(g1)
                e2 = np.cross(n, e1)
                # Sentido: el que pone a g2 en el ángulo medido (si no, se mira desde el otro lado)
                if dif_angular(angulo_en_pantalla(refl.g[b], e1, e2, mi.angulo), mj.angulo) > \
                        dif_angular(angulo_en_pantalla(refl.g[b], e1, -e2, mi.angulo), mj.angulo):
                    n, e2, uvw = -n, -e2, -uvw
                asign, ed, ea = _evaluar(refl, medidas, cands, tol_d, uvw, e1, e2, mi.angulo, tol_ang)
                n_ok = sum(x is not None for x in asign)
                sol = Solucion(tuple(int(x) for x in uvw), e1, e2, n, mi.angulo, tuple(asign),
                               n_ok, float(np.mean(ed)) if ed else 0.0,
                               float(np.mean(ea)) if ea else 0.0)
                puntaje = n_ok - 0.02 * (sol.err_d + sol.err_ang) - 0.001 * np.abs(uvw).sum()
                clave = canonica(fase, uvw)
                if clave not in mejores or puntaje > mejores[clave][0]:
                    mejores[clave] = (puntaje, sol)
    ordenadas = sorted(mejores.values(), key=lambda x: -x[0])
    indice = {tuple(h): i for i, h in enumerate(refl.h3)}
    return [_presentable(fase, refl, indice, s) for _, s in ordenadas[:MAX_SOLUCIONES]]


def _presentable(fase: Fase, refl: Reflexiones, indice: dict, sol: Solucion) -> Solucion:
    """La misma solución escrita con el eje de zona más simple ([1 1 1] y no [-1 1 1]).

    Se aplica al eje y a los hkl una operación de simetría de la fase: la solución
    es físicamente la misma. La base del plano (e1, e2, n) no se toca: el dibujo es
    idéntico y sigue coincidiendo con las posiciones atómicas del .cif.
    """
    v = np.array(sol.uvw)
    R = max(fase.rotaciones, key=lambda R: (int(np.sum(R @ v >= 0)), tuple(R @ v)))
    nuevo = R @ v
    if tuple(nuevo) == sol.uvw:
        return sol
    Ri = np.rint(np.linalg.inv(R)).astype(int)
    asign = []
    for a in sol.asignaciones:
        j = indice.get(tuple(refl.h3[a.indice] @ Ri)) if a is not None else None
        asign.append(a if j is None else a._replace(etiqueta=refl.etiqueta[j]))  # el índice sigue la geometría
    return sol._replace(uvw=tuple(int(x) for x in nuevo), asignaciones=tuple(asign), reindice=Ri)


def texto_uvw(uvw) -> str:
    """Eje de zona como «[1 1 0]»."""
    return "[" + " ".join(str(int(v)) for v in uvw) + "]"


# ------------------------------------------------- parámetros de red

class Parametro(NamedTuple):
    """Un parámetro de red calculado, con su error."""
    nombre: str  # a, b, c (Å) o α, β, γ (°)
    valor: float | None  # None: los spots de esta vista no alcanzan para calcularlo
    error: float | None  # error estándar del ajuste; None si no sobra ningún spot


def _celda_de(Gr: np.ndarray) -> np.ndarray:
    """a, b, c (Å), α, β, γ (°) a partir del tensor métrico recíproco."""
    G = np.linalg.inv(Gr)
    lados = np.sqrt(np.diag(G))
    cos = [G[i, j] / (lados[i] * lados[j]) for i, j in ((1, 2), (0, 2), (0, 1))]
    return np.r_[lados, np.degrees(np.arccos(np.clip(cos, -1, 1)))]


def parametros_de_red(fase: Fase, refl: Reflexiones, medidas: list[Medida],
                      sol: Solucion) -> tuple[list[Parametro], int]:
    """(parámetros, cantidad de spots) que mejor reproducen los d medidos con sus hkl.

    Cuadrados mínimos sobre 1/d² = h·G*·hᵀ (en una red cúbica, 1/d² = (h²+k²+l²)/a²). De la
    ficha se usan solo los hkl y la simetría, que dice qué parámetros son independientes. Todos
    los spots se toman con el mismo error en la FFT, así que los más lejanos pesan más.
    """
    usados = [(m, a) for m, a in zip(medidas, sol.asignaciones) if a is not None]
    if not usados:
        return [], 0
    g = np.array([refl.h3[a.indice] / 3 for _, a in usados]) @ fase.B
    q = np.array([(m.r / 10) ** 2 for m, _ in usados])  # 1/d², Å⁻²
    peso = 1 / np.sqrt(q)

    # G* = B·X·Bᵀ, con X = 1 para la celda de la ficha (así la cuenta no depende de las
    # proporciones de la celda). Formas de X que respetan la simetría: una por parámetro
    # independiente.
    Bi = np.linalg.inv(fase.B)
    pares = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
    base = []
    for i, j in pares:
        E = np.zeros((3, 3))
        E[i, j] = E[j, i] = 1
        X = Bi @ np.mean([Q @ E @ Q.T for Q in fase.rotaciones], axis=0) @ Bi.T
        base.append((X / max(np.linalg.norm(X), 1e-12)).ravel())
    u, s, _ = np.linalg.svd(np.array(base).T, full_matrices=False)
    libres = [v.reshape(3, 3) for v in u[:, s > 1e-6].T]

    M = np.array([np.einsum("ni,ij,nj->n", g, E, g) for E in libres]).T * peso[:, None]
    _, s, vt = np.linalg.svd(M)
    rango = int(np.sum(s > 1e-6 * s[0]))
    ficha = np.array([np.trace(E) for E in libres])
    fijos = vt[rango:]  # combinaciones que estos spots no determinan
    x = np.linalg.pinv(M, rcond=1e-6) @ (q * peso) + fijos.T @ (fijos @ ficha)

    tensor = lambda x: sum(v * E for v, E in zip(x, libres))  # noqa: E731
    celda = lambda x: _celda_de(fase.B @ tensor(x) @ fase.B.T)  # noqa: E731
    if np.linalg.eigvalsh(tensor(x)).min() < 0.1:  # medidas que no corresponden a esta red
        return [], len(usados)
    valores = celda(x)
    paso = 1e-4
    cambio = np.array([(celda(x + paso * v) - celda(x - paso * v)) / (2 * paso) for v in vt])
    sobran = len(q) - rango
    varianza = np.sum((M @ x - q * peso) ** 2) / sobran if sobran else 0.0
    error = np.sqrt(varianza * np.sum((cambio[:rango] / s[:rango, None]) ** 2, axis=0))

    # Qué mostrar: un lado por cada grupo de iguales y los ángulos que la simetría deja libres
    salida = []
    general = np.array([celda(ficha + 1e-2 * e)
                        for e in np.vstack([np.eye(len(ficha)), -np.eye(len(ficha))])])
    for k, nombre in enumerate(("a", "b", "c", "α", "β", "γ")):
        repetido = k < 3 and any(np.allclose(general[:, k], general[:, j], rtol=1e-9)
                                 for j in range(k))
        if repetido or (k >= 3 and np.ptp(general[:, k]) < 1e-6):
            continue
        definido = np.all(np.abs(cambio[rango:, k]) < 1e-5 * valores[k])
        salida.append(Parametro(nombre, float(valores[k]) if definido and np.isfinite(valores[k])
                                else None, float(error[k]) if sobran and definido else None))
    return salida, len(usados)


def texto_parametros(parametros: list[Parametro]) -> str:
    """P. ej. «Parámetro de red calculado: a = 8,43 ± 0,02 Å»."""
    if not parametros:
        return ""
    partes = []
    for p in parametros:
        if p.valor is None:
            continue
        dec, unidad = (2, " Å") if p.nombre in "abc" else (1, "°")
        error = "" if p.error is None else f" ± {_coma(max(p.error, 10 ** -dec), dec)}"
        partes.append(f"{p.nombre} = {_coma(p.valor, dec)}{error}{unidad}")
    faltan = [p.nombre for p in parametros if p.valor is None]
    plural = "s" if len(partes) > 1 else ""
    texto = f"Parámetro{plural} de red calculado{plural}: " + ";  ".join(partes) if partes else ""
    if faltan:
        texto += ("\n" if texto else "") + (
            f"Con estos spots no se puede calcular {', '.join(faltan)}.")
    return texto


# ------------------------------------------------------------- tabla

def filas_indexado(fase: Fase, medidas: list[Medida], sol: Solucion) -> list[dict[str, object]]:
    """Tabla de resultados del indexado, una fila por línea."""
    filas = []
    for m, a in zip(medidas, sol.asignaciones):
        filas.append({
            "color": m.color,
            "d_medido_A": round(10 / m.r, 4),
            "angulo_medido": round(m.angulo, 2),
            "hkl": a.etiqueta if a else "sin indexar",
            "tipo": a.tipo if a else "",
            "d_teorico_A": round(a.d_teo, 4) if a else "",
            "diferencia_pct": round(a.dif_pct, 2) if a else "",
            "angulo_teorico": round(a.ang_teo, 2) if a else "",
            "error_angulo": round(a.err_ang, 2) if a else "",
            "eje_zona": texto_uvw(sol.uvw),
            "fase": fase.nombre,
            "cif": fase.ruta.name,
        })
    return filas


# ------------------------------------------------------------ figura

def _coma(x: float, dec: int = 3) -> str:
    """Número con coma decimal."""
    return f"{x:.{dec}f}".replace(".", ",")


def _en_pantalla(v: np.ndarray, sol: Solucion) -> np.ndarray:
    """Coordenadas (x, y) en pantalla (y hacia arriba) de vectores cartesianos."""
    a, b = v @ sol.e1, v @ sol.e2
    c, s = math.cos(math.radians(sol.theta1)), math.sin(math.radians(sol.theta1))
    return np.column_stack([c * a - s * b, s * a + c * b])


ANIONES = {"O", "F", "S", "Se", "N", "Cl", "Br", "I", "Te"}


def _mezclar(color: str, con: str, f: float) -> tuple:
    """Mezcla dos colores."""
    a, b = np.array(to_rgb(color)), np.array(to_rgb(con))
    return tuple(a + (b - a) * f)


def _atomos_de_la_rebanada(fase: Fase, sol: Solucion, radio: float):
    """Átomos de una rebanada de un período de espesor a lo largo del eje de zona,
    dentro de un círculo de `radio` (Å) en la proyección.

    Con un período exacto cada columna de átomos aparece una sola vez y completa:
    la proyección queda ordenada (como las de VESTA).
    """
    periodo = float(np.linalg.norm(np.array(sol.uvw) @ fase.A))
    n = [int(math.ceil((radio + periodo) / np.linalg.norm(v))) + 1 for v in fase.A]
    desp = np.array(list(itertools.product(*(range(-k, k + 1) for k in n))))
    centro = np.full(3, 0.5) @ fase.A
    pos = ((fase.fraccionarias @ fase.A)[None, :, :] + (desp @ fase.A)[:, None, :]).reshape(-1, 3)
    pos = pos - centro
    elem = np.tile(np.array(fase.elementos), len(desp))
    prof = pos @ sol.n
    xy = _en_pantalla(pos, sol)
    dentro = (prof >= -periodo / 2) & (prof < periodo / 2) & (np.hypot(*xy.T) <= radio)
    return pos[dentro], elem[dentro]


def _enlaces(pos: np.ndarray, elem: np.ndarray) -> list[tuple[int, int]]:
    """Catión–anión a menos de 1,15 veces la distancia mínima de ese par de elementos."""
    from scipy.spatial import cKDTree

    arbol = cKDTree(pos)
    pares = []
    for e1 in set(elem) - ANIONES:
        for e2 in set(elem) & ANIONES:
            i1, i2 = np.nonzero(elem == e1)[0], np.nonzero(elem == e2)[0]
            if not len(i1) or not len(i2):
                continue
            dmin = cKDTree(pos[i2]).query(pos[i1])[0].min()
            for a in i1:
                for b in arbol.query_ball_point(pos[a], 1.15 * dmin):
                    if elem[b] == e2:
                        pares.append((a, b))
    return pares


def dibujar_proyeccion(ax, fase: Fase, refl: Reflexiones, sol: Solucion, medidas: list[Medida],
                       radio_red: float = RADIO_RED_DEFECTO) -> None:
    """Bloque de celdas visto según el eje de zona (bolas y palitos, como VESTA),
    con los planos medidos de canto en sus colores."""
    from matplotlib.collections import LineCollection, PatchCollection

    radio = radio_red * max(fase.celda[:3])
    pos, elem = _atomos_de_la_rebanada(fase, sol, radio)
    xy = _en_pantalla(pos, sol)
    prof = pos @ sol.n
    rango = prof.max() - prof.min() + 1e-9
    lejania = np.zeros(len(prof))  # sin niebla: las columnas se ven iguales
    color = [COLOR_ELEMENTO.get(e, "#888888") for e in elem]

    # Enlaces: cada mitad del color de su átomo
    segs, cols = [], []
    for a, b in _enlaces(pos, elem):
        medio = (xy[a] + xy[b]) / 2
        for k in (a, b):
            segs.append([xy[k], medio])
            cols.append(_mezclar(_mezclar(color[k], "black", 0.15), "white", 0.3 * lejania[k]))
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=2.0, zorder=1,
                                     capstyle="round"))
    # Esferas: sombra, cuerpo y brillo, de atrás hacia adelante
    parches, fcs = [], []
    for k in np.argsort(prof):
        base = _mezclar(color[k], "white", 0.25 * lejania[k])
        r = RADIO_DIBUJO.get(elem[k], 0.46)
        x, y = xy[k]
        parches += [Circle((x, y), r), Circle((x - 0.07 * r, y + 0.07 * r), 0.85 * r),
                    Circle((x - 0.32 * r, y + 0.32 * r), 0.3 * r)]
        fcs += [_mezclar(base, "black", 0.4), base, _mezclar(base, "white", 0.6)]
    ax.add_collection(PatchCollection(parches, facecolors=fcs, edgecolors="none", zorder=2))

    # Un juego de tres planos por dirección: el de mayor d (los otros órdenes son paralelos)
    por_direccion: dict[int, tuple[float, str, float]] = {}
    for m, a in zip(medidas, sol.asignaciones):
        if a is None:
            continue
        clave = round(a.ang_teo) % 180
        if clave not in por_direccion or a.d_teo > por_direccion[clave][0]:
            por_direccion[clave] = (a.d_teo, m.color, a.indice)
    for d, color_plano, i in por_direccion.values():
        # Tres planos de canto, perpendiculares a g, centrados en el dibujo
        u = _en_pantalla(refl.g[i][None, :], sol)[0]
        u = u / np.linalg.norm(u)
        w = np.array([-u[1], u[0]])
        for k in (-1, 0, 1):
            q = u * k * d
            ax.plot(*np.column_stack([q - w * radio, q + w * radio]), color=color_plano,
                    lw=2.0, zorder=6)
    ax.set_xlim(-radio, radio)
    ax.set_ylim(-radio, radio)
    ax.set_aspect("equal")
    ax.set_axis_off()
    presentes = list(dict.fromkeys(fase.elementos))
    ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=12, color=COLOR_ELEMENTO.get(e, "#888"),
                              markeredgecolor="0.2", label=e) for e in presentes],
              loc="upper left", ncol=len(presentes), frameon=False, fontsize=12,
              bbox_to_anchor=(0, 1.06))
    ax.text(0.0, -0.03, f"Haz ∥ {texto_uvw(sol.uvw)} (perpendicular al papel)",
            transform=ax.transAxes, fontsize=11, color="0.3", va="top")
    x0, y0 = -radio * 0.97, -radio * 0.97
    ax.plot([x0, x0 + 5], [y0, y0], color="k", lw=3, zorder=7)
    ax.text(x0 + 2.5, y0 + radio * 0.025, "5 Å", ha="center", va="bottom", fontsize=11, zorder=7,
            bbox=dict(fc="white", ec="none", alpha=0.8, pad=1))


def etiqueta_en_solucion(refl: Reflexiones, sol: Solucion, i: int, indice: dict) -> str:
    """Rótulo de la reflexión i escrito como en la tabla (misma forma del eje de zona)."""
    if sol.reindice is None:
        return refl.etiqueta[i]
    j = indice.get(tuple(refl.h3[i] @ sol.reindice))
    return refl.etiqueta[j if j is not None else i]


def _rotular_lineas(ax, refl, sol, zona, rmax, asignadas=()) -> None:
    """Un rótulo por cada línea de spots que pasa por el centro, en su extremo.

    El rótulo es el plano de esa línea: la reflexión entera (permitida, o si no
    prohibida) más chica de la línea; si solo hay fraccionarias, la más chica.
    """
    indice = {tuple(h): i for i, h in enumerate(refl.h3)}
    idx = [int(i) for i in np.nonzero(zona)[0] if 10 / refl.d[i] <= rmax]
    if not idx:
        return
    xy = _en_pantalla(refl.g[idx], sol) * 10
    direcciones: dict[float, list[int]] = {}
    for k, (x, y) in enumerate(xy):
        ang = round(math.degrees(math.atan2(y, x)) % 180.0 * 2) / 2 % 180.0
        direcciones.setdefault(ang, []).append(k)
    prioridad = {"permitida": 0, "prohibida": 1, "fraccion": 2}
    for ang, ks in direcciones.items():
        # Extremo de abajo (o el de la derecha, si la línea es horizontal)
        u = np.array([math.cos(math.radians(ang)), math.sin(math.radians(ang))])
        # Del lado del pico asignado, si la línea tiene uno (mismo signo que en la tabla);
        # si no, el extremo de abajo (o el de la derecha, si la línea es horizontal)
        propios = [i for i in asignadas if i in {idx[k] for k in ks}]
        if propios:
            if _en_pantalla(refl.g[propios[0]][None, :], sol)[0] @ u < 0:
                u = -u
        elif u[1] > 1e-6 or (abs(u[1]) <= 1e-6 and u[0] < 0):
            u = -u
        lado = [k for k in ks if xy[k] @ u > 0]
        if not lado or all(refl.tipo[idx[k]] != "permitida" for k in ks):
            continue
        k = min(lado, key=lambda k: (prioridad[refl.tipo[idx[k]]], refl.d[idx[k]] * -1))
        externo = max(float(np.hypot(*xy[q])) for q in lado)
        x, y = u * (externo + 0.08 * rmax)
        ax.text(x, y, etiqueta_en_solucion(refl, sol, idx[k], indice).split(" ", 1)[-1]
                if refl.tipo[idx[k]] == "fraccion" else etiqueta_en_solucion(refl, sol, idx[k], indice),
                fontsize=8, color="white", zorder=4,
                ha="left" if u[0] > 0.35 else ("right" if u[0] < -0.35 else "center"),
                va="top" if u[1] < -0.35 else "center")


def dibujar_patron(ax, refl: Reflexiones, medidas: list[Medida], sol: Solucion) -> None:
    """Patrón simulado de la zona (○) sobre los picos medidos (●), en nm⁻¹.

    Sin rótulos: el hkl de cada pico está en la tabla (mismo color).
    """
    rmax = 1.15 * max(m.r for m in medidas)
    ax.set_facecolor("black")
    zona = np.abs(refl.g @ sol.n) < 1e-6  # en la zona (geométrico: vale con cualquier rótulo)
    # Las prohibidas son muchísimas: solo se muestran las asignadas a un pico medido
    asignadas = {a.indice for a in sol.asignaciones if a is not None}
    zona &= np.array([tp != "prohibida" for tp in refl.tipo]) | np.isin(
        np.arange(len(refl.tipo)), list(asignadas))
    for i in np.nonzero(zona)[0]:
        if 10 / refl.d[i] > rmax:
            continue
        x, y = _en_pantalla(refl.g[i][None, :], sol)[0] * 10
        estilo = "--" if refl.tipo[i] != "permitida" else "-"
        tam = 0.055 * rmax * (0.6 + 0.4 * min(1.0, refl.f2[i] ** 0.25))
        ax.add_patch(Circle((x, y), tam, fill=False, ec="white", lw=0.9, ls=estilo, zorder=2))
    for m in medidas:
        t = math.radians(m.angulo)
        for s in (1, -1):
            ax.plot(s * m.r * math.cos(t), s * m.r * math.sin(t), "o", color=m.color, ms=4.5,
                    zorder=3)
    _rotular_lineas(ax, refl, sol, zona, rmax, asignadas)
    ax.plot(0, 0, "+", color="0.6", ms=8)
    ax.set_xlim(-rmax * 1.4, rmax * 1.4)
    ax.set_ylim(-rmax * 1.4, rmax * 1.4)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title("FFT: medidos (●) y simulados (○)\n(punteado: prohibida o fraccionaria)",
                 fontsize=10)


def recortar_blanco(ruta: Path, margen: int = 30) -> np.ndarray:
    """Imagen (p. ej. exportada de VESTA) sin el borde blanco."""
    from PIL import Image
    im = np.asarray(Image.open(ruta).convert("RGB"))
    f, c = np.nonzero((im < 245).any(axis=2))
    if not len(f):
        return im
    return im[max(f.min() - margen, 0):f.max() + margen, max(c.min() - margen, 0):c.max() + margen]


def dibujar_imagen_estructura(ax, fase: Fase, sol: Solucion, ruta: Path) -> None:
    """Pone en la figura la imagen de la celda hecha con VESTA, con los colores de cada elemento."""
    ax.imshow(recortar_blanco(ruta))
    ax.set_axis_off()
    presentes = list(dict.fromkeys(fase.elementos))
    ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=12, color=COLOR_ELEMENTO.get(e, "#888"),
                              markeredgecolor="0.2", label=e) for e in presentes],
              loc="upper left", ncol=len(presentes), frameon=False, fontsize=12,
              bbox_to_anchor=(0, 1.06))
    ax.text(0.0, -0.03, f"Haz ∥ {texto_uvw(sol.uvw)} (imagen de VESTA: {ruta.name})",
            transform=ax.transAxes, fontsize=11, color="0.3", va="top")


def figura_indexado(fase: Fase, refl: Reflexiones, medidas: list[Medida], sol: Solucion,
                    imagen: str = "", nota: str = "", estructura: Path | None = None,
                    radio_red: float = RADIO_RED_DEFECTO) -> Figure:
    """Figura final: FFT indexada, tabla, parámetro de red y, si se pide, la celda."""
    fig = Figure(figsize=(18, 7.8), dpi=100, facecolor="white")
    fig.suptitle(f"{fase.nombre} vista según el eje de zona {texto_uvw(sol.uvw)}",
                 fontsize=17, y=0.97)
    ax_est = fig.add_axes([0.01, 0.07, 0.36, 0.80])
    if estructura is not None:
        dibujar_imagen_estructura(ax_est, fase, sol, Path(estructura))
    else:
        dibujar_proyeccion(ax_est, fase, refl, sol, medidas, radio_red)
    dibujar_patron(fig.add_axes([0.37, 0.18, 0.24, 0.64]), refl, medidas, sol)

    t = fig.add_axes([0.625, 0.02, 0.37, 0.86])
    t.set_axis_off()
    t.set_xlim(0, 1)
    t.set_ylim(0, 1)
    y = 0.97
    cab = [f"Fórmula: {fase.formula}", f"Grupo espacial: {fase.grupo}",
           f"{texto_celda(fase)}     (ficha {fase.referencia})",
           f"Eje de zona: {texto_uvw(sol.uvw)}   "
           f"({sol.explicadas} de {len(medidas)} líneas indexadas)"]
    if imagen:
        cab.append(f"FFT: {imagen}")
    for linea in cab:
        t.text(0, y, linea, fontsize=12, va="top")
        y -= 0.055
    if fase.aviso:
        t.text(0, y, "⚠ " + fase.aviso, fontsize=9.5, va="top", color="#a00000", wrap=True)
        y -= 0.09
    y -= 0.02
    cols = [0.05, 0.31, 0.49, 0.68, 0.86]
    for x, h in zip(cols, ("Plano", "d teórico (Å)", "d medido (Å)", "Diferencia", "Ángulo")):
        t.text(x, y, h, fontsize=11, fontweight="bold", va="top")
    y -= 0.04
    t.plot([0, 1], [y, y], color="0.4", lw=0.8)
    y -= 0.015
    paso = min(0.055, 0.45 / max(len(medidas), 1))
    for m, a in zip(medidas, sol.asignaciones):
        t.add_patch(Rectangle((0.0, y - 0.033), 0.035, 0.03, color=m.color))
        marca = "*" if a is not None and a.tipo != "permitida" else ""
        vals = (a.etiqueta + marca if a else "sin indexar", _coma(a.d_teo) if a else "",
                _coma(10 / m.r), f"{a.dif_pct:+.1f} %".replace(".", ",") if a else "",
                f"{_coma(m.angulo, 1)}°")
        for x, v in zip(cols, vals):
            t.text(x, y, v, fontsize=11.5, va="top")
        y -= paso
    t.plot([0, 1], [y, y], color="0.4", lw=0.8)
    y -= 0.03
    calculado = texto_parametros(parametros_de_red(fase, refl, medidas, sol)[0])
    if calculado:
        t.text(0, y, calculado, fontsize=12, fontweight="bold", va="top")
        y -= 0.04 * (calculado.count("\n") + 1) + 0.025
    tipos = {a.tipo for a in sol.asignaciones if a is not None}
    notas = []
    if "fraccion" in tipos:
        notas.append("* Fraccionaria (1/3, 2/3): prohibida en un cristal infinito; aparece en "
                     "placas delgadas o con defectos de apilamiento.")
    if "prohibida" in tipos:
        notas.append("* Prohibida por la simetría; puede aparecer por doble difracción.")
    if nota:
        notas.append(nota)
    for texto in notas:
        t.text(0, y, texto, fontsize=10.5, va="top", color="0.2", wrap=True)
        y -= 0.08
    return fig


def bloques_indexado(fase: Fase, refl: Reflexiones, medidas: list[Medida], sol: Solucion, imagen: str,
                     opciones=()) -> list:
    """La ficha, los criterios de la búsqueda (`opciones`: calibración, ángulo, prohibidas, fraccionarias) y el
    plano de cada línea, para `fft_core.texto_metadatos`."""
    ficha = [("Fase", fase.nombre), ("Fórmula", fase.formula), ("Grupo espacial", fase.grupo),
             ("Celda", texto_celda(fase)), ("Ficha", fase.ruta.name)]
    if fase.referencia:
        ficha.append(("Referencia", fase.referencia))
    criterios = []
    if opciones:
        cal, ang, prohibidas, fracciones = opciones
        criterios = [("Criterios de la búsqueda", [
            ("Error de calibración (%)", f"{cal:g}".replace(".", ",")),
            ("Tolerancia de ángulo (°)", f"{ang:g}".replace(".", ",")),
            ("Reflexiones prohibidas", "sí" if prohibidas else "no"),
            ("Reflexiones fraccionarias", "sí" if fracciones else "no")])]
    planos = [(f"Línea {i}", f"{_coma(10 / m.r)}; {_coma(m.angulo, 1)}; " + (
        f"{a.etiqueta} ({'fraccionaria' if a.tipo == 'fraccion' else a.tipo}); {_coma(a.d_teo)}; {_coma(a.dif_pct, 1)}" if a else "sin indexar"))
        for i, (m, a) in enumerate(zip(medidas, sol.asignaciones), 1)]
    resultado = [("Imagen", imagen), ("Eje de zona", texto_uvw(sol.uvw)),
                 ("Líneas indexadas", f"{sol.explicadas} de {len(medidas)}")]
    for p in parametros_de_red(fase, refl, medidas, sol)[0]:
        if p.valor is not None:
            dec, unidad = (2, "Å") if p.nombre in "abc" else (1, "°")
            error = "" if p.error is None else f" ± {_coma(max(p.error, 10 ** -dec), dec)}"
            resultado.append((f"{p.nombre} calculado ({unidad})", _coma(p.valor, dec) + error))
    return [("Fase de comparación", ficha), *criterios, ("Resultado", resultado),
            ("Líneas: d medido (Å); ángulo (°); plano; d teórico (Å); diferencia (%)", planos)]


def guardar_indexado(fase, refl, medidas, sol, ruta_imagen: Path, nota: str = "",
                     estructura: Path | None = None,
                     radio_red: float = RADIO_RED_DEFECTO,
                     carpeta: Path | None = None, metodologia: str = "", opciones=()) -> tuple[Path, ...]:
    """Guarda <imagen>_indexado (.png, .pdf, .csv y …_metodologia.txt) en `carpeta`, la del análisis.

    Si ahí ya hay un indexado (otra fase u otro eje), usa _1, _2… Sin `carpeta`, crea
    una nueva al lado de la imagen.
    """
    ruta_imagen = Path(ruta_imagen)
    carpeta = Path(carpeta) if carpeta else base_libre(
        ruta_imagen.with_name(ruta_imagen.stem + "_FFT"))
    fig = figura_indexado(fase, refl, medidas, sol, ruta_imagen.stem, nota, estructura, radio_red)
    carpeta.mkdir(parents=True, exist_ok=True)
    base = base_libre(carpeta / f"{ruta_imagen.stem}_indexado", (".png", ".pdf", ".csv"))
    figura, tabla = con_extension(base, ".png"), con_extension(base, ".csv")
    fc.guardar_figura(fig, figura, 150, fc.texto_metadatos("Indexado", bloques_indexado(
        fase, refl, medidas, sol, ruta_imagen.name, opciones)))
    fc.guardar_csv(filas_indexado(fase, medidas, sol), tabla)
    if not metodologia:
        return figura, tabla
    texto = con_extension(base, "_metodologia.txt")
    texto.write_text(metodologia, encoding="utf-8-sig")
    return figura, tabla, texto
