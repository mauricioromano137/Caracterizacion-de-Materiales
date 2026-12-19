"""Cálculo del analizador de ciclos VSM: funciones puras (reciben datos, devuelven datos nuevos).

Lee los archivos del VSM Lake Shore (software IDEAS), normaliza el momento (emu → emu/g o emu/cm³),
corrige lo que se pida y calcula los parámetros del ciclo de histéresis M(H). Unidades CGS: H en Oe,
momento en emu, M en emu/g (polvo) o emu/cm³ (pastilla), B en G.

Nombres que se usan en todo el archivo:
    H      campo (Oe). En la pastilla, después de la corrección, es el campo interno.
    m      momento magnético medido (emu).
    M      magnetización: momento por gramo o por cm³.
    rama descendente: de +Hmáx a −Hmáx.  rama ascendente: de −Hmáx a +Hmáx.
    tramo inicial: de H ≈ 0 a +Hmáx, antes del ciclo (curva virgen solo si la muestra estaba desmagnetizada).

La ventana está en vsm_gui.py; las explicaciones, en metodologia.py y METODOS.md.
"""

from __future__ import annotations

import math
import re
import warnings
from pathlib import Path
from typing import NamedTuple

import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import AutoLocator, Locator, MultipleLocator
from scipy.optimize import curve_fit
from scipy.signal import find_peaks, savgol_filter

CUATRO_PI = 4 * math.pi


# ------------------------------------------------------------------ lectura


class Medicion(NamedTuple):
    """Un archivo del VSM, tal como viene."""
    ruta: str
    H: np.ndarray  # campo aplicado (Oe)
    m: np.ndarray  # momento (emu)
    vertices: tuple[int, ...]  # índices donde cambia el sentido del campo (del Setup)
    secciones: dict  # {"Units": {...}, "Setup": {...}, "Results": {...}}: texto, como en el archivo
    equipo: dict  # Results del equipo que son números: {"Coercivity": 900.2, …}

    @property
    def nombre(self) -> str:
        return Path(self.ruta).stem


def _numero(texto: str) -> float | None:
    """El texto como número, o None si no lo es."""
    try:
        return float(texto)
    except ValueError:
        return None


def leer_dat(ruta: str | Path) -> Medicion:
    """Archivo madre del VSM (.dat): secciones Units, Setup, Experiment Data y Results.

    Cada sección empieza con una línea de asteriscos con su nombre. En Units, Setup y Results cada
    línea es «Clave valor» (el valor puede faltar). Una clave sola seguida de números es una lista
    (VertexPts, VertexField, SetPointArray). En Experiment Data hay bloques «Nombre Data» con
    DataPoints números cada uno: se usan «MomentX Data» (momento) y «Field Data» (campo).
    """
    lineas = Path(ruta).read_text(encoding="latin-1").splitlines()
    secciones: dict[str, dict] = {}
    bloques: dict[str, list[float]] = {}
    actual, lista, bloque = "", None, None
    for linea in lineas:
        texto = linea.strip()
        cab = re.fullmatch(r"\*{3,}\s*(.+?)\s*\*{3,}", texto)
        if cab:
            actual, lista, bloque = cab.group(1), None, None
            secciones.setdefault(actual, {})
            continue
        if not texto:
            continue
        v = _numero(texto)
        if actual == "Experiment Data":
            if texto.endswith(" Data"):
                bloque = bloques.setdefault(texto[:-5], [])
            elif v is not None and bloque is not None:
                bloque.append(v)
            continue
        if v is not None and lista is not None:  # un valor más de la lista
            lista.append(texto)
            continue
        clave, _, valor = texto.partition(" ")
        if actual:
            secciones[actual][clave] = valor.strip()
            lista = [] if not valor.strip() else None
            if lista is not None:
                secciones[actual][clave] = lista
    H, m = np.array(bloques.get("Field", [])), np.array(bloques.get("MomentX", []))
    if len(H) == 0 or len(H) != len(m):
        raise ValueError("No encontré los bloques «Field Data» y «MomentX Data».")
    setup = secciones.get("Setup", {})
    vertices = tuple(int(float(v)) for v in setup.get("VertexPts", []) or ())
    equipo = {k: n for k, v in secciones.get("Results", {}).items()
              if isinstance(v, str) and (n := _numero(v)) is not None}
    return Medicion(str(ruta), H, m, vertices, secciones, equipo)


def leer_txt(ruta: str | Path) -> Medicion:
    """Archivo de texto del VSM: cabecera, «***DATA***», y columnas Field(G) y Moment(emu).

    No trae Setup ni Results: los vértices del ciclo se buscan en los datos.
    """
    lineas = Path(ruta).read_text(encoding="latin-1").splitlines()
    cabecera, filas = {}, []
    for linea in lineas:
        partes = linea.split()
        if len(partes) >= 2 and (a := _numero(partes[0])) is not None and (b := _numero(partes[1])) is not None:
            filas.append((a, b))
        elif ":" in linea and not filas:
            clave, _, valor = linea.partition(":")
            cabecera[clave.strip()] = valor.strip()
    if not filas:
        raise ValueError("No encontré columnas de campo y momento.")
    datos = np.array(filas)
    return Medicion(str(ruta), datos[:, 0], datos[:, 1], (), {"Cabecera": cabecera}, {})


def leer(ruta: str | Path) -> Medicion:
    """.dat (archivo madre) o, si no, el .txt."""
    return leer_dat(ruta) if str(ruta).lower().endswith(".dat") else leer_txt(ruta)


class Tramos(NamedTuple):
    """Índices de cada parte de la medición."""
    inicial: slice  # de H ≈ 0 a +Hmáx (puede estar vacío)
    descendente: slice  # de +Hmáx a −Hmáx
    ascendente: slice  # de −Hmáx a +Hmáx


def tramos(med: Medicion) -> Tramos:
    """Parte la medición en tramo inicial y ramas, con los vértices del Setup o, si no hay, buscando
    el máximo y el mínimo del campo."""
    n = len(med.H)
    v = med.vertices
    if len(v) == 4 and v[-1] == n - 1:
        a, b, c = v[1], v[2], v[3]
    else:
        a = int(np.argmax(med.H))
        b = a + int(np.argmin(med.H[a:]))
        c = b + int(np.argmax(med.H[b:]))
    return Tramos(slice(0, a + 1), slice(a, b + 1), slice(b, c + 1))


# ------------------------------------------------------------ muestra y ajustes


class Muestra(NamedTuple):
    """Lo que el usuario dice de la muestra."""
    modo: str = "polvo"  # "polvo" o "pastilla"
    masa_mg: float | None = None
    diametro_mm: float | None = None  # pastilla
    espesor_mm: float | None = None  # pastilla
    direccion: str = "OP"  # pastilla: "OP" (campo perpendicular a las caras) o "IP" (en el plano)
    ms_teorica: float | None = None  # emu/g, para comparar con M(Hmáx)


class Ajustes(NamedTuple):
    """Parámetros de los cálculos (iguales para todas las muestras de una pestaña)."""
    puntos_interseccion: int = 6  # puntos de cada ajuste local en las intersecciones con los ejes
    umbral_irr: float = 1.0  # %: diferencia entre ramas, respecto de M(Hmáx), para el campo de irreversibilidad
    criterio_irr: str = "relativo"  # umbral de H_irr: "relativo" (% de M(Hmáx)) o "ruido" (k·σ)
    k_irr: float = 3.0  # umbral de H_irr = k·σ (criterio "ruido")
    h_cerrado_irr: float = 0.0  # Oe: σ se mide en |H| ≥ este campo; 0 = 80 % del campo máximo
    ventana_sg: int = 11  # puntos del suavizado Savitzky–Golay de la derivada (0 = sin suavizar)
    orden_sg: int = 2  # grado del polinomio del suavizado
    puntos_chi: int = 10  # puntos del tramo inicial para la susceptibilidad inicial
    las_hmin: float = 5000.0  # Oe: desde dónde se ajusta la ley de aproximación a la saturación
    corregir_pendiente: bool = False  # restar la recta de alto campo (cambia M: apagado por defecto)
    h_corte: float = 5000.0  # Oe: desde dónde se ajusta esa recta


# --------------------------------------------------- normalización y correcciones


def volumen_cm3(diametro_mm: float, espesor_mm: float) -> float:
    """Volumen del cilindro, V = π (d/2)² t, en cm³ (d y t en mm)."""
    return math.pi * (diametro_mm / 20) ** 2 * (espesor_mm / 10)


def factor_desmagnetizante(diametro_mm: float, espesor_mm: float, direccion: str) -> float:
    """Factor desmagnetizante N del cilindro (0 ≤ N ≤ 1), aproximación del notebook PoderMagnetico_02.

    Campo a lo largo del eje (OP): N_OP = 1 − α / √(α² + 1), con α = t / d (espesor / diámetro).
    Campo en el plano (IP): N_IP = (1 − N_OP) / 2, porque N_x + N_y + N_z = 1 y N_x = N_y.
    Supone magnetización uniforme: a verificar con una referencia.
    """
    alfa = espesor_mm / diametro_mm
    n_op = 1 - alfa / math.sqrt(alfa ** 2 + 1)
    return n_op if direccion == "OP" else (1 - n_op) / 2


def recta_alto_campo(H: np.ndarray, M: np.ndarray, h_corte: float) -> tuple[float, float]:
    """(Ms_alto, χ_alto): ajuste M = Ms_alto · signo(H) + χ_alto · H con los puntos |H| ≥ h_corte.

    Es una recta por rama (+ y −) con la misma pendiente χ_alto: lo que sigue subiendo con el campo
    cuando la muestra ya está saturada (paramagnetismo, diamagnetismo del portamuestras…).
    Mínimos cuadrados.
    """
    usar = np.abs(H) >= h_corte
    if usar.sum() < 4:
        raise ValueError(f"Hay menos de 4 puntos con |H| ≥ {h_corte:g} Oe.")
    A = np.column_stack([np.sign(H[usar]), H[usar]])
    (ms, chi), *_ = np.linalg.lstsq(A, M[usar], rcond=None)
    return float(ms), float(chi)


class Curvas(NamedTuple):
    """Una medición lista para calcular: normalizada y corregida."""
    H: np.ndarray  # Oe (en la pastilla, campo interno)
    H_aplicado: np.ndarray  # Oe
    M: np.ndarray  # en `unidad`
    unidad: str  # "emu/g", "emu/cm³" o "emu"
    tramos: Tramos
    modo: str
    chi_alto: float | None = None  # pendiente restada (unidad/Oe), si se corrigió
    ms_alto: float | None = None
    N: float | None = None  # factor desmagnetizante (pastilla)
    B: np.ndarray | None = None  # G (pastilla)
    volumen: float | None = None  # cm³
    densidad: float | None = None  # g/cm³ (masa / volumen medidos)
    avisos: tuple[str, ...] = ()


def preparar(med: Medicion, mu: Muestra, aj: Ajustes = Ajustes()) -> Curvas:
    """Normaliza el momento y aplica las correcciones pedidas, en este orden:

    1. Polvo: M = m / masa (emu/g). Pastilla: M = m / V (emu/cm³). Sin masa o sin medidas: emu.
    2. Si se pide: se resta la pendiente de alto campo, M → M − χ_alto · H.
    3. Pastilla: campo interno H_int = H − 4π N M y B = H_int + 4π M.
    """
    avisos = []
    H = med.H.astype(float)
    m = med.m.astype(float)
    masa_g = mu.masa_mg / 1000 if mu.masa_mg else None
    volumen = densidad = N = B = None
    if mu.modo == "pastilla" and mu.diametro_mm and mu.espesor_mm:
        volumen = volumen_cm3(mu.diametro_mm, mu.espesor_mm)
        M, unidad = m / volumen, "emu/cm³"
        densidad = masa_g / volumen if masa_g else None
    elif masa_g:
        M, unidad = m / masa_g, "emu/g"
        if mu.modo == "pastilla":
            avisos.append("Faltan diámetro y espesor: M queda en emu/g y no se corrige el campo.")
    else:
        M, unidad = m, "emu"
        avisos.append("Sin masa: M queda en emu.")
    chi = ms = None
    if aj.corregir_pendiente:
        try:
            ms, chi = recta_alto_campo(H, M, aj.h_corte)
            M = M - chi * H
        except ValueError as e:
            avisos.append(f"No se corrigió la pendiente: {e}")
    H_int = H
    if volumen is not None:
        N = factor_desmagnetizante(mu.diametro_mm, mu.espesor_mm, mu.direccion)
        H_int = H - CUATRO_PI * N * M
        B = H_int + CUATRO_PI * M
    return Curvas(H_int, H, M, unidad, tramos(med), mu.modo, chi, ms, N, B, volumen, densidad,
                  tuple(avisos))


# ------------------------------------------------------------- intersecciones con los ejes


class Interseccion(NamedTuple):
    """Valor de y donde x pasa por 0, con un ajuste lineal local y = a + b·x."""
    valor: float  # a: y en x = 0
    pendiente: float  # b = dy/dx en la intersección
    indices: np.ndarray  # puntos usados
    veces: int  # cuántas veces x cambia de signo (más de 1 = ruido cerca de la intersección)


def interseccion(x: np.ndarray, y: np.ndarray, n: int) -> Interseccion:
    """Ajusta una recta y = a + b·x a los n puntos alrededor del primer cambio de signo de x.

    Promedia el ruido solo ahí, sin suavizar el resto. Con n = 2 es la interpolación lineal entre los
    dos puntos vecinos. Se usa para Mr (x = H, y = M), Hci (x = M, y = H), Hc (x = B, y = H) y los
    campos en ±Mr/2.
    """
    signo = np.sign(x)
    cambios = np.nonzero(signo[:-1] * signo[1:] <= 0)[0]
    if len(cambios) == 0:
        return Interseccion(math.nan, math.nan, np.array([], int), 0)
    i = int(cambios[0])
    n = max(2, n)
    ini = max(0, min(i + 1 - n // 2, len(x) - n))
    idx = np.arange(ini, min(ini + n, len(x)))
    b, a = np.polyfit(x[idx], y[idx], 1)
    return Interseccion(float(a), float(b), idx, len(cambios))


def _rama(c: Curvas, cual: str) -> tuple[np.ndarray, np.ndarray]:
    """(H, M) de la rama "descendente" o "ascendente"."""
    s = getattr(c.tramos, cual)
    return c.H[s], c.M[s]


def _en_grilla(c: Curvas, puntos: int = 20001):
    """Las dos ramas interpoladas en la misma grilla de campo: (H, M_desc, M_asc)."""
    Hd, Md = _rama(c, "descendente")
    Ha, Ma = _rama(c, "ascendente")
    tope = min(Hd.max(), Ha.max(), -Hd.min(), -Ha.min())
    Hg = np.linspace(-tope, tope, puntos)
    od, oa = np.argsort(Hd), np.argsort(Ha)
    return Hg, np.interp(Hg, Hd[od], Md[od]), np.interp(Hg, Ha[oa], Ma[oa])


# ------------------------------------------------------------------ parámetros


class Intersecciones(NamedTuple):
    """Las intersecciones del ciclo con los ejes y en ±Mr/2, cada una con su ajuste local (ver `interseccion`)."""
    mr_desc: Interseccion  # M en H = 0, rama descendente
    mr_asc: Interseccion
    hc_desc: Interseccion  # H en M = 0, rama descendente (la pendiente es dH/dM)
    hc_asc: Interseccion
    mitad_mas: Interseccion  # H en M = +Mr/2, rama descendente
    mitad_menos: Interseccion  # H en M = −Mr/2, rama descendente


def intersecciones(c: Curvas, n: int) -> Intersecciones:
    """Ajustes locales de `n` puntos en H = 0 y M = 0 de cada rama, y en M = ±Mr/2 de la descendente,
    con Mr = (Mr,desc − Mr,asc)/2."""
    Hd, Md = _rama(c, "descendente")
    Ha, Ma = _rama(c, "ascendente")
    mr_d, mr_a = interseccion(Hd, Md, n), interseccion(Ha, Ma, n)
    mr = (mr_d.valor - mr_a.valor) / 2
    return Intersecciones(mr_d, mr_a, interseccion(Md, Hd, n), interseccion(Ma, Ha, n),
                  interseccion(Md - mr / 2, Hd, n), interseccion(Md + mr / 2, Hd, n))


def m_hmax(c: Curvas) -> tuple[float, float, float]:
    """(M(Hmáx), Hmáx, Hmín): promedio de |M| en el punto de campo más alto y en el más bajo."""
    s = slice(c.tramos.descendente.start, c.tramos.ascendente.stop)
    H, M = c.H_aplicado[s], c.M[s]
    i, j = int(np.argmax(H)), int(np.argmin(H))
    return (M[i] - M[j]) / 2, float(H[i]), float(H[j])


CRITERIOS_IRR = {"relativo": "Proporcional a M(Hmáx)", "ruido": "Proporcional al ruido de ΔM"}


def campo_irreversibilidad(H: np.ndarray, dM: np.ndarray, umbral: float) -> tuple[float, float]:
    """(H_irr+, H_irr−): el |H| más alto, en cada sentido, donde ΔM = M_desc − M_asc supera `umbral`."""
    abierto = dM > umbral
    pos = H[(H > 0) & abierto]
    neg = H[(H < 0) & abierto]
    return float(pos.max()) if len(pos) else math.nan, float(neg.min()) if len(neg) else math.nan


class Irreversibilidad(NamedTuple):
    """ΔM entre ramas y H_irr con los dos criterios de umbral."""
    H: np.ndarray  # grilla común de campo (Oe)
    dM: np.ndarray  # M_desc − M_asc en esa grilla
    umbral_relativo: float  # umbral_irr % de M(Hmáx)
    h_cerrado: float  # Oe: σ se mide en |H| ≥ h_cerrado
    sigma: float  # raíz del valor cuadrático medio de ΔM en |H| ≥ h_cerrado
    umbral_ruido: float  # k·σ
    relativo: tuple[float, float]  # (H_irr+, H_irr−) con el umbral relativo
    ruido: tuple[float, float]  # (H_irr+, H_irr−) con el umbral k·σ

    def h_irr(self, criterio: str) -> float:
        """(H_irr+ − H_irr−)/2 con el criterio elegido."""
        hp, hn = self.relativo if criterio == "relativo" else self.ruido
        return (hp - hn) / 2


def irreversibilidad(c: Curvas, aj: Ajustes, m_max: float) -> Irreversibilidad:
    """Las dos ramas se interpolan en una grilla común (`_en_grilla`) y se resta ΔM = M_desc − M_asc.

    Umbral relativo: umbral_irr % de M(Hmáx). Umbral de ruido: k·σ, con σ = raíz del valor cuadrático
    medio de ΔM en |H| ≥ h_cerrado (zona donde el ciclo se toma como cerrado; 0 = 80 % del campo máximo
    de la grilla). En cada caso, H_irr± = el |H| más alto donde ΔM supera el umbral (`campo_irreversibilidad`).
    """
    Hg, Md, Ma = _en_grilla(c)
    dM = Md - Ma
    h_cerrado = aj.h_cerrado_irr if aj.h_cerrado_irr > 0 else 0.8 * float(Hg.max())
    zona = np.abs(Hg) >= h_cerrado
    sigma = float(np.sqrt(np.mean(dM[zona] ** 2))) if zona.sum() >= 3 else math.nan
    rel = aj.umbral_irr / 100 * abs(m_max)
    ruido = aj.k_irr * sigma
    return Irreversibilidad(Hg, dM, rel, h_cerrado, sigma, ruido, campo_irreversibilidad(Hg, dM, rel),
                            campo_irreversibilidad(Hg, dM, ruido) if math.isfinite(ruido) else (math.nan,) * 2)


def areas(c: Curvas) -> dict[str, float]:
    """Área encerrada por el ciclo, ∮ H dM, total y por cuadrante (unidad · Oe; emu·Oe = erg).

    Total: fórmula del polígono (shoelace) sobre el ciclo cerrado (rama descendente + ascendente).
    Por cuadrante: ∫ (M_desc − M_asc) dH en una grilla común, separando la parte con M > 0 y M < 0
    (así se cortan las intersecciones con los ejes) y H > 0 y H < 0. Regla del trapecio.
    """
    s = slice(c.tramos.descendente.start, c.tramos.ascendente.stop)
    x, y = c.H[s], c.M[s]
    x, y = np.r_[x, x[0]], np.r_[y, y[0]]
    total = 0.5 * abs(np.sum(x[:-1] * y[1:] - x[1:] * y[:-1]))
    Hg, Md, Ma = _en_grilla(c)
    pos, neg = Hg >= 0, Hg <= 0
    arriba = np.maximum(Md, 0) - np.maximum(Ma, 0)
    abajo = np.minimum(Md, 0) - np.minimum(Ma, 0)
    q = {"area_q1": np.trapezoid(arriba[pos], Hg[pos]), "area_q2": np.trapezoid(arriba[neg], Hg[neg]),
         "area_q3": np.trapezoid(abajo[neg], Hg[neg]), "area_q4": np.trapezoid(abajo[pos], Hg[pos])}
    return {"area": float(total), **{k: float(v) for k, v in q.items()}}


def susceptibilidad_inicial(c: Curvas, n: int):
    """(χ_i, M₀, H₀, índices): pendiente de la recta M = M₀' + χ_i · H por los n primeros puntos.

    Es la susceptibilidad inicial solo si la muestra estaba desmagnetizada: por eso se informan M₀ y
    H₀ (el primer punto), para compararlos con Mr. None si no hay tramo inicial.
    """
    s = c.tramos.inicial
    H, M = c.H[s], c.M[s]
    if len(H) < max(n, 2):
        return None
    chi, _ = np.polyfit(H[:n], M[:n], 1)
    return float(chi), float(M[0]), float(H[0]), np.arange(n)


class Derivada(NamedTuple):
    """dM/dH de una rama."""
    H: np.ndarray
    cruda: np.ndarray  # sin suavizar
    suave: np.ndarray  # con Savitzky–Golay (igual a cruda si ventana = 0)
    pico: float  # H del máximo de la suavizada
    altura: float
    fwhm: float  # ancho a media altura (Oe)
    picos: tuple[float, ...]  # H de los máximos con prominencia ≥ 20 % del mayor


def _ancho_medio(x: np.ndarray, y: np.ndarray, i: int) -> float:
    """Ancho a media altura alrededor del máximo y[i], interpolando linealmente los bordes."""
    mitad = y[i] / 2
    izq = i
    while izq > 0 and y[izq] > mitad:
        izq -= 1
    der = i
    while der < len(y) - 1 and y[der] > mitad:
        der += 1
    xi = np.interp(mitad, [y[izq], y[izq + 1]], [x[izq], x[izq + 1]]) if y[izq] <= mitad else x[izq]
    xd = np.interp(mitad, [y[der], y[der - 1]], [x[der], x[der - 1]]) if y[der] <= mitad else x[der]
    return float(abs(xd - xi))


EXTREMOS = 0.95  # fracción de Hmáx: más allá, la rama está dando la vuelta y no se busca el pico


def derivada(c: Curvas, cual: str, ventana: int, orden: int) -> Derivada:
    """dM/dH de la rama: diferencias centradas (np.gradient) sobre M cruda y sobre M suavizada.

    Suavizado Savitzky–Golay: en cada punto ajusta un polinomio de grado `orden` a los `ventana`
    puntos centrados ahí y toma su valor. Ventana 0 = sin suavizar. La rama se ordena de menor a
    mayor H. En los extremos el campo da la vuelta y casi no cambia entre puntos: ahí dM/dH se
    dispara sin significado. Por eso se quitan los puntos con |H| > EXTREMOS · Hmáx y los que están a
    menos de un cuarto del paso típico del anterior. El pico se busca en la suavizada.
    """
    H, M = _rama(c, cual)
    o = np.argsort(H)
    H, M = H[o], M[o]
    usar = np.abs(H) <= EXTREMOS * np.abs(H).max()
    H, M = H[usar], M[usar]
    paso = np.median(np.diff(H))
    separados = np.r_[True, np.diff(H) > 0.25 * paso]
    H, M = H[separados], M[separados]
    cruda = np.gradient(M, H)
    if ventana and ventana > orden + 1:
        v = ventana + (ventana + 1) % 2  # impar
        suave = np.gradient(savgol_filter(M, v, orden), H)
    else:
        suave = cruda
    i = int(np.argmax(suave))
    todos, _ = find_peaks(suave, prominence=0.2 * suave[i])
    return Derivada(H, cruda, suave, float(H[i]), float(suave[i]), _ancho_medio(H, suave, i),
                    tuple(float(H[k]) for k in todos))


def _ley_a(H, ms, b, chi):
    """Modelo A: M = Ms (1 − b/H²) + χ H."""
    return ms * (1 - b / H ** 2) + chi * H


def _ley_b(H, ms, a, b, chi):
    """Modelo B: M = Ms (1 − a/H − b/H²) + χ H."""
    return ms * (1 - a / H - b / H ** 2) + chi * H


class LeyAproximacion(NamedTuple):
    """Ajuste de la ley de aproximación a la saturación."""
    modelo: str  # clave de MODELOS_LEY: "A" o "B"
    valores: dict  # parámetro → valor
    errores: dict  # parámetro → error (raíz de la diagonal de la covarianza)
    H: np.ndarray  # puntos usados (H > 0; los de H < 0 se dan vuelta)
    M: np.ndarray
    rms: float  # residuo cuadrático medio
    ha_uniaxial: float  # √(15 b), Oe
    ha_cubica: float  # √(52,5 b), Oe
    signo: np.ndarray  # signo de H medido en cada punto usado (+1 o −1, los de −1 se dieron vuelta)


# Los dos ajustes de la ley de aproximación: clave → (nombre, fórmula).
MODELOS_LEY = {"A": ("Modelo A", r"$M = M_s\,(1 - b/H^2) + \chi H$"),
               "B": ("Modelo B", r"$M = M_s\,(1 - a/H - b/H^2) + \chi H$")}


def ley_aproximacion(c: Curvas, h_min: float, modelo: str) -> LeyAproximacion:
    """Ajusta M(H) en |H| ≥ h_min con el modelo A o B (MODELOS_LEY) (mínimos cuadrados no lineales, curve_fit).

    Usa las dos ramas: los puntos con H ≤ −h_min se dan vuelta (H → −H, M → −M). De b sale el campo
    de anisotropía de un policristal con ejes al azar: HA = √(15 b) si es uniaxial, √(52,5 b) si es
    cúbico. Es una anisotropía efectiva (incluye tensiones, forma, interacciones).
    """
    s = slice(c.tramos.descendente.start, c.tramos.ascendente.stop)
    H, M = c.H[s], c.M[s]
    usar = np.abs(H) >= h_min
    Hu = np.abs(H[usar])
    Mu = M[usar] * np.sign(H[usar])
    if len(Hu) < 6:
        raise ValueError(f"Hay menos de 6 puntos con |H| ≥ {h_min:g} Oe.")
    ms0 = float(Mu.max())
    if modelo == "A":
        f, nombres, p0 = _ley_a, ("Ms", "b", "chi"), (ms0, 0.01 * h_min ** 2, 0.0)
    else:
        f, nombres, p0 = _ley_b, ("Ms", "a", "b", "chi"), (ms0, 0.0, 0.01 * h_min ** 2, 0.0)
    p, cov = curve_fit(f, Hu, Mu, p0=p0, maxfev=20000)
    err = np.sqrt(np.clip(np.diag(cov), 0, None))
    valores = dict(zip(nombres, map(float, p)))
    b = valores["b"]
    rms = float(np.sqrt(np.mean((Mu - f(Hu, *p)) ** 2)))
    ha_u = math.sqrt(15 * b) if b > 0 else math.nan
    ha_c = math.sqrt(52.5 * b) if b > 0 else math.nan
    return LeyAproximacion(modelo, valores, dict(zip(nombres, map(float, err))), Hu, Mu, rms, ha_u, ha_c,
                           np.sign(H[usar]))


def producto_energia(c: Curvas):
    """Pastilla: (Hc, (BH)máx, H y B del punto) con el campo interno.

    Hc: H donde B = 0 (interpolación entre los dos puntos vecinos), promedio de |H| en las dos ramas.
    (BH)máx: máximo de −B·H en el 2.º cuadrante de la rama descendente (−Hc ≤ H ≤ 0), con B
    interpolado linealmente en 2001 puntos (si Hc es chico, puede no haber datos medidos ahí). En
    G·Oe; ×10⁻⁶ da MGOe.
    """
    if c.B is None:
        return None
    hc = []
    for cual in ("descendente", "ascendente"):
        s = getattr(c.tramos, cual)
        hc.append(abs(interseccion(c.B[s], c.H[s], 2).valor))
    s = c.tramos.descendente
    H, B = c.H[s], c.B[s]
    o = np.argsort(H)
    h_b0 = interseccion(B, H, 2).valor  # rama descendente: B = 0 en H = −Hc
    if not math.isfinite(h_b0) or h_b0 >= 0:
        return float(np.mean(hc)), math.nan, math.nan, math.nan
    Hg = np.linspace(h_b0, 0, 2001)
    Bg = np.interp(Hg, H[o], B[o])
    k = int(np.argmax(-Bg * Hg))
    return float(np.mean(hc)), float(-Bg[k] * Hg[k]), float(Hg[k]), float(Bg[k])


def parametros(c: Curvas, mu: Muestra, aj: Ajustes) -> dict[str, float]:
    """Todos los parámetros de una muestra. Clave → valor (nan si no se pudo calcular).

    Ver PARAMETROS para el nombre y la unidad de cada clave.
    """
    p: dict[str, float] = {}
    n = aj.puntos_interseccion
    p["m_max"], p["h_max"], _ = m_hmax(c)
    p["ms_teorica"] = mu.ms_teorica if mu.ms_teorica else math.nan
    p["m_rel"] = p["m_max"] / mu.ms_teorica if mu.ms_teorica and c.unidad == "emu/g" else math.nan
    cr = intersecciones(c, n)
    mr_d, mr_a, hc_d, hc_a = cr.mr_desc, cr.mr_asc, cr.hc_desc, cr.hc_asc
    p["mr"] = (mr_d.valor - mr_a.valor) / 2
    p["mr_corrimiento"] = (mr_d.valor + mr_a.valor) / 2
    p["hci"] = (abs(hc_d.valor) + abs(hc_a.valor)) / 2
    p["hc_corrimiento"] = (hc_d.valor + hc_a.valor) / 2
    p["mr_mmax"] = p["mr"] / p["m_max"]
    p["h_irr"] = irreversibilidad(c, aj, p["m_max"]).h_irr(aj.criterio_irr)
    # pendiente dM/dH en Hci: la recta local es H = a + b·M, así que dM/dH = 1/b
    pend = (abs(1 / hc_d.pendiente) + abs(1 / hc_a.pendiente)) / 2
    p["pendiente_hc"] = pend
    p["s_estrella"] = 1 - p["mr"] / (p["hci"] * pend)
    p["dh3"] = cr.mitad_mas.valor - cr.mitad_menos.valor
    p["sfd3"] = 1 - p["dh3"] / p["hci"]
    p.update(areas(c))
    ini = susceptibilidad_inicial(c, aj.puntos_chi)
    p["chi_i"], p["m0"], p["h0"] = ini[:3] if ini else (math.nan,) * 3
    p["m0_mr"] = p["m0"] / p["mr"] if ini else math.nan
    d = derivada(c, "descendente", aj.ventana_sg, aj.orden_sg)
    p["pico_dmdh"], p["fwhm_dmdh"] = d.pico, d.fwhm
    p["dh_hci"] = d.fwhm / p["hci"]
    p["n_picos"] = float(len(d.picos))
    p["N"] = c.N if c.N is not None else math.nan
    p["densidad"] = c.densidad if c.densidad is not None else math.nan
    pe = producto_energia(c)
    p["hc_b"], p["bhmax"] = (pe[0], pe[1] * 1e-6) if pe else (math.nan, math.nan)
    return p


# Clave, nombre claro, unidad ("M" = la de la magnetización; "M·Oe", "M/Oe": derivadas de esa).
PARAMETROS = (
    ("m_max", "M a campo máximo, M(Hmáx)", "M"),
    ("h_max", "Campo máximo, Hmáx", "Oe"),
    ("ms_teorica", "Ms teórica", "emu/g"),
    ("m_rel", "M(Hmáx) / Ms teórica", ""),
    ("mr", "Remanencia, Mr", "M"),
    ("hci", "Coercitividad intrínseca, Hci (M = 0)", "Oe"),
    ("mr_mmax", "Mr / M(Hmáx)", ""),
    ("h_irr", "Campo de irreversibilidad, H_irr", "Oe"),
    ("pendiente_hc", "Pendiente dM/dH en Hci", "M/Oe"),
    ("s_estrella", "Qué tan abrupta es la inversión en Hc, S*", ""),
    ("dh3", "Campo para invertir de +Mr/2 a −Mr/2, dH3", "Oe"),
    ("sfd3", "1 − dH3/Hci, SFD3", ""),
    ("pico_dmdh", "Pico de dM/dH (rama descendente)", "Oe"),
    ("fwhm_dmdh", "Ancho a media altura del pico de dM/dH", "Oe"),
    ("dh_hci", "Ancho del pico / Hci", ""),
    ("n_picos", "Picos en dM/dH (prominencia ≥ 20 % del mayor)", ""),
    ("area", "Área del ciclo (pérdida por histéresis)", "M·Oe"),
    ("chi_i", "Susceptibilidad inicial, χᵢ", "M/Oe"),
    ("m0", "M en el primer punto, M₀", "M"),
    ("h0", "Campo en el primer punto, H₀", "Oe"),
    ("m0_mr", "M₀ / Mr", ""),
    ("hc_corrimiento", "Corrimiento horizontal del ciclo", "Oe"),
    ("mr_corrimiento", "Corrimiento vertical del ciclo", "M"),
    ("N", "Factor desmagnetizante, N", ""),
    ("densidad", "Densidad de la pastilla (masa / volumen)", "g/cm³"),
    ("hc_b", "Coercitividad Hc (B = 0)", "Oe"),
    ("bhmax", "Producto de energía, (BH)máx", "MGOe"),
)
SOLO_PASTILLA = {"N", "densidad", "hc_b", "bhmax"}
# Símbolo compacto de cada parámetro para la tabla de la imagen (notación matemática de matplotlib).
SIMBOLOS_PARAMETRO = {
    "m_max": r"$M(H_\mathrm{máx})$", "h_max": r"$H_\mathrm{máx}$", "ms_teorica": r"$M_s^\mathrm{T}$",
    "m_rel": r"$M(H_\mathrm{máx})/M_s^\mathrm{T}$", "mr": r"$M_r$", "hci": r"$H_{ci}$",
    "mr_mmax": r"$M_r/M(H_\mathrm{máx})$", "h_irr": r"$H_\mathrm{irr}$", "pendiente_hc": r"$(dM/dH)_{H_{ci}}$",
    "s_estrella": r"$S^*$", "dh3": r"$\Delta H_3$", "sfd3": "SFD3", "pico_dmdh": r"$H$ del pico de $dM/dH$",
    "fwhm_dmdh": r"FWHM de $dM/dH$", "dh_hci": r"FWHM$/H_{ci}$", "n_picos": r"Picos de $dM/dH$",
    "area": "Área del ciclo", "chi_i": r"$\chi_i$", "m0": r"$M_0$", "h0": r"$H_0$", "m0_mr": r"$M_0/M_r$",
    "hc_corrimiento": "Corrimiento en $H$", "mr_corrimiento": "Corrimiento en $M$", "N": r"$N$",
    "densidad": r"$\rho$", "hc_b": r"$H_c$", "bhmax": r"$(BH)_\mathrm{máx}$",
}
NOMBRES = {k: n for k, n, _ in PARAMETROS}


def numero(v, cifras: int = 5) -> str:
    """Número con `cifras` cifras significativas y coma decimal; «—» si no hay valor."""
    if not isinstance(v, (int, float)):
        return str(v)
    if not math.isfinite(v):
        return "—"
    return f"{v:.{cifras}g}".replace(".", ",")


class TablaImagen(NamedTuple):
    """Tabla de parámetros para poner debajo del gráfico guardado."""
    encabezados: list[str]
    filas: list[list[str]]
    colores: list[str]  # color de cada muestra (para su nombre)


def tabla_imagen(nombres: list[str], params: list[dict], unidades_M: list[str], colores: list[str],
                 claves: list[str]) -> TablaImagen:
    """Una fila por muestra: su nombre y los parámetros elegidos, con símbolo y unidad en el encabezado
    (si las muestras tienen unidades distintas, se listan todas)."""
    encabezados = ["Muestra"]
    for k in claves:
        us = sorted({unidad_de(k, u) for u in unidades_M} - {""})
        encabezados.append(SIMBOLOS_PARAMETRO.get(k, NOMBRES[k]) + (f" ({' / '.join(us)})" if us else ""))
    filas = [[n] + [numero(p.get(k, math.nan)) for k in claves] for n, p in zip(nombres, params)]
    return TablaImagen(encabezados, filas, colores)


def alto_tabla(t: TablaImagen | None, e: Estilo) -> float:
    """Alto en pulgadas que ocupa la tabla debajo de los paneles (0 si no hay tabla)."""
    if t is None:
        return 0.0
    return (len(t.filas) + 1) * e.fuente * 0.75 * 2.0 / 72 + 0.25


def dibujar_tabla(fig: Figure, t: TablaImagen, e: Estilo, alto_rel: float) -> None:
    """Tabla en la franja inferior de la figura (fracción `alto_rel` del alto), con líneas horizontales:
    arriba y abajo del encabezado y al final."""
    from matplotlib.font_manager import FontProperties
    from matplotlib.textpath import TextToPath
    ax = fig.add_axes((0.02, 0.01, 0.96, alto_rel - 0.02))
    ax.axis("off")
    # Ancho de cada columna = su texto más ancho + margen. Si la tabla no entra en el ancho de la
    # imagen, se achica la letra en la misma proporción.
    letra = e.fuente * 0.75
    medir = TextToPath()
    prop = FontProperties(size=letra)
    anchos = []
    for col in range(len(t.encabezados)):
        textos = [t.encabezados[col]] + [f[col] for f in t.filas]
        pt = max(medir.get_text_width_height_descent(s, prop, ismath="$" in s)[0] for s in textos)
        anchos.append(pt / 72 + 0.15)  # pulgadas
    disponible = fig.get_figwidth() * 0.96
    factor = min(1.0, disponible / sum(anchos))
    letra *= factor
    tb = ax.table(cellText=t.filas, colLabels=t.encabezados, loc="center", cellLoc="center",
                  colWidths=[a * factor / disponible for a in anchos])
    tb.auto_set_font_size(False)
    tb.set_fontsize(letra)
    ultima = len(t.filas)
    for (fila, col), celda in tb.get_celld().items():
        celda.set_linewidth(e.ancho_borde * 0.8)
        celda.visible_edges = "TB" if fila == 0 else ("B" if fila == ultima else "")
        if fila > 0 and col == 0:
            celda.get_text().set_color(t.colores[fila - 1])
    tb.scale(1, 1.5)


def unidad_de(clave: str, unidad_M: str) -> str:
    """Unidad de un parámetro para una magnetización en `unidad_M`."""
    u = next(u for k, _, u in PARAMETROS if k == clave)
    if u == "M":
        return unidad_M
    if u == "M·Oe":  # emu·Oe = erg
        return {"emu/g": "erg/g", "emu/cm³": "erg/cm³", "emu": "erg"}[unidad_M]
    if u == "M/Oe":
        return f"{unidad_M}/Oe"
    return u


# --------------------------------------------------------- comparación con el equipo

COMPARABLES = (  # (clave propia, clave del equipo)
    ("hci", "Coercivity"), ("mr", "Retentivity"), ("m_max", "Magnetization"),
    ("mr_mmax", "Squareness"), ("pendiente_hc", "SlopeAtHc"), ("s_estrella", "SStar"), ("dh3", "dH3"), ("sfd3", "SFD3"),
    ("area", "TotalArea"), ("area_q1", "AreaFirstQuad"), ("area_q2", "AreaSecondQuad"),
    ("area_q3", "AreaThirdQuad"), ("area_q4", "AreaFourthQuad"), ("pendiente_2", "InitialSlope"),
)


def comparar_con_equipo(med: Medicion, aj: Ajustes) -> list[tuple[str, float, float, float]]:
    """[(parámetro, propio, equipo, diferencia %)] en emu y Oe, sin correcciones (como el equipo).

    «pendiente_2» es la pendiente entre los dos primeros puntos, que es lo que el equipo llama
    InitialSlope.
    """
    c = preparar(med, Muestra())
    p = parametros(c, Muestra(), aj)
    ini = susceptibilidad_inicial(c, 2)
    p["pendiente_2"] = ini[0] if ini else math.nan
    filas = []
    for propia, del_equipo in COMPARABLES:
        if del_equipo in med.equipo:
            e, v = med.equipo[del_equipo], p.get(propia, math.nan)
            dif = 100 * (abs(v) - abs(e)) / abs(e) if e else math.nan
            filas.append((f"{del_equipo} ({propia})", v, e, dif))
    return filas


# --------------------------------------------------------------------- figuras


class Estilo(NamedTuple):
    """Todo lo que se puede cambiar del aspecto de los gráficos."""
    tipo_linea: str = "continua"
    ancho_linea: float = 1.2
    simbolo: str = "ninguno"
    tam_simbolo: float = 3.0
    hueco: bool = True
    fuente: float = 13
    titulo_x: str = ""  # vacío = automático
    titulo_y: str = ""
    paso_x: float = 0.0  # intervalo entre marcas principales; 0 = automático
    paso_y: float = 0.0
    largo_tick: float = 5.0
    ancho_borde: float = 1.0
    ver_leyenda: bool = True
    ver_ejes_cero: bool = True  # rectas H = 0 y M = 0
    ver_inicial: bool = True  # dibujar el tramo inicial (mismo estilo que el ciclo)
    filas: int = 1  # filas de paneles (se agregan las que hagan falta)
    columnas: int = 2  # columnas de paneles
    comun_x: bool = False  # paneles de una columna pegados, con el eje horizontal común
    comun_y: bool = False  # paneles de una fila pegados, con el eje vertical común
    aspecto: float = 0.0  # alto/ancho de cada panel; 0 = libre
    ancho_cm: float = 14.0  # de cada panel, en la imagen guardada
    alto_cm: float = 11.0
    ppp: int = 300
    # Estilo por rama (prefijos de RAMAS). Sin estilo propio, la rama usa el general de arriba.
    # Color vacío = color de la muestra.
    ini_propio: bool = False
    ini_color: str = ""
    ini_linea: str = "continua"
    ini_ancho: float = 1.2
    ini_simbolo: str = "ninguno"
    ini_tam: float = 3.0
    desc_propio: bool = False
    desc_color: str = ""
    desc_linea: str = "continua"
    desc_ancho: float = 1.2
    desc_simbolo: str = "ninguno"
    desc_tam: float = 3.0
    asc_propio: bool = False
    asc_color: str = ""
    asc_linea: str = "continua"
    asc_ancho: float = 1.2
    asc_simbolo: str = "ninguno"
    asc_tam: float = 3.0


SIMBOLOS = {"ninguno": "", "círculo": "o", "cuadrado": "s", "triángulo": "^", "rombo": "D"}
TIPOS_LINEA = {"continua": "-", "discontinua": "--", "punteada": ":", "punto y raya": "-.", "sin línea": ""}
RAMAS = {"inicial": "ini", "descendente": "desc", "ascendente": "asc"}  # tramo de Tramos → prefijo en Estilo
VISTAS = {"ciclo": "Ciclo M(H)", "derivada": "dM/dH (distribución de campos de inversión)",
          "aplicado": "Ciclo con el campo aplicado (sin corregir)", "bh": "B(H) y (BH)máx (pastilla)"}


class Serie(NamedTuple):
    """Una muestra para dibujar."""
    nombre: str
    curvas: Curvas
    color: str
    panel: int
    aj: Ajustes


def _ejes_bonitos(ax, e: Estilo) -> None:
    """Ticks hacia adentro en los cuatro bordes, grosores y relación de aspecto del estilo."""
    ax.tick_params(direction="in", top=True, right=True, which="both", length=e.largo_tick,
                   width=e.ancho_borde, labelsize=e.fuente * 0.85)
    for borde in ax.spines.values():
        borde.set_linewidth(e.ancho_borde)
    if e.aspecto > 0:
        ax.set_box_aspect(e.aspecto)
    if e.paso_x > 0:
        ax.xaxis.set_major_locator(_Paso(e.paso_x))
    if e.paso_y > 0:
        ax.yaxis.set_major_locator(_Paso(e.paso_y))


def formato(e: Estilo, color: str, rama: str | None = None) -> dict:
    """Argumentos de `plot` para una curva: los del estilo general o, si la rama tiene estilo propio,
    los de esa rama («inicial», «descendente» o «ascendente»)."""
    p = RAMAS.get(rama)
    if p and getattr(e, f"{p}_propio"):
        color = getattr(e, f"{p}_color") or color
        tipo, ancho = getattr(e, f"{p}_linea"), getattr(e, f"{p}_ancho")
        simbolo, tam = getattr(e, f"{p}_simbolo"), getattr(e, f"{p}_tam")
    else:
        tipo, ancho, simbolo, tam = e.tipo_linea, e.ancho_linea, e.simbolo, e.tam_simbolo
    ls = TIPOS_LINEA.get(tipo, "-")
    marca = SIMBOLOS.get(simbolo, "")
    return dict(color=color, ls=ls or "-", lw=ancho if ls else 0, marker=marca or None, ms=tam,
                mfc="white" if e.hueco and marca else color, mec=color)


def _trazo(ax, x, y, color, e: Estilo, rama: str | None = None, **kw):
    """Una curva con la línea y el símbolo del estilo (general o de la rama)."""
    return ax.plot(x, y, **{**formato(e, color, rama), **kw})


def _ramas(ax, x, y, tr: Tramos, color: str, e: Estilo, nombre: str) -> None:
    """Rama descendente, rama ascendente y, si se pide, curva inicial, cada una con su estilo.
    El nombre de la muestra (leyenda) va en la rama descendente."""
    _trazo(ax, x[tr.descendente], y[tr.descendente], color, e, "descendente", label=nombre)
    _trazo(ax, x[tr.ascendente], y[tr.ascendente], color, e, "ascendente")
    if e.ver_inicial and tr.inicial.stop - tr.inicial.start > 1:
        _trazo(ax, x[tr.inicial], y[tr.inicial], color, e, "inicial")


def grilla(n: int, e: Estilo) -> tuple[int, int]:
    """(filas, columnas) para n paneles: las columnas del estilo (no más que paneles) y las filas del
    estilo, o más si no entran. Los paneles se ubican por filas, de izquierda a derecha."""
    cols = max(1, min(e.columnas, n))
    return max(e.filas, math.ceil(n / cols)), cols


class _Paso(Locator):
    """Marcas cada `paso` (el intervalo que eligió el usuario) mientras en la vista entren entre 2 y 30;
    si no (mucho zoom o vista muy amplia), las marcas automáticas de matplotlib."""

    def __init__(self, paso: float):
        self.paso = paso
        self.fijo, self.auto = MultipleLocator(paso), AutoLocator()

    def set_axis(self, axis):
        super().set_axis(axis)
        self.fijo.set_axis(axis)
        self.auto.set_axis(axis)

    def __call__(self):
        v0, v1 = sorted(self.axis.get_view_interval())
        cantidad = math.floor(v1 / self.paso) - math.ceil(v0 / self.paso) + 1
        return self.fijo() if 2 <= cantidad <= 30 else self.auto()

    def tick_values(self, vmin, vmax):
        return self.fijo.tick_values(vmin, vmax)


class _SinExtremo(Locator):
    """Las marcas de otro localizador sin la más alta («superior») o la más baja («inferior») dentro de
    la vista: evita que los números de dos paneles pegados se encimen en la unión."""

    def __init__(self, base: Locator, extremo: str):
        self.base, self.extremo = base, extremo

    def __call__(self):
        self.base.set_axis(self.axis)
        lo, hi = sorted(self.axis.get_view_interval())
        marcas = [m for m in self.base() if lo <= m <= hi]
        if len(marcas) > 2:
            marcas = marcas[:-1] if self.extremo == "superior" else marcas[1:]
        return marcas


class Anotacion(NamedTuple):
    """Texto, flecha, rectángulo, elipse o línea sobre un panel, en coordenadas de los datos."""
    tipo: str  # uno de TIPOS_ANOTACION
    vista: str  # vista del gráfico en la que se dibuja (clave de VISTAS)
    panel: int  # número de panel de las muestras
    x0: float  # texto: posición; flecha: posición del texto; resto: un extremo o esquina
    y0: float
    x1: float = 0.0  # flecha: punto señalado; resto: el otro extremo o esquina
    y1: float = 0.0
    texto: str = ""
    color: str = "#000000"
    tam: float = 11.0  # tamaño de letra (pt)
    ancho: float = 1.0  # grosor de línea (pt)
    recuadro: bool = False  # texto dentro de un recuadro


TIPOS_ANOTACION = ("texto", "flecha", "rectángulo", "elipse", "línea")


def dibujar_anotacion(ax, a: Anotacion) -> None:
    """Dibuja una anotación sin cambiar la escala de los ejes (add_artist no amplía los límites)."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Ellipse, Rectangle
    caja = dict(boxstyle="round,pad=0.3", fc="white", ec=a.color, lw=a.ancho) if a.recuadro else None
    if a.tipo == "texto":
        ax.text(a.x0, a.y0, a.texto, color=a.color, fontsize=a.tam, bbox=caja, va="center")
    elif a.tipo == "flecha":
        ax.annotate(a.texto, xy=(a.x1, a.y1), xytext=(a.x0, a.y0), color=a.color, fontsize=a.tam, bbox=caja,
                    ha="center", va="center", annotation_clip=False,
                    arrowprops=dict(arrowstyle="->", color=a.color, lw=a.ancho, shrinkA=3, shrinkB=0))
    elif a.tipo == "rectángulo":
        ax.add_artist(Rectangle((min(a.x0, a.x1), min(a.y0, a.y1)), abs(a.x1 - a.x0), abs(a.y1 - a.y0),
                                fill=False, ec=a.color, lw=a.ancho))
    elif a.tipo == "elipse":
        ax.add_artist(Ellipse(((a.x0 + a.x1) / 2, (a.y0 + a.y1) / 2), abs(a.x1 - a.x0), abs(a.y1 - a.y0),
                              fill=False, ec=a.color, lw=a.ancho))
    elif a.tipo == "línea":
        ax.add_artist(Line2D([a.x0, a.x1], [a.y0, a.y1], color=a.color, lw=a.ancho))


def dibujar_paneles(fig: Figure, series: list[Serie], vista: str, e: Estilo,
                    anotaciones: list[Anotacion] = (), tabla: TablaImagen | None = None) -> list:
    """Dibuja las series en sus paneles (grilla de filas × columnas del estilo). Devuelve los ejes.

    Con `e.comun_x`, los paneles de cada columna comparten el eje horizontal y van pegados: solo el de
    abajo lleva números y título de ese eje. Con `e.comun_y`, lo mismo por filas con el eje vertical
    (números y título solo en el de la izquierda). Para que no se encimen los números en la unión, se
    quita la marca extrema de cada panel interior.
    """
    fig.clear()
    paneles = sorted({s.panel for s in series}) or [1]
    filas, cols = grilla(len(paneles), e)
    ejes, en = [], {}
    for k, pnum in enumerate(paneles):
        fila, col = divmod(k, cols)
        compartir = {}
        if e.comun_x and fila > 0:
            compartir["sharex"] = en[(0, col)]
        if e.comun_y and col > 0:
            compartir["sharey"] = en[(fila, 0)]
        ax = fig.add_subplot(filas, cols, k + 1, **compartir)
        en[(fila, col)] = ax
        _ejes_bonitos(ax, e)
        unidades = set()
        for s in (s for s in series if s.panel == pnum):
            c = s.curvas
            unidades.add(c.unidad)
            if vista == "derivada":
                for cual, estilo_linea in (("descendente", "-"), ("ascendente", "--")):
                    d = derivada(c, cual, s.aj.ventana_sg, s.aj.orden_sg)
                    ax.plot(d.H, d.cruda, ".", ms=1.5, color=s.color, alpha=0.25)
                    _trazo(ax, d.H, d.suave, s.color, e, ls=estilo_linea,
                           label=s.nombre if cual == "descendente" else None)
            elif vista == "bh" and c.B is not None:
                _ramas(ax, c.H, c.B, c.tramos, s.color, e, s.nombre)
                pe = producto_energia(c)
                if pe and math.isfinite(pe[1]):
                    ax.add_patch(_rectangulo(pe[2], pe[3], s.color))
            else:
                H = c.H_aplicado if vista == "aplicado" else c.H
                _ramas(ax, H, c.M, c.tramos, s.color, e, s.nombre)
        u = " / ".join(sorted(unidades)) or "emu"
        tx = {"aplicado": "H aplicado (Oe)"}.get(vista, "H (Oe)" if vista != "bh" else "H interno (Oe)")
        ty = {"derivada": f"dM/dH ({u}/Oe)", "bh": "B (G)"}.get(vista, f"M ({u})")
        abajo = k + cols >= len(paneles)  # no hay panel debajo
        if e.comun_x and not abajo:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel(e.titulo_x or tx, fontsize=e.fuente)
        if e.comun_y and col > 0:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel(e.titulo_y or ty, fontsize=e.fuente)
        # (con ejes compartidos el localizador es el mismo objeto: no envolverlo dos veces)
        if e.comun_x and fila > 0 and not isinstance(ax.yaxis.get_major_locator(), _SinExtremo):
            ax.yaxis.set_major_locator(_SinExtremo(ax.yaxis.get_major_locator(), "superior"))
        if e.comun_y and col > 0 and not isinstance(ax.xaxis.get_major_locator(), _SinExtremo):
            ax.xaxis.set_major_locator(_SinExtremo(ax.xaxis.get_major_locator(), "inferior"))
        if e.ver_ejes_cero:
            ax.axhline(0, color="#999", lw=0.6, zorder=0)
            ax.axvline(0, color="#999", lw=0.6, zorder=0)
        nombres = [s.nombre for s in series if s.panel == pnum]
        if e.ver_leyenda and len(nombres) == 1:
            if e.comun_x and filas > 1:  # paneles pegados: el nombre va adentro, arriba a la izquierda
                ax.text(0.03, 0.95, nombres[0], transform=ax.transAxes, va="top", fontsize=e.fuente * 0.8)
            else:
                ax.set_title(nombres[0], fontsize=e.fuente * 0.8)
        elif e.ver_leyenda and ax.get_legend_handles_labels()[0]:
            ax.legend(frameon=False, fontsize=e.fuente * 0.75)
        ejes.append(ax)
    with warnings.catch_warnings():  # con paneles muy chicos no entra todo: queda como está
        warnings.simplefilter("ignore")
        abajo = alto_tabla(tabla, e) / fig.get_figheight()  # franja reservada para la tabla
        fig.tight_layout(rect=(0, abajo, 1, 1))
    if tabla is not None:
        dibujar_tabla(fig, tabla, e, abajo)
    if e.comun_x:
        fig.subplots_adjust(hspace=0)
    if e.comun_y:
        fig.subplots_adjust(wspace=0)
    for a in anotaciones:  # después de acomodar los márgenes: no los cambian
        if a.vista == vista and a.panel in paneles:
            dibujar_anotacion(ejes[paneles.index(a.panel)], a)
    return ejes


def _rectangulo(h, b, color):
    """Rectángulo del (BH)máx: de (0, 0) a (H, B)."""
    from matplotlib.patches import Rectangle
    return Rectangle((h, 0), -h, b, fill=True, alpha=0.15, color=color, lw=0)


def tamano_figura(series: list[Serie], e: Estilo, tabla: TablaImagen | None = None) -> tuple[float, float]:
    """Tamaño en pulgadas de la imagen guardada: los paneles y, si hay, la tabla debajo."""
    filas, cols = grilla(len({s.panel for s in series}) or 1, e)
    return cols * e.ancho_cm / 2.54, filas * e.alto_cm / 2.54 + alto_tabla(tabla, e)


def guardar_figura(ruta, series, vista, e: Estilo, limites=None, anotaciones=(), tabla=None) -> Path:
    """Guarda el gráfico; `limites` = [(xlim, ylim) por panel] para guardar la zona con zoom;
    `tabla`: tabla de parámetros debajo (los paneles mantienen su tamaño)."""
    fig = Figure(figsize=tamano_figura(series, e, tabla))
    ejes = dibujar_paneles(fig, series, vista, e, anotaciones, tabla)
    for ax, lim in zip(ejes, limites or []):
        if lim:
            ax.set_xlim(lim[0])
            ax.set_ylim(lim[1])
    fig.savefig(ruta, dpi=e.ppp, facecolor="white")
    return Path(ruta)


# ------------------------------------------------- gráficos de cada indicador


GRIS = "#9a9a9a"


def _uno(fig: Figure, xl: str, yl: str):
    """Figura con un solo panel, títulos de los ejes y rectas H = 0 y M = 0."""
    fig.clear()
    ax = fig.add_subplot(111)
    ax.tick_params(direction="in", top=True, right=True)
    ax.set_xlabel(xl)
    ax.set_ylabel(yl)
    ax.axhline(0, color="#bbb", lw=0.6, zorder=0)
    ax.axvline(0, color="#bbb", lw=0.6, zorder=0)
    return ax


def _lazo(c: Curvas):
    """(H, M) del ciclo: rama descendente y ascendente seguidas."""
    s = slice(c.tramos.descendente.start, c.tramos.ascendente.stop)
    return c.H[s], c.M[s]


def dibujar_intersecciones(fig: Figure, c: Curvas, aj: Ajustes) -> None:
    """Ciclo con los puntos usados en cada ajuste local de Mr y Hci."""
    ax = _uno(fig, "$H$ (Oe)", f"$M$ ({c.unidad})")
    ax.plot(*_lazo(c), ".", ms=2, color=GRIS)
    for cual, color in (("descendente", "#1f77b4"), ("ascendente", "#d62728")):
        H, M = _rama(c, cual)
        for x, y, es_mr in ((H, M, True), (M, H, False)):
            cr = interseccion(x, y, aj.puntos_interseccion)
            if not len(cr.indices):
                continue
            ax.plot(H[cr.indices], M[cr.indices], "o", ms=5, mfc="none", color=color)
            if es_mr:
                ax.plot(0, cr.valor, "*", ms=12, color=color)
            else:
                ax.plot(cr.valor, 0, "*", ms=12, color=color)
    ax.set_title("Puntos de cada ajuste local (○) y valor en la intersección (★)", fontsize=10)


def dibujar_mr_hci(fig: Figure, c: Curvas, p: dict, aj: Ajustes) -> None:
    """Ciclo, puntos de cada ajuste local, valor en cada intersección, tangente en −Hci (rama descendente)
    y campos en M = ±Mr/2. Vista inicial: |H| ≤ 3·Hci."""
    ax = _uno(fig, "$H$ (Oe)", f"$M$ ({c.unidad})")
    ax.plot(*_lazo(c), color=GRIS, lw=0.8, zorder=1, gid="ciclo")
    cr = intersecciones(c, aj.puntos_interseccion)
    Hd, Md = _rama(c, "descendente")
    Ha, Ma = _rama(c, "ascendente")
    primero = True
    for (H, M), mr, hc, color, rama in (((Hd, Md), cr.mr_desc, cr.hc_desc, "#1f77b4", "rama descendente"),
                                        ((Ha, Ma), cr.mr_asc, cr.hc_asc, "#d62728", "rama ascendente")):
        for k in (mr, hc):
            if len(k.indices):
                ax.plot(H[k.indices], M[k.indices], "o", ms=5, mfc="none", color=color, zorder=3, gid=rama,
                        label="puntos de cada ajuste local" if primero else None)
                primero = False
        ax.plot(0, mr.valor, "*", ms=12, color=color, zorder=4, gid=rama)
        ax.plot(hc.valor, 0, "*", ms=12, color=color, zorder=4, gid=rama)
    hc, mr, pend = p["hci"], p["mr"], p["pendiente_hc"]
    if all(math.isfinite(v) for v in (hc, mr, pend)) and pend:
        x = np.linspace(-hc - mr / pend, -hc + mr / pend, 2)
        ax.plot(x, pend * (x + hc), color="#2ca02c", lw=1.3, label=r"tangente en $-H_{ci}$ (pendiente media)",
                gid="tangente en −Hci")
        for k, signo in ((cr.mitad_mas, 1), (cr.mitad_menos, -1)):
            ax.plot(k.valor, signo * mr / 2, "D", ms=6, color="#9467bd", zorder=4,
                    label=r"$M = \pm M_r/2$ (rama descendente)" if signo == 1 else None, gid="M = ±Mᵣ/2")
        h_max = float(np.abs(c.H).max())
        ax.set_xlim(-min(3 * hc, h_max), min(3 * hc, h_max))
    ax.plot([], [], "*", ms=10, color="k", label="valor en la intersección", gid="_")
    ax.legend(frameon=False, fontsize=9, loc="lower right")


def dibujar_bh_muestra(fig: Figure, c: Curvas) -> None:
    """Pastilla: B(H) con el campo interno y el rectángulo del (BH)máx."""
    ax = _uno(fig, r"$H_\mathrm{int}$ (Oe)", "$B$ (G)")
    if c.B is None:
        ax.text(0.5, 0.5, "Faltan el diámetro y el espesor de la pastilla.", ha="center",
                transform=ax.transAxes)
        return
    s = slice(c.tramos.descendente.start, c.tramos.ascendente.stop)
    ax.plot(c.H[s], c.B[s], color="#1f77b4", lw=1.2, gid="B(H)")
    pe = producto_energia(c)
    if pe and math.isfinite(pe[1]):
        r = _rectangulo(pe[2], pe[3], "#d62728")
        r.set_gid("(BH)ₘₐₓ")
        ax.add_patch(r)
        ax.plot(pe[2], pe[3], "o", color="#d62728", label=r"punto del $(BH)_\mathrm{máx}$", gid="(BH)ₘₐₓ")
        ax.legend(frameon=False, fontsize=9)


def dibujar_s_estrella(fig: Figure, c: Curvas, p: dict) -> None:
    """Rama descendente, la tangente en −Hci y la recta de (0, Mr) a (−Hci, 0)."""
    ax = _uno(fig, "$H$ (Oe)", f"$M$ ({c.unidad})")
    H, M = _rama(c, "descendente")
    ax.plot(H, M, color="#1f77b4", lw=1.2, label="rama descendente")
    hc, mr, pend = p["hci"], p["mr"], p["pendiente_hc"]
    x = np.linspace(-hc - mr / pend, -hc + mr / pend, 2)
    ax.plot(x, pend * (x + hc), color="#d62728", lw=1.5, label=r"tangente en $-H_{ci}$")
    ax.plot([0, -hc], [mr, 0], color="#2ca02c", lw=1.5, ls="--", label=r"recta $(0, M_r)$ – $(-H_{ci}, 0)$")
    # la tangente corta la recta M = Mr en H = −S*·Hci (por eso S* se lee en el gráfico)
    ax.axhline(mr, color="#bbb", lw=0.6, ls=":")
    ax.plot(-p["s_estrella"] * hc, mr, "ko", label=r"la tangente llega a $M_r$ en $H = -S^*H_{ci}$")
    ax.set_xlim(-3 * hc, 2 * hc)
    ax.set_ylim(-1.3 * mr, 1.6 * mr)
    ax.legend(frameon=False, fontsize=9)


def dibujar_sfd3(fig: Figure, c: Curvas, p: dict) -> None:
    """Rama descendente con los campos donde M = +Mr/2 y M = −Mr/2."""
    ax = _uno(fig, "$H$ (Oe)", f"$M$ ({c.unidad})")
    H, M = _rama(c, "descendente")
    ax.plot(H, M, color="#1f77b4", lw=1.2)
    mr = p["mr"]
    for signo in (1, -1):
        h = interseccion(M - signo * mr / 2, H, 2).valor
        ax.plot(h, signo * mr / 2, "o", color="#d62728")
        ax.axhline(signo * mr / 2, color="#d62728", lw=0.6, ls=":")
    ax.set_xlim(-3 * p["hci"], 2 * p["hci"])
    ax.set_ylim(-1.3 * mr, 1.6 * mr)
    ax.set_title(f"dH3 = {p['dh3']:.0f} Oe;  SFD3 = 1 − dH3/Hci = {p['sfd3']:.3f}", fontsize=10)


def dibujar_area(fig: Figure, c: Curvas, p: dict) -> None:
    """El ciclo con el área encerrada pintada por cuadrante."""
    ax = _uno(fig, "$H$ (Oe)", f"$M$ ({c.unidad})")
    Hg, Md, Ma = _en_grilla(c, 4001)
    for cond, color, lado in (((Hg >= 0), "#1f77b4", "área con H > 0"), ((Hg <= 0), "#ff7f0e", "área con H < 0")):
        ax.fill_between(Hg[cond], np.maximum(Md, 0)[cond], np.maximum(Ma, 0)[cond], color=color, alpha=0.35, gid=lado)
        ax.fill_between(Hg[cond], np.minimum(Md, 0)[cond], np.minimum(Ma, 0)[cond], color=color, alpha=0.2, gid=lado)
    ax.plot(*_lazo(c), color="k", lw=0.8, gid="ciclo")


def dibujar_irreversibilidad(fig: Figure, c: Curvas, p: dict, aj: Ajustes) -> None:
    """ΔM = M_desc − M_asc contra H con el umbral del criterio usado y H_irr− y H_irr+. Con el criterio
    del ruido, sombreada la zona donde se calcula el ruido."""
    ir = irreversibilidad(c, aj, p["m_max"])
    ax = _uno(fig, "$H$ (Oe)", r"$\Delta M = M_\mathrm{desc} - M_\mathrm{asc}$" + f" ({c.unidad})")
    ax.plot(ir.H, ir.dM, color="#1f77b4", lw=1, label=r"$\Delta M$", gid="ΔM")
    ax.axhline(0, color="#bbb", lw=0.6)
    if aj.criterio_irr == "ruido":
        umbral, (hp, hn) = ir.umbral_ruido, ir.ruido
        texto = f"umbral: {aj.k_irr:g} × ruido de " + r"$\Delta M$"
        h_tope = float(np.abs(ir.H).max())
        for signo in (1, -1):
            ax.axvspan(signo * ir.h_cerrado, signo * h_tope, color="#999999", alpha=0.2, lw=0,
                       gid="zona del cálculo del ruido",
                       label="zona del cálculo del ruido" if signo == 1 else None)
    else:
        umbral, (hp, hn) = ir.umbral_relativo, ir.relativo
        texto = f"umbral: {aj.umbral_irr:g} % de " + r"$M(H_\mathrm{máx})$"
    if math.isfinite(umbral):
        ax.axhline(umbral, color="#d62728", ls="--", lw=1, label=texto, gid="umbral")
    primero = True
    for h in (hn, hp):
        if math.isfinite(h):
            ax.axvline(h, color="k", lw=0.8, gid="Hᵢᵣᵣ⁻ y Hᵢᵣᵣ⁺", label=r"$H_\mathrm{irr}^-$ y $H_\mathrm{irr}^+$" if primero else None)
            primero = False
    ax.legend(frameon=False, fontsize=9, loc="upper right")


def dibujar_chi(fig: Figure, c: Curvas, aj: Ajustes) -> None:
    """Tramo inicial con la recta de los primeros puntos."""
    ax = _uno(fig, "$H$ (Oe)", f"$M$ ({c.unidad})")
    ax.plot(*_lazo(c), color=GRIS, lw=0.8, gid="ciclo")
    s = c.tramos.inicial
    H, M = c.H[s], c.M[s]
    ax.plot(H, M, ".", color="#1f77b4", ms=3, label="tramo inicial")
    ini = susceptibilidad_inicial(c, aj.puntos_chi)
    if ini:
        n = aj.puntos_chi
        b, a = np.polyfit(H[:n], M[:n], 1)
        x = np.array([H[0], H[min(len(H) - 1, 4 * n)]])
        ax.plot(x, a + b * x, color="#d62728", lw=1.5, label=f"recta por {n} puntos")
        ax.set_xlim(min(0, H[0]) - 50, H[min(len(H) - 1, 6 * n)])
        lo, hi = sorted((M[0], M[min(len(M) - 1, 6 * n)]))
        ax.set_ylim(lo - 0.2 * abs(hi - lo) - 1e-12, hi + 0.2 * abs(hi - lo) + 1e-12)
    ax.legend(frameon=False, fontsize=9)


def dibujar_derivada(fig: Figure, c: Curvas, aj: Ajustes) -> None:
    """dM/dH de las dos ramas, cruda y suavizada, con el pico y su ancho a media altura."""
    ax = _uno(fig, "$H$ (Oe)", f"$dM/dH$ ({c.unidad}/Oe)")
    for cual, color in (("descendente", "#1f77b4"), ("ascendente", "#d62728")):
        d = derivada(c, cual, aj.ventana_sg, aj.orden_sg)
        ax.plot(d.H, d.cruda, ".", ms=2, color=color, alpha=0.3)
        ax.plot(d.H, d.suave, color=color, lw=1.3, label=f"rama {cual}")
        ax.plot(d.pico, d.altura, "v", color=color)
        ax.plot([d.pico - d.fwhm / 2, d.pico + d.fwhm / 2], [d.altura / 2] * 2, color=color, lw=2)
    ax.legend(frameon=False, fontsize=9)


def dibujar_ley(fig: Figure, c: Curvas, aj: Ajustes) -> None:
    """Arriba: puntos de alto campo (H > 0 y H < 0 dado vuelta, con símbolos distintos) y los dos
    ajustes. Abajo, un panel por modelo: M medido − M del modelo, punto a punto."""
    fig.clear()
    hechos = []
    for modelo, color, f in (("A", "#d62728", _ley_a), ("B", "#2ca02c", _ley_b)):
        try:
            hechos.append((ley_aproximacion(c, aj.las_hmin, modelo), color, f))
        except (ValueError, RuntimeError):
            pass
    if not hechos:
        ax = _uno(fig, "$|H|$ (Oe)", f"$M$ ({c.unidad})")
        ax.text(0.5, 0.5, f"No se pudo ajustar con $|H| \\geq$ {aj.las_hmin:g} Oe.", ha="center", transform=ax.transAxes)
        return
    ejes = fig.subplots(1 + len(hechos), 1, sharex=True,
                        gridspec_kw={"height_ratios": (3,) + (1,) * len(hechos), "hspace": 0})
    for a in ejes:
        a.tick_params(direction="in", top=True, right=True)
    ax = ejes[0]
    r0 = hechos[0][0]
    pos, neg = r0.signo > 0, r0.signo < 0
    ax.plot(r0.H[pos], r0.M[pos], "o", ms=2.5, mfc="none", mew=0.6, color="#555555", zorder=0,
            label="datos con $H > 0$", gid="datos con H > 0")
    ax.plot(r0.H[neg], r0.M[neg], "x", ms=2.5, mew=0.6, color="#1f77b4", zorder=0,
            label="datos con $H < 0$ ($-H$, $-M$)", gid="datos con H < 0 (−H, −M)")
    for (r, color, f), ar in zip(hechos, ejes[1:]):
        o = np.argsort(r.H)
        nombre, formula = MODELOS_LEY[r.modelo]
        ax.plot(r.H[o], f(r.H[o], *r.valores.values()), color=color, lw=1.3, label=f"{nombre}: {formula}",
                gid=nombre)
        resto = r.M - f(r.H, *r.valores.values())
        ar.plot(r.H[r.signo > 0], resto[r.signo > 0], "o", ms=2, mfc="none", mew=0.5, color="#555555",
                gid="datos con H > 0")
        ar.plot(r.H[r.signo < 0], resto[r.signo < 0], "x", ms=2, mew=0.5, color="#1f77b4",
                gid="datos con H < 0 (−H, −M)")
        ar.axhline(0, color=color, lw=1, gid=nombre)
        ar.text(0.01, 0.94, nombre, transform=ar.transAxes, ha="left", va="top", fontsize=9, color=color,
                zorder=5, gid=nombre, bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.5))
    ax.set_ylabel(f"$M$ ({c.unidad})")
    ejes[1].set_ylabel(r"$M_\mathrm{medido} - M_\mathrm{modelo}$" + f" ({c.unidad})", fontsize=9)
    ejes[1].yaxis.set_label_coords(-0.09, 1 - 0.5 * len(hechos), transform=ejes[1].transAxes)
    ejes[-1].set_xlabel("$|H|$ (Oe)")
    ax.legend(frameon=False, fontsize=9, loc="lower right")


# --------------------------------------------------------------- exportar


def filas_parametros(nombres: list[str], ps: list[dict], unidades: list[str]) -> list[dict]:
    """Tabla de parámetros: una fila por muestra."""
    filas = []
    for nombre, p, u in zip(nombres, ps, unidades):
        fila = {"muestra": nombre, "unidad_M": u}
        for k, n, _ in PARAMETROS:
            v = p.get(k, math.nan)
            fila[f"{n} [{unidad_de(k, u)}]"] = "" if not math.isfinite(v) else f"{v:.6g}"
        filas.append(fila)
    return filas


def texto_curvas(c: Curvas) -> str:
    """Datos corregidos en columnas, separados por tabulación."""
    cab = ["H_aplicado_Oe", "H_Oe", f"M_{c.unidad}"] + (["B_G"] if c.B is not None else [])
    cols = [c.H_aplicado, c.H, c.M] + ([c.B] if c.B is not None else [])
    filas = ["\t".join(f"{v:.8g}" for v in fila) for fila in zip(*cols)]
    return "\t".join(cab) + "\n" + "\n".join(filas) + "\n"
