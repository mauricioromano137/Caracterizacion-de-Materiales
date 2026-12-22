"""Cálculo del analizador de ciclos VSM: funciones puras (reciben datos, devuelven datos nuevos).

Lee los archivos del VSM Lake Shore (software IDEAS), normaliza el momento (emu → emu/g o emu/cm³),
corrige lo que se pida y calcula los parámetros del ciclo de histéresis M(H). Unidades CGS: H en Oe,
momento en emu, M en emu/g (polvo) o emu/cm³ (pastilla), B en G.

Nombres que se usan en todo el archivo:
    H      campo aplicado (Oe).
    m      momento magnético medido (emu).
    M      magnetización: momento por gramo o por cm³.
    rama descendente: de +H_máx a −H_máx.  rama ascendente: de −H_máx a +H_máx.
    tramo inicial: de H ≈ 0 a +H_máx, antes del ciclo (curva virgen solo si la muestra estaba desmagnetizada).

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
from matplotlib.ticker import AutoLocator, Locator, MaxNLocator, MultipleLocator
from scipy.optimize import curve_fit
from scipy.signal import find_peaks, peak_prominences, peak_widths, savgol_filter

CUATRO_PI = 4 * math.pi


# ------------------------------------------------------------------ lectura


class Medicion(NamedTuple):
    """Un archivo del VSM, tal como viene."""
    ruta: str
    H: np.ndarray  # campo aplicado (Oe)
    m: np.ndarray  # momento (emu)
    vertices: tuple[int, ...]  # índices donde cambia el sentido del campo (del Setup)
    secciones: dict  # {"Units": {...}, "Setup": {...}, "Results": {...}}: texto, como en el archivo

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
    return Medicion(str(ruta), H, m, vertices, secciones)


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
    return Medicion(str(ruta), datos[:, 0], datos[:, 1], (), {"Cabecera": cabecera})


def leer(ruta: str | Path) -> Medicion:
    """.dat (archivo madre) o, si no, el .txt."""
    return leer_dat(ruta) if str(ruta).lower().endswith(".dat") else leer_txt(ruta)


class Tramos(NamedTuple):
    """Índices de cada parte de la medición."""
    inicial: slice  # de H ≈ 0 a +H_máx (puede estar vacío)
    descendente: slice  # de +H_máx a −H_máx
    ascendente: slice  # de −H_máx a +H_máx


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


class Ajustes(NamedTuple):
    """Parámetros de los cálculos (iguales para todas las muestras de una pestaña)."""
    puntos_interseccion: int = 6  # puntos de cada ajuste local en las intersecciones con los ejes
    criterio_irr: str = "alto"  # criterio de H_irr: una clave de CRITERIOS_IRR
    tol_irr_alto: float = 0.5  # % de M(H_máx): cuánto puede apartarse ΔM de su valor en campo alto (criterio "alto")
    ventana_irr_alto: float = 200.0  # Oe: ancho de la zona de campo alto donde se toma ese valor (criterio "alto")
    tol_irr_pendiente: float = 1.0  # % del máximo de |dM/dH|: diferencia de pendientes admitida (criterio "pendientes")
    corregir_deriva: bool = False  # restar una deriva lineal en el tiempo (cambia M: apagado por defecto)
    ventana_sg: int = 11  # puntos del suavizado Savitzky–Golay de la derivada (0 = sin suavizar)
    orden_sg: int = 2  # grado del polinomio del suavizado
    extremos_dmdh: float = 95.0  # % de H_máx: más allá no se deriva (el campo da la vuelta)
    prominencia_picos: float = 20.0  # % del pico mayor: prominencia mínima para contar un pico de dM/dH
    ajuste_pico: str = "ninguno"  # función ajustada al pico de dM/dH: una clave de FUNCIONES_PICO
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
    H: np.ndarray  # campo aplicado (Oe)
    M: np.ndarray  # en `unidad`
    unidad: str  # "emu/g", "emu/cm³" o "emu"
    tramos: Tramos
    modo: str
    deriva: float | None = None  # M al final del ciclo − M al principio (en +H_máx) que se restó, si se corrigió
    chi_alto: float | None = None  # pendiente restada (unidad/Oe), si se corrigió
    ms_alto: float | None = None
    N: float | None = None  # factor desmagnetizante (pastilla)
    B: np.ndarray | None = None  # G (pastilla)
    volumen: float | None = None  # cm³
    densidad: float | None = None  # g/cm³ (masa / volumen medidos)
    avisos: tuple[str, ...] = ()


PUNTOS_DERIVA = 5  # puntos promediados en cada punta del ciclo para medir la deriva


def deriva_temporal(M: np.ndarray, tr: Tramos, n: int = PUNTOS_DERIVA) -> float:
    """Diferencia entre el final y el principio del ciclo, los dos en +H_máx: promedio de los últimos `n`
    puntos de la rama ascendente menos el de los primeros `n` de la descendente. Si M no cambiara con el
    tiempo, sería ≈ 0."""
    a, c = tr.descendente.start, tr.ascendente.stop - 1
    return float(np.mean(M[c - n + 1:c + 1]) - np.mean(M[a:a + n]))


def corregir_deriva(M: np.ndarray, tr: Tramos) -> tuple[np.ndarray, float]:
    """Resta una deriva que crece en línea recta con el tiempo, tomando el orden de los puntos como
    medida del tiempo (barrido a velocidad constante): M_k → M_k − δ·(k − a)/(c − a), con δ =
    `deriva_temporal`, a = primer punto de la rama descendente y c = último de la ascendente. Así el
    final del ciclo coincide con el principio. El tramo inicial (antes de a) recibe la misma recta."""
    a, c = tr.descendente.start, tr.ascendente.stop - 1
    delta = deriva_temporal(M, tr)
    k = np.arange(len(M))
    return M - delta * (k - a) / (c - a), delta


def preparar(med: Medicion, mu: Muestra, aj: Ajustes = Ajustes()) -> Curvas:
    """Normaliza el momento y aplica las correcciones pedidas, en este orden:

    1. Polvo: M = m / masa (emu/g). Pastilla: M = m / V (emu/cm³). Sin masa o sin medidas: emu.
    2. Si se pide: se resta la deriva en el tiempo (`corregir_deriva`).
    3. Si se pide: se resta la pendiente de alto campo, M → M − χ_alto · H.
    4. Pastilla: B = H + 4π M, con H el campo aplicado, y N del cilindro.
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
            avisos.append("Faltan diámetro y espesor: M queda en emu/g.")
    else:
        M, unidad = m, "emu"
        avisos.append("Sin masa: M queda en emu.")
    tr = tramos(med)
    delta = None
    if aj.corregir_deriva:
        M, delta = corregir_deriva(M, tr)
    chi = ms = None
    if aj.corregir_pendiente:
        try:
            ms, chi = recta_alto_campo(H, M, aj.h_corte)
            M = M - chi * H
        except ValueError as e:
            avisos.append(f"No se corrigió la pendiente: {e}")
    if volumen is not None:
        N = factor_desmagnetizante(mu.diametro_mm, mu.espesor_mm, mu.direccion)
        B = H + CUATRO_PI * M
    return Curvas(H, M, unidad, tr, mu.modo, delta, chi, ms, N, B, volumen, densidad,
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
    dos puntos vecinos. Se usa para M_r (x = H, y = M), H_ci (x = M, y = H), Hc (x = B, y = H) y los
    campos en ±M_r/2.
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
    """Las intersecciones del ciclo con los ejes y en ±M_r/2, cada una con su ajuste local (ver `interseccion`)."""
    mr_desc: Interseccion  # M en H = 0, rama descendente
    mr_asc: Interseccion
    hc_desc: Interseccion  # H en M = 0, rama descendente (la pendiente es dH/dM)
    hc_asc: Interseccion
    mitad_mas: Interseccion  # H en M = +M_r/2, rama descendente
    mitad_menos: Interseccion  # H en M = −M_r/2, rama descendente


def intersecciones(c: Curvas, n: int) -> Intersecciones:
    """Ajustes locales de `n` puntos en H = 0 y M = 0 de cada rama, y en M = ±M_r/2 de la descendente,
    con M_r = (M_r,desc − M_r,asc)/2."""
    Hd, Md = _rama(c, "descendente")
    Ha, Ma = _rama(c, "ascendente")
    mr_d, mr_a = interseccion(Hd, Md, n), interseccion(Ha, Ma, n)
    mr = (mr_d.valor - mr_a.valor) / 2
    return Intersecciones(mr_d, mr_a, interseccion(Md, Hd, n), interseccion(Ma, Ha, n),
                  interseccion(Md - mr / 2, Hd, n), interseccion(Md + mr / 2, Hd, n))


def m_hmax(c: Curvas) -> tuple[float, float, float]:
    """(M(H_máx), H_máx, Hmín): promedio de |M| en el punto de campo más alto y en el más bajo."""
    s = slice(c.tramos.descendente.start, c.tramos.ascendente.stop)
    H, M = c.H[s], c.M[s]
    i, j = int(np.argmax(H)), int(np.argmin(H))
    return (M[i] - M[j]) / 2, float(H[i]), float(H[j])


CRITERIOS_IRR = {"alto": "ΔM constante respecto de su valor en campo alto",
                 "pendientes": "Pendientes de las dos ramas iguales"}
ZONA_APERTURA = (0.90, 0.98)  # fracción del campo máximo de la grilla donde se mide la apertura del ciclo


def campo_apartamiento(H: np.ndarray, y: np.ndarray, referencia: tuple[float, float], tolerancia: float,
                       h_min: float = 0.0) -> tuple[float, float]:
    """(H+, H−): el |H| más alto, en cada sentido, donde |y − referencia de ese lado| supera
    `tolerancia`. Desde ahí hasta el campo máximo, y se mantiene dentro de la tolerancia. Si esa zona
    no llega hasta `h_min` (contado desde el campo máximo), no está definido (nan)."""
    tope = float(np.abs(H).max())
    resultado = []
    for signo, ref in zip((1, -1), referencia):
        lado = signo * H > 0
        fuera = lado & (np.abs(y - ref) > tolerancia)
        if not fuera.any() or not math.isfinite(ref):
            resultado.append(math.nan)
            continue
        h = float(np.abs(H[fuera]).max())
        resultado.append(signo * h if tope - h >= h_min else math.nan)
    return resultado[0], resultado[1]


class Irreversibilidad(NamedTuple):
    """ΔM entre ramas, la apertura del ciclo en cada punta y H_irr con cada criterio."""
    H: np.ndarray  # grilla común de campo (Oe)
    dM: np.ndarray  # M_desc − M_asc en esa grilla
    apertura: tuple[float, float]  # ΔM medio cerca de +H_máx y de −H_máx (ZONA_APERTURA)
    referencia: tuple[float, float]  # mediana de ΔM en la zona de campo alto de cada lado (criterio "alto")
    tolerancia_alto: float  # tol_irr_alto % de M(H_máx)
    H_der: np.ndarray  # grilla de las pendientes (sin las puntas, ver `derivada`)
    d_pendiente: np.ndarray  # dM/dH_desc − dM/dH_asc, suavizadas, en esa grilla
    tolerancia_pendiente: float  # tol_irr_pendiente % del máximo de |dM/dH|
    campos: dict  # criterio → (H_irr+, H_irr−)

    def h_irr(self, criterio: str) -> float:
        """(H_irr+ − H_irr−)/2 con el criterio elegido."""
        hp, hn = self.campos[criterio]
        return (hp - hn) / 2


def irreversibilidad(c: Curvas, aj: Ajustes, m_max: float) -> Irreversibilidad:
    """Las dos ramas se interpolan en una grilla común (`_en_grilla`) y se resta ΔM = M_desc − M_asc.

    Criterios para H_irr± (el |H| más alto, en cada sentido, donde las ramas todavía se separan):
    - "alto": ΔM se aparta más de tol_irr_alto % de M(H_máx) de su valor en campo alto (mediana de ΔM
      en los últimos ventana_irr_alto Oe de ese lado). Si ΔM no se mantiene constante al menos en esa ventana, no está definido.
    - "pendientes": las pendientes de las dos ramas (dM/dH suavizadas, `derivada`, interpoladas en una
      grilla común) difieren en más de tol_irr_pendiente % del máximo de |dM/dH|. Tampoco depende de
      que ΔM llegue a 0.
    Apertura: ΔM medio en ZONA_APERTURA del campo máximo, de cada lado. Un ciclo del material es
    simétrico ante (H, M) → (−H, −M), con la misma apertura de los dos lados.
    """
    Hg, Md, Ma = _en_grilla(c)
    dM = Md - Ma
    tope = float(Hg.max())
    apertura = tuple(float(np.mean(dM[(s * Hg >= ZONA_APERTURA[0] * tope) & (s * Hg <= ZONA_APERTURA[1] * tope)]))
                     for s in (1, -1))
    referencia = tuple(float(np.median(dM[s * Hg >= tope - aj.ventana_irr_alto])) if (s * Hg >= tope - aj.ventana_irr_alto).sum()
                       else math.nan for s in (1, -1))
    tol_alto = aj.tol_irr_alto / 100 * abs(m_max)
    dd, da = derivada(c, "descendente", aj), derivada(c, "ascendente", aj)
    t_der = min(dd.H.max(), da.H.max(), -dd.H.min(), -da.H.min())
    Hp = np.linspace(-t_der, t_der, 4001)
    dP = np.interp(Hp, dd.H, dd.suave) - np.interp(Hp, da.H, da.suave)
    tol_p = aj.tol_irr_pendiente / 100 * max(np.abs(dd.suave).max(), np.abs(da.suave).max())
    campos = {
        "alto": campo_apartamiento(Hg, dM, referencia, tol_alto, aj.ventana_irr_alto),
        "pendientes": campo_apartamiento(Hp, dP, (0.0, 0.0), tol_p),
    }
    return Irreversibilidad(Hg, dM, apertura, referencia, tol_alto, Hp, dP,
                            tol_p, campos)


# Ajuste que fija el límite (la tolerancia) de cada criterio de H_irr.
LIMITE_IRR = {"alto": "tol_irr_alto", "pendientes": "tol_irr_pendiente"}


def h_irr_con_limite(c: Curvas, aj: Ajustes, m_max: float, factor: float) -> float:
    """H_irr con el criterio elegido y su límite (LIMITE_IRR) multiplicado por `factor`: muestra cuánto
    depende H_irr del límite elegido (por ejemplo, con factor 0,5 y 2)."""
    clave = LIMITE_IRR[aj.criterio_irr]
    otro = aj._replace(**{clave: getattr(aj, clave) * factor})
    return irreversibilidad(c, otro, m_max).h_irr(aj.criterio_irr)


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
    H₀ (el primer punto), para compararlos con M_r. None si no hay tramo inicial.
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
    segunda: np.ndarray  # d²M/dH²: derivada (diferencias centradas) de la suavizada
    pico: float  # H del máximo de la suavizada
    altura: float
    fwhm: float  # ancho a media altura, medido desde dM/dH = 0 (Oe); nan en dB/dH
    bordes: tuple[float, float]  # H de los dos bordes de ese ancho
    base: float  # base del pico (ver `derivada`)
    fwhm_base: float  # ancho a la mitad entre la base y el pico (Oe)
    bordes_base: tuple[float, float]
    picos: tuple[float, ...]  # H de los máximos con prominencia ≥ la mínima de los ajustes


def _ancho_medio(x: np.ndarray, y: np.ndarray, i: int) -> tuple[float, float]:
    """Bordes del ancho a media altura alrededor del máximo y[i] (medido desde y = 0): desde el máximo
    se avanza a cada lado hasta el primer punto con y ≤ y[i]/2 y se interpola linealmente."""
    mitad = y[i] / 2
    izq = i
    while izq > 0 and y[izq] > mitad:
        izq -= 1
    der = i
    while der < len(y) - 1 and y[der] > mitad:
        der += 1
    xi = np.interp(mitad, [y[izq], y[izq + 1]], [x[izq], x[izq + 1]]) if y[izq] <= mitad else x[izq]
    xd = np.interp(mitad, [y[der], y[der - 1]], [x[der], x[der - 1]]) if y[der] <= mitad else x[der]
    return float(xi), float(xd)


def _ancho_desde_base(x: np.ndarray, y: np.ndarray, i: int) -> tuple[float, tuple[float, float]]:
    """Base del pico y[i] y bordes del ancho a la mitad entre la base y el pico.

    Base (prominencia, `scipy.signal.peak_prominences`): desde el pico se recorre la curva hacia cada
    lado hasta un punto más alto que el pico o hasta el borde; en cada lado se toma el mínimo de lo
    recorrido; la base es el mayor de los dos. El ancho se mide a la altura base + (pico − base)/2
    (`scipy.signal.peak_widths`, interpolando linealmente)."""
    prom, izq, der = peak_prominences(y, [i])
    _, _, xi, xd = peak_widths(y, [i], rel_height=0.5, prominence_data=(prom, izq, der))
    k = np.arange(len(x))
    return float(y[i] - prom[0]), (float(np.interp(xi[0], k, x)), float(np.interp(xd[0], k, x)))


def derivada(c: Curvas, cual: str, aj: Ajustes, magnitud: str = "M") -> Derivada:
    """dM/dH de la rama (con `magnitud` = "B", dB/dH, solo pastilla): diferencias centradas (np.gradient)
    sobre los datos y sobre H y M suavizados.

    Suavizado Savitzky–Golay: en cada punto ajusta un polinomio de grado `aj.orden_sg` a los
    `aj.ventana_sg` puntos centrados ahí y toma su valor. Se aplica igual a H y a M: el paso de H varía
    de un punto a otro y, si solo se suaviza M, esa variación pasa a la derivada como ruido. Ventana 0 =
    sin suavizar. La rama se ordena
    de menor a mayor H. En los extremos el campo da la vuelta y casi no cambia entre puntos: ahí dM/dH
    se dispara sin significado. Por eso se quitan los puntos con |H| > `aj.extremos_dmdh` % de H_máx y
    los que están a menos de un cuarto del paso típico del anterior. El pico y sus anchos (desde 0 y
    desde la base) se buscan en la suavizada; también los demás picos, con prominencia (altura sobre
    su base) ≥ `aj.prominencia_picos` % del mayor. dB/dH = 1 + 4π dM/dH se apoya en 1: ese % se toma de
    la altura del pico sobre su base (en dM/dH, desde 0) y no se calcula el ancho desde 0 (nan). d²M/dH²: diferencias centradas de la
    suavizada respecto de H suavizado.
    """
    ventana, orden = aj.ventana_sg, aj.orden_sg
    if magnitud == "B":
        if c.B is None:
            raise ValueError("faltan el diámetro y el espesor de la pastilla")
        s_ = getattr(c.tramos, cual)
        H, M = c.H[s_], c.B[s_]
    else:
        H, M = _rama(c, cual)
    o = np.argsort(H)
    H, M = H[o], M[o]
    usar = np.abs(H) <= aj.extremos_dmdh / 100 * np.abs(H).max()
    H, M = H[usar], M[usar]
    paso = np.median(np.diff(H))
    separados = np.r_[True, np.diff(H) > 0.25 * paso]
    H, M = H[separados], M[separados]
    cruda = np.gradient(M, H)
    if ventana and ventana > orden + 1:
        v = ventana + (ventana + 1) % 2  # impar
        H_suave = savgol_filter(H, v, orden)
        suave = np.gradient(savgol_filter(M, v, orden), H_suave)
    else:
        H_suave, suave = H, cruda
    i = int(np.argmax(suave))
    base, bordes_base = _ancho_desde_base(H, suave, i)
    es_b = magnitud == "B"
    bordes = (math.nan, math.nan) if es_b else _ancho_medio(H, suave, i)
    altura_ref = suave[i] - base if es_b else suave[i]
    todos, _ = find_peaks(suave, prominence=aj.prominencia_picos / 100 * altura_ref)
    return Derivada(H, cruda, suave, np.gradient(suave, H_suave), float(H[i]), float(suave[i]),
                    bordes[1] - bordes[0], bordes, base, bordes_base[1] - bordes_base[0], bordes_base,
                    tuple(float(H[k]) for k in todos))


# ------------------------------------------------- ajuste del pico de dM/dH
# Todas con: A = altura del pico sobre el fondo, x0 = centro (H del máximo), w = ancho a media altura (Oe),
# c = fondo constante. Se ajustan a la dM/dH de los datos (sin suavizar) de cada rama.

def _gauss(x, a, x0, w, c):
    """Gaussiana: A·exp(−4 ln2 (x − x0)²/w²) + c."""
    return a * np.exp(-4 * np.log(2) * (x - x0) ** 2 / w ** 2) + c


def _lorentz(x, a, x0, w, c):
    """Lorentziana: A / (1 + 4 (x − x0)²/w²) + c."""
    return a / (1 + 4 * (x - x0) ** 2 / w ** 2) + c


def _pseudo_voigt(x, a, x0, w, eta, c):
    """Pseudo-Voigt: η·Lorentziana + (1 − η)·Gaussiana, con la misma A, x0 y w (0 ≤ η ≤ 1)."""
    return eta * _lorentz(x, a, x0, w, 0) + (1 - eta) * _gauss(x, a, x0, w, 0) + c


def _log_normal(x, a, mu, sigma, c):
    """Log-normal (en |H|, del lado del pico): A·exp(−(ln x − μ)²/(2σ²)) + c, con x > 0."""
    return a * np.exp(-(np.log(x) - mu) ** 2 / (2 * sigma ** 2)) + c


FUNCIONES_PICO = {"ninguno": "Ninguno", "gauss": "Gaussiana", "lorentz": "Lorentziana",
                  "pvoigt": "Pseudo-Voigt", "lognormal": "Log-normal"}


class AjustePico(NamedTuple):
    """Ajuste de una función al pico de dM/dH (o dB/dH) de una rama."""
    funcion: str
    valores: dict  # centro (Oe), ancho (Oe, a media altura), altura, fondo y, según la función, eta o sigma
    errores: dict  # error estándar de cada uno (de la covarianza del ajuste); nan si no se puede
    H: np.ndarray  # puntos usados
    datos: np.ndarray  # dM/dH de los datos (sin suavizar) en esos puntos
    modelo: np.ndarray  # la función ajustada en esos puntos
    rms: float  # raíz del promedio de (dM/dH medida − modelo)²


def ajuste_pico(d: Derivada, funcion: str) -> AjustePico:
    """Ajusta `funcion` (clave de FUNCIONES_PICO) a la dM/dH de los datos (sin suavizar) de la rama, por mínimos cuadrados no
    lineales (`curve_fit`). Valores iniciales: el pico, su ancho desde 0 (en dB/dH, desde la base)
    y la base de la suavizada.

    Log-normal: solo está definida de un lado de H = 0; se ajusta en x = |H| con los puntos del lado del
    pico (rama descendente: H < 0). Su centro es el máximo, x = e^μ, y su ancho a media altura
    e^μ (e^(σ√(2 ln 2)) − e^(−σ√(2 ln 2)))."""
    H, y = d.H, d.cruda
    ok = np.isfinite(y)
    H, y = H[ok], y[ok]
    a0, x0, w0, c0 = d.altura - d.base, d.pico, max(d.fwhm if math.isfinite(d.fwhm) else d.fwhm_base, 1.0), d.base
    if funcion == "lognormal":
        signo = 1.0 if d.pico > 0 else -1.0
        lado = signo * H > 0
        H, y = H[lado], y[lado]
        x = signo * H
        r = math.sqrt(2 * math.log(2))
        p0 = [a0, math.log(abs(x0)), max(math.asinh(w0 / (2 * abs(x0))) / r, 0.05), c0]
        par, cov = curve_fit(_log_normal, x, y, p0=p0, bounds=([0, -np.inf, 1e-3, -np.inf], np.inf),
                             maxfev=20000)
        err = np.sqrt(np.diag(cov)) if np.all(np.isfinite(cov)) else np.full(len(par), math.nan)
        a, mu, sg, c = par
        centro = signo * math.exp(mu)
        ancho = math.exp(mu) * (math.exp(sg * r) - math.exp(-sg * r))
        valores = {"centro": centro, "ancho": ancho, "altura": a, "fondo": c, "mu": mu, "sigma": sg}
        errores = {"centro": math.exp(mu) * err[1], "ancho": math.nan, "altura": err[0], "fondo": err[3],
                   "mu": err[1], "sigma": err[2]}
        modelo = _log_normal(x, *par)
    else:
        f = {"gauss": _gauss, "lorentz": _lorentz, "pvoigt": _pseudo_voigt}[funcion]
        p0 = [a0, x0, w0, c0] if funcion != "pvoigt" else [a0, x0, w0, 0.5, c0]
        inf = [0, -np.inf, 1.0, -np.inf] if funcion != "pvoigt" else [0, -np.inf, 1.0, 0, -np.inf]
        sup = [np.inf] * 4 if funcion != "pvoigt" else [np.inf, np.inf, np.inf, 1, np.inf]
        par, cov = curve_fit(f, H, y, p0=p0, bounds=(inf, sup), maxfev=20000)
        err = np.sqrt(np.diag(cov)) if np.all(np.isfinite(cov)) else np.full(len(par), math.nan)
        nombres = ["altura", "centro", "ancho", "fondo"] if funcion != "pvoigt" else \
            ["altura", "centro", "ancho", "eta", "fondo"]
        valores = dict(zip(nombres, map(float, par)))
        errores = dict(zip(nombres, map(float, err)))
        modelo = f(H, *par)
    return AjustePico(funcion, valores, errores, H, y, modelo, float(np.sqrt(np.mean((y - modelo) ** 2))))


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
    """Pastilla: (Hc, (BH)máx, H y B del punto).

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
    cr = intersecciones(c, n)
    mr_d, mr_a, hc_d, hc_a = cr.mr_desc, cr.mr_asc, cr.hc_desc, cr.hc_asc
    p["mr"] = (mr_d.valor - mr_a.valor) / 2
    p["mr_corrimiento"] = (mr_d.valor + mr_a.valor) / 2
    p["hci"] = (abs(hc_d.valor) + abs(hc_a.valor)) / 2
    p["hc_corrimiento"] = (hc_d.valor + hc_a.valor) / 2
    p["mr_mmax"] = p["mr"] / p["m_max"]
    p["h_irr"] = irreversibilidad(c, aj, p["m_max"]).h_irr(aj.criterio_irr)
    p["h_irr_mitad"] = h_irr_con_limite(c, aj, p["m_max"], 0.5)  # tolerancia a la mitad
    p["h_irr_doble"] = h_irr_con_limite(c, aj, p["m_max"], 2.0)  # tolerancia al doble
    # pendiente dM/dH en H_ci: la recta local es H = a + b·M, así que dM/dH = 1/b
    pend = (abs(1 / hc_d.pendiente) + abs(1 / hc_a.pendiente)) / 2
    p["pendiente_hc"] = pend
    p["s_estrella"] = 1 - p["mr"] / (p["hci"] * pend)
    p["dh3"] = cr.mitad_mas.valor - cr.mitad_menos.valor
    p["sfd3"] = 1 - p["dh3"] / p["hci"]
    p.update(areas(c))
    ini = susceptibilidad_inicial(c, aj.puntos_chi)
    p["chi_i"], p["m0"], p["h0"] = ini[:3] if ini else (math.nan,) * 3
    p["m0_mr"] = p["m0"] / p["mr"] if ini else math.nan
    d = derivada(c, "descendente", aj)
    p["pico_dmdh"], p["fwhm_dmdh"], p["fwhm_base_dmdh"] = d.pico, d.fwhm, d.fwhm_base
    p["dh_hci"], p["dh_base_hci"] = d.fwhm / p["hci"], d.fwhm_base / p["hci"]
    p["n_picos"] = float(len(d.picos))
    p["N"] = c.N if c.N is not None else math.nan
    p["densidad"] = c.densidad if c.densidad is not None else math.nan
    pe = producto_energia(c)
    p["hc_b"], p["bhmax"] = (pe[0], pe[1] * 1e-6) if pe else (math.nan, math.nan)
    return p


# Clave, nombre en la ventana (en palabras), unidad ("M" = la de la magnetización; "M·Oe", "M/Oe": derivadas de esa).
PARAMETROS = (
    ("m_max", "M a campo máximo", "M"),
    ("h_max", "Campo máximo", "Oe"),
    ("mr", "Remanencia", "M"),
    ("hci", "Coercitividad intrínseca (M = 0)", "Oe"),
    ("mr_mmax", "Remanencia / M a campo máximo", ""),
    ("h_irr", "Campo de irreversibilidad", "Oe"),
    ("pendiente_hc", "Pendiente dM/dH en la coercitividad intrínseca", "M/Oe"),
    ("s_estrella", "Cuadratura de la coercitividad, S*", ""),
    ("dh3", "Ancho entre M = +Mᵣ/2 y −Mᵣ/2, ΔH₃", "Oe"),
    ("sfd3", "SFD3", ""),
    ("pico_dmdh", "Pico de dM/dH (rama descendente)", "Oe"),
    ("fwhm_dmdh", "Ancho a media altura del pico de dM/dH, desde 0", "Oe"),
    ("dh_hci", "Ancho del pico desde 0 / coercitividad intrínseca", ""),
    ("fwhm_base_dmdh", "Ancho a media altura del pico de dM/dH, desde la base", "Oe"),
    ("dh_base_hci", "Ancho del pico desde la base / coercitividad intrínseca", ""),
    ("n_picos", "Picos en dM/dH (prominencia ≥ la mínima)", ""),
    ("area", "Área del ciclo", "M·Oe"),
    ("chi_i", "Susceptibilidad inicial, χᵢ", "M/Oe"),
    ("m0", "M en el primer punto, M₀", "M"),
    ("h0", "Campo en el primer punto, H₀", "Oe"),
    ("m0_mr", "M₀ / remanencia", ""),
    ("hc_corrimiento", "Corrimiento horizontal del ciclo", "Oe"),
    ("mr_corrimiento", "Corrimiento vertical del ciclo", "M"),
    ("N", "Factor desmagnetizante, N", ""),
    ("densidad", "Densidad de la pastilla (masa / volumen)", "g/cm³"),
    ("hc_b", "Coercitividad (B = 0)", "Oe"),
    ("bhmax", "Producto de energía máximo", "MGOe"),
)
# Nombre en los archivos .csv, con el símbolo en texto simple. Los que faltan: igual que en la ventana.
NOMBRES_ARCHIVO = {
    "m_max": "M a campo máximo, M(H_máx)",
    "h_max": "Campo máximo, H_máx",
    "mr": "Remanencia, M_r",
    "hci": "Coercitividad intrínseca (M = 0), H_ci",
    "mr_mmax": "M_r / M(H_máx)",
    "h_irr": "Campo de irreversibilidad, H_irr",
    "pendiente_hc": "Pendiente dM/dH en H_ci",
    "dh3": "Ancho entre M = +M_r/2 y −M_r/2, dH3",
    "sfd3": "SFD3 = 1 − dH3/H_ci",
    "dh_hci": "Ancho del pico desde 0 / H_ci",
    "dh_base_hci": "Ancho del pico desde la base / H_ci",
    "chi_i": "Susceptibilidad inicial, chi_i",
    "m0": "M en el primer punto, M_0",
    "h0": "Campo en el primer punto, H_0",
    "m0_mr": "M_0 / M_r",
    "hc_b": "Coercitividad (B = 0), H_c",
    "bhmax": "Producto de energía máximo, (BH)_máx",
}
# Nombres de versiones anteriores → clave, para abrir análisis guardados con ellos.
NOMBRES_ANTERIORES = {
    "M a campo máximo, M(Hmáx)": "m_max",
    "Campo máximo, Hmáx": "h_max",
    "Remanencia, Mr": "mr",
    "Coercitividad intrínseca, Hci (M = 0)": "hci",
    "Mr / M(Hmáx)": "mr_mmax",
    "Campo de irreversibilidad, H_irr": "h_irr",
    "Pendiente dM/dH en Hci": "pendiente_hc",
    "Qué tan abrupta es la inversión en Hc, S*": "s_estrella",
    "Campo para invertir de +Mr/2 a −Mr/2, dH3": "dh3",
    "1 − dH3/Hci, SFD3": "sfd3",
    "Ancho del pico desde 0 / Hci": "dh_hci",
    "Ancho del pico desde la base / Hci": "dh_base_hci",
    "Área del ciclo (pérdida por histéresis)": "area",
    "M₀ / Mr": "m0_mr",
    "Coercitividad Hc (B = 0)": "hc_b",
    "Producto de energía, (BH)máx": "bhmax",
}
SOLO_PASTILLA = {"N", "densidad", "hc_b", "bhmax"}
# Símbolo compacto de cada parámetro para la tabla de la imagen (notación matemática de matplotlib).
SIMBOLOS_PARAMETRO = {
    "m_max": r"$M(H_\mathrm{máx})$", "h_max": r"$H_\mathrm{máx}$",
    "mr": r"$M_r$", "hci": r"$H_{ci}$",
    "mr_mmax": r"$M_r/M(H_\mathrm{máx})$", "h_irr": r"$H_\mathrm{irr}$", "pendiente_hc": r"$(dM/dH)_{H_{ci}}$",
    "s_estrella": r"$S^*$", "dh3": r"$\Delta H_3$", "sfd3": "SFD3", "pico_dmdh": r"$H$ del pico de $dM/dH$",
    "fwhm_dmdh": r"FWHM de $dM/dH$ (desde 0)", "dh_hci": r"FWHM$/H_{ci}$ (desde 0)",
    "fwhm_base_dmdh": r"FWHM de $dM/dH$ (desde la base)", "dh_base_hci": r"FWHM$/H_{ci}$ (desde la base)", "n_picos": r"Picos de $dM/dH$",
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


# ------------------------------------------------------------- metadatos


def texto_metadatos(med: Medicion) -> str:
    """Los datos del archivo medido que no son la curva (unidades, configuración de la medición y
    resultados del equipo), como texto: una sección por bloque y una línea «clave = valor». Las listas
    largas (más de 20 valores) se resumen; están completas en el archivo original."""
    partes = [f"Archivo: {Path(med.ruta).name}", f"Ruta al cargarlo: {med.ruta}", f"Puntos: {len(med.H)}"]
    for seccion, datos in med.secciones.items():
        if not datos:
            continue
        partes += ["", f"[{seccion}]"]
        for k, v in datos.items():
            if isinstance(v, list):
                v = ", ".join(map(str, v)) if len(v) <= 20 else f"lista de {len(v)} valores"
            partes.append(f"{k} = {v}")
    return "\n".join(partes) + "\n"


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
    x_min: float | None = None  # rango de los ejes; None = automático
    x_max: float | None = None
    y_min: float | None = None
    y_max: float | None = None
    largo_tick: float = 5.0
    ancho_borde: float = 1.0
    ver_leyenda: bool = True
    ver_nombre: bool = False  # pestañas de indicadores: nombre de la muestra arriba del gráfico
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
    # dM/dH (Derivadas y pestaña dM/dH): la de los datos y la suavizada, cada una con su estilo.
    # Color vacío = color de la muestra (en las pestañas dM/dH y dB/dH: gris los datos, azul la suavizada).
    dat_ver: bool = True
    dat_color: str = ""
    dat_linea: str = "continua"
    dat_ancho: float = 0.8
    dat_simbolo: str = "ninguno"
    dat_tam: float = 2.0
    sua_ver: bool = True
    sua_color: str = ""
    sua_linea: str = "discontinua"
    sua_ancho: float = 1.4
    sua_simbolo: str = "ninguno"
    sua_tam: float = 2.0


SIMBOLOS = {"ninguno": "", "círculo": "o", "cuadrado": "s", "triángulo": "^", "rombo": "D"}
TIPOS_LINEA = {"continua": "-", "discontinua": "--", "punteada": ":", "punto y raya": "-.", "sin línea": ""}
RAMAS = {"inicial": "ini", "descendente": "desc", "ascendente": "asc"}  # tramo de Tramos → prefijo en Estilo
VISTAS = {"ciclo": "Ciclo M(H)", "derivada": "dM/dH",
          "bh": "B(H) y (BH)máx (pastilla)"}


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


def aplicar_rango(ejes: list, e: Estilo) -> None:
    """Rango de los ejes elegido en el estilo (None: automático). El horizontal vale para todos los paneles;
    el vertical, para los que tienen el mismo título vertical que el primero (la misma magnitud). Si el
    mínimo no es menor que el máximo, ese eje queda como estaba."""
    for ax in ejes:
        limites = [(ax.get_xlim, ax.set_xlim, e.x_min, e.x_max)]
        if ax.get_ylabel() == ejes[0].get_ylabel():
            limites.append((ax.get_ylim, ax.set_ylim, e.y_min, e.y_max))
        for leer_lim, poner, lo, hi in limites:
            if lo is None and hi is None:
                continue
            a, b = leer_lim()
            a, b = a if lo is None else lo, b if hi is None else hi
            if a < b:
                poner(a, b)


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


CURVAS_DERIVADA = {"dM/dH cruda": "dat", "dM/dH suavizada": "sua"}  # gid → prefijo en Estilo


def formato_grupo(e: Estilo, p: str, color: str) -> dict:
    """Argumentos de `plot` para la dM/dH de los datos (p = "dat") o la suavizada (p = "sua")."""
    color = getattr(e, f"{p}_color") or color
    ls = TIPOS_LINEA.get(getattr(e, f"{p}_linea"), "-")
    marca = SIMBOLOS.get(getattr(e, f"{p}_simbolo"), "")
    return dict(color=color, ls=ls or "-", lw=getattr(e, f"{p}_ancho") if ls else 0, marker=marca or None,
                ms=getattr(e, f"{p}_tam"), mfc="white" if e.hueco and marca else color, mec=color)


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


def margenes_ajustados(fig: Figure, rect: tuple) -> None:
    """Márgenes justos para los títulos y los números de los ejes (`tight_layout`, lo más lento de un
    redibujo). Si la figura es la misma de antes y nada de lo que ocupa lugar cambió (tamaño, títulos,
    números de las marcas, letra), se reusan los márgenes de la vez anterior."""
    clave = (tuple(np.round(fig.get_size_inches(), 4)), rect)
    for ax in fig.axes:
        for eje in (ax.xaxis, ax.yaxis):
            clave += (eje.label.get_text(), eje.label.get_fontsize(), eje.label.get_visible(),
                      tuple(t.get_text() for t in eje.get_ticklabels()),
                      tuple(round(t.get_fontsize(), 2) for t in eje.get_ticklabels()[:1]))
        clave += (ax.get_title(), ax.get_title(loc="left"), ax.get_legend() is not None)
    anterior = getattr(fig, "_margenes", None)
    if anterior is not None and anterior[0] == clave:
        fig.subplots_adjust(**anterior[1])
        return
    fig.tight_layout(rect=rect)
    sp = fig.subplotpars
    fig._margenes = (clave, {k: getattr(sp, k) for k in ("left", "right", "bottom", "top", "wspace", "hspace")})


def con_curva_arriba(vista: str, extras: tuple) -> bool:
    """True si cada panel de derivadas lleva encima su curva: M(H) sobre dM/dH ("mh") o B(H) sobre dB/dH ("bh")."""
    return (vista == "derivada" and "mh" in extras) or (vista == "dbdh" and "bh" in extras)


def dibujar_paneles(fig: Figure, series: list[Serie], vista: str, e: Estilo,
                    anotaciones: list[Anotacion] = (), tabla: TablaImagen | None = None,
                    extras: tuple = ()) -> list:
    """Dibuja las series en sus paneles (grilla de filas × columnas del estilo). Devuelve los ejes.

    Vistas: "ciclo" (M contra H), "bh" (B contra H), "derivada" (dM/dH), "dbdh" (dB/dH) y "segunda" (d²M/dH², de la dM/dH suavizada).
    `extras`: "mh" pone sobre cada panel de "derivada" su M(H); "bh", sobre cada uno de "dbdh" su B(H), pegados
    y con el mismo eje H (`con_curva_arriba`).

    Con `e.comun_x`, los paneles de cada columna comparten el eje horizontal y van pegados: solo el de
    abajo lleva números y título de ese eje. Con `e.comun_y`, lo mismo por filas con el eje vertical
    (números y título solo en el de la izquierda). Para que no se encimen los números en la unión, se
    quita la marca extrema de cada panel interior.

    En "bh" y "dbdh", una pastilla sin diámetro o espesor no se dibuja: el panel lo indica.
    """
    fig.clear()
    paneles = sorted({s.panel for s in series}) or [1]
    filas, cols = grilla(len(paneles), e)
    ejes, en = [], {}
    con_mh = con_curva_arriba(vista, extras)
    rejilla = fig.add_gridspec(filas, cols) if con_mh else None
    for k, pnum in enumerate(paneles):
        fila, col = divmod(k, cols)
        compartir = {}
        if e.comun_x and fila > 0:
            compartir["sharex"] = en[(0, col)]
        if e.comun_y and col > 0:
            compartir["sharey"] = en[(fila, 0)]
        ax_m = None
        if con_mh:  # M(H) o B(H) arriba y su derivada abajo, pegados
            sub = rejilla[fila, col].subgridspec(2, 1, hspace=0)
            ax = fig.add_subplot(sub[1], **compartir)
            ax_m = fig.add_subplot(sub[0], sharex=ax)
            _ejes_bonitos(ax_m, e)
            ax_m.tick_params(labelbottom=False)
        else:
            ax = fig.add_subplot(filas, cols, k + 1, **compartir)
        en[(fila, col)] = ax
        _ejes_bonitos(ax, e)
        unidades, sin_medidas = set(), []
        for s in (s for s in series if s.panel == pnum):
            c = s.curvas
            unidades.add(c.unidad)
            if vista in ("bh", "dbdh") and c.B is None:
                sin_medidas.append(s.nombre)
                continue
            if vista in ("derivada", "dbdh"):
                nombre = s.nombre
                for cual in ("descendente", "ascendente"):
                    d = derivada(c, cual, s.aj, "B" if vista == "dbdh" else "M")
                    for p_, y in (("dat", d.cruda), ("sua", d.suave)):
                        if getattr(e, f"{p_}_ver"):
                            ax.plot(d.H, y, label=nombre, **formato_grupo(e, p_, s.color))
                            nombre = None  # el nombre de la muestra, una sola vez en la leyenda
                if ax_m is not None:
                    _ramas(ax_m, c.H, c.B if vista == "dbdh" else c.M, c.tramos, s.color, e, None)
            elif vista == "segunda":
                for cual in ("descendente", "ascendente"):
                    d = derivada(c, cual, s.aj)
                    _trazo(ax, d.H, d.segunda, s.color, e, cual,
                           label=s.nombre if cual == "descendente" else None)
            elif vista == "bh":
                _ramas(ax, c.H, c.B, c.tramos, s.color, e, s.nombre)
                pe = producto_energia(c)
                if pe and math.isfinite(pe[1]):
                    ax.add_patch(_rectangulo(pe[2], pe[3], s.color))
            else:
                _ramas(ax, c.H, c.M, c.tramos, s.color, e, s.nombre)
        u = " / ".join(sorted(unidades)) or "emu"
        ty = {"derivada": r"$\dfrac{dM}{dH}$" + f" ({u}/Oe)", "bh": "B (G)",
              "dbdh": r"$\dfrac{dB}{dH}$" + " (G/Oe)",
              "segunda": r"$\dfrac{d^2M}{dH^2}$" + f" ({u}/Oe²)"}.get(vista, f"M ({u})")
        abajo = k + cols >= len(paneles)  # no hay panel debajo
        if e.comun_x and not abajo:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel(e.titulo_x or "H (Oe)", fontsize=e.fuente)
        if e.comun_y and col > 0:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel(e.titulo_y or ty, fontsize=e.fuente)
        # (con ejes compartidos el localizador es el mismo objeto: no envolverlo dos veces)
        if e.comun_x and fila > 0 and not isinstance(ax.yaxis.get_major_locator(), _SinExtremo):
            ax.yaxis.set_major_locator(_SinExtremo(ax.yaxis.get_major_locator(), "superior"))
        if e.comun_y and col > 0 and not isinstance(ax.xaxis.get_major_locator(), _SinExtremo):
            ax.xaxis.set_major_locator(_SinExtremo(ax.xaxis.get_major_locator(), "inferior"))
        if ax_m is not None:
            ax_m.set_ylabel("B (G)" if vista == "dbdh" else f"M ({u})", fontsize=e.fuente)
        if e.ver_ejes_cero:
            for a in (ax, ax_m):
                if a is not None:
                    a.axhline(0, color="#999", lw=0.6, zorder=0)
                    a.axvline(0, color="#999", lw=0.6, zorder=0)
        nombres = [s.nombre for s in series if s.panel == pnum]
        if sin_medidas:
            aviso = "Faltan el diámetro y el espesor de la pastilla"
            if len(sin_medidas) == len(nombres):
                ax.text(0.5, 0.5, aviso + ".", ha="center", va="center", transform=ax.transAxes)
            elif e.ver_leyenda:  # en la leyenda, que se ubica donde no tapa las curvas
                for nombre in sin_medidas:
                    ax.plot([], [], ls="none", label=f"{nombre}\n(faltan el diámetro y el espesor)")
            else:
                ax.text(0.03, 0.03, aviso + ":\n" + "\n".join(sin_medidas), va="bottom", transform=ax.transAxes,
                        fontsize=e.fuente * 0.7)
        arriba = ax_m if ax_m is not None else ax  # el nombre va en el panel de arriba
        if e.ver_leyenda and len(nombres) == 1:
            if e.comun_x and filas > 1:  # paneles pegados: el nombre va adentro, arriba a la izquierda
                arriba.text(0.03, 0.95, nombres[0], transform=arriba.transAxes, va="top", fontsize=e.fuente * 0.8)
            else:
                arriba.set_title(nombres[0], fontsize=e.fuente * 0.8)
        elif e.ver_leyenda and ax.get_legend_handles_labels()[0]:
            ax.legend(frameon=False, fontsize=e.fuente * 0.75)
        ejes.append(ax)
    aplicar_rango(ejes, e)
    with warnings.catch_warnings():  # con paneles muy chicos no entra todo: queda como está
        warnings.simplefilter("ignore")
        abajo = alto_tabla(tabla, e) / fig.get_figheight()  # franja reservada para la tabla
        margenes_ajustados(fig, (0, abajo, 1, 1))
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


def tamano_figura(series: list[Serie], e: Estilo, tabla: TablaImagen | None = None,
                  doble_alto: bool = False) -> tuple[float, float]:
    """Tamaño en pulgadas de la imagen guardada: los paneles y, si hay, la tabla debajo. `doble_alto`:
    cada panel lleva otro encima (M(H) sobre dM/dH)."""
    filas, cols = grilla(len({s.panel for s in series}) or 1, e)
    alto = e.alto_cm * (2 if doble_alto else 1)
    return cols * e.ancho_cm / 2.54, filas * alto / 2.54 + alto_tabla(tabla, e)


# ------------------------------------------------- figura combinada

def imagen_figura(fig: Figure, ppp: int):
    """La figura como imagen (PIL), a `ppp` puntos por pulgada, con fondo blanco."""
    import io
    from PIL import Image
    b = io.BytesIO()
    fig.savefig(b, dpi=ppp, facecolor="white", format="png")
    b.seek(0)
    return Image.open(b).convert("RGB")


def combinar_imagenes(imagenes: list, filas: int, columnas: int, letras: bool, ppp: int):
    """Une imágenes en una grilla de filas × columnas (por filas, de izquierda a derecha). Cada columna
    tiene el ancho de su imagen más ancha y cada fila el alto de la más alta; cada imagen va centrada en
    su lugar, con su tamaño (no se estira). Con `letras`, (a), (b)… en una franja arriba de cada una."""
    from PIL import Image, ImageDraw, ImageFont
    tam = max(int(ppp * 14 / 72), 8)  # 14 pt
    try:
        fuente = ImageFont.truetype("arial.ttf", tam)
    except OSError:
        fuente = ImageFont.load_default()
    if letras:  # franja blanca arriba de cada imagen para la letra
        franja = int(tam * 1.5)
        con = []
        for im in imagenes:
            nueva = Image.new("RGB", (im.width, im.height + franja), "white")
            nueva.paste(im, (0, franja))
            con.append(nueva)
        imagenes = con
    filas = max(filas, math.ceil(len(imagenes) / max(columnas, 1)))
    lugar = {k: divmod(k, columnas) for k in range(len(imagenes))}
    anchos = [max((im.width for k, im in enumerate(imagenes) if lugar[k][1] == c), default=0)
              for c in range(columnas)]
    altos = [max((im.height for k, im in enumerate(imagenes) if lugar[k][0] == f), default=0)
             for f in range(filas)]
    total = Image.new("RGB", (max(sum(anchos), 1), max(sum(altos), 1)), "white")
    dibujo = ImageDraw.Draw(total)
    for k, im in enumerate(imagenes):
        f, c = lugar[k]
        x0, y0 = sum(anchos[:c]), sum(altos[:f])
        total.paste(im, (x0 + (anchos[c] - im.width) // 2, y0 + (altos[f] - im.height) // 2))
        if letras:
            dibujo.text((x0 + (anchos[c] - im.width) // 2 + ppp // 12, y0 + (altos[f] - im.height) // 2),
                        f"({chr(97 + k % 26)})", fill="black", font=fuente)
    return total


# ------------------------------------------------- gráficos de cada indicador
# Cada pestaña de indicador tiene su propio Estilo (mismos valores por defecto que «Ciclos»). Las
# funciones dibujar_* arman el contenido; dibujar_indicador les aplica el aspecto, los colores elegidos,
# la tabla y las anotaciones, igual en pantalla y en la imagen guardada.


def a_mathtext(texto: str) -> str:
    """De la marca de subíndices de los textos (x_[abc], x^[2]) a notación de matplotlib ($x_{abc}$)."""
    import re

    def cambiar(m):
        partes = re.findall(r"([_^])\[([^\]]*)\]", m.group(2))
        return "$" + m.group(1) + "".join(f"{s}{{\\mathrm{{{x}}}}}" for s, x in partes) + "$"
    return re.sub(r"([A-Za-zΔχρ]*)((?:[_^]\[[^\]]*\])+)", cambiar, texto)


def nombre_elemento(a) -> str | None:
    """Nombre con que se recolorea un elemento del gráfico: su gid o, si no tiene, su texto de leyenda.
    Los que empiezan con «_» no se ofrecen (rectas H = 0 y M = 0, símbolos solo para la leyenda)."""
    from matplotlib.axis import Axis
    if isinstance(a, Axis):
        return None
    nombre = a.get_gid() or (a.get_label() if hasattr(a, "get_label") else None)
    return nombre if isinstance(nombre, str) and nombre and not nombre.startswith("_") else None


def color_de(a) -> str | None:
    """Color de un elemento del gráfico (línea, texto, relleno), en #rrggbb; None si no tiene."""
    from matplotlib import colors as mcolors
    try:
        if hasattr(a, "get_color") and not hasattr(a, "get_facecolor"):
            return mcolors.to_hex(a.get_color())
        if hasattr(a, "get_facecolor"):
            fc = a.get_facecolor()
            fc = fc[0] if getattr(fc, "ndim", 1) == 2 and len(fc) else fc
            return mcolors.to_hex(fc, keep_alpha=False)
    except (ValueError, TypeError, IndexError):
        return None
    return None


def poner_color(a, color: str) -> None:
    """Cambia el color de un elemento sin tocar su transparencia ni si el símbolo va hueco."""
    if hasattr(a, "set_markeredgecolor"):  # línea o símbolos
        hueco = isinstance(a.get_markerfacecolor(), str) and a.get_markerfacecolor() == "none"
        a.set_color(color)
        a.set_markeredgecolor(color)
        if not hueco:
            a.set_markerfacecolor(color)
    elif hasattr(a, "set_facecolor"):  # rellenos y rectángulos
        alfa = a.get_alpha()
        if hasattr(a, "get_fill") and not a.get_fill():
            a.set_edgecolor(color)
        else:
            a.set_facecolor(color)
        a.set_alpha(alfa)
    elif hasattr(a, "set_color"):  # textos
        a.set_color(color)


def elementos(fig: Figure) -> dict[str, str]:
    """Elementos que se recolorean en «Colores»: nombre → color actual (en el orden en que se dibujaron). Las
    curvas de CURVAS_DERIVADA no están: su color se elige con el resto de su estilo."""
    hallados = {}
    for ax in fig.axes:
        for a in ax.get_children():
            nombre = nombre_elemento(a)
            if nombre and nombre not in hallados and nombre not in CURVAS_DERIVADA:
                color = color_de(a)
                if color:
                    hallados[nombre] = color
    return hallados


def tamano_indicador(e: Estilo, tabla: TablaImagen | None = None) -> tuple[float, float]:
    """Tamaño en pulgadas del gráfico de un indicador (un panel del estilo) y, si hay, la tabla debajo."""
    return e.ancho_cm / 2.54, e.alto_cm / 2.54 + alto_tabla(tabla, e)


def _alinear_titulo_comun(fig: Figure, ejes: list) -> None:
    """El título vertical común a varios paneles apilados (marcado «_comun») se pone en la misma
    vertical que el título del primer panel, ya con los márgenes acomodados."""
    comunes = [ax for ax in ejes[1:] if ax.yaxis.label.get_gid() == "_comun"]
    if not comunes:
        if len(ejes) > 1:  # paneles apilados, cada uno con su título: en la misma vertical
            fig.align_ylabels(ejes)
        return
    r = fig._get_renderer()
    ejes[0].get_tightbbox(r)  # actualiza la posición del título del primer panel
    caja = ejes[0].yaxis.label.get_window_extent(r)
    for ax in comunes:
        x = ax.transAxes.inverted().transform(((caja.x0 + caja.x1) / 2, 0))[0]
        ax.yaxis.set_label_coords(x, ax._y_comun,
                                  transform=ax.transAxes)


def dibujar_indicador(fig: Figure, contenido, e: Estilo, colores: dict | None = None, anotaciones=(),
                      vista: str = "", tabla: TablaImagen | None = None, nombre_muestra: str = "") -> list:
    """Dibuja el gráfico de un indicador: `contenido(fig)` arma las curvas; después se aplican el
    aspecto del estilo (letra, marcas, marco, intervalo entre marcas, títulos, leyenda, rectas H = 0
    y M = 0, relación alto/ancho si hay un solo panel), los colores elegidos (nombre → color), la tabla
    debajo y las anotaciones de esta vista (panel = número de eje, desde 1). Con `e.ver_nombre`,
    `nombre_muestra` va arriba del primer panel. Devuelve los ejes."""
    colores = {k: v for k, v in (colores or {}).items() if k not in CURVAS_DERIVADA}
    fig.clear()
    contenido(fig)
    aplicar_rango([ax for ax in fig.axes if not getattr(ax, "_gemelo", False)], e)
    for ax in fig.axes:  # dM/dH de los datos y suavizada: estilo propio de cada una (ver Estilo)
        for linea in list(ax.lines):
            p = CURVAS_DERIVADA.get(linea.get_gid())
            if p is None:
                continue
            if not getattr(e, f"{p}_ver"):
                linea.remove()
                continue
            f = formato_grupo(e, p, linea.get_color())
            linea.set(linestyle=f["ls"], linewidth=f["lw"], marker=f["marker"] or "None", markersize=f["ms"],
                      color=f["color"], markerfacecolor=f["mfc"], markeredgecolor=f["mec"], alpha=1)
    ejes = [ax for ax in fig.axes if not getattr(ax, "_gemelo", False)]  # sin los ejes verticales derechos
    for ax in fig.axes:
        if getattr(ax, "_gemelo", False):  # eje vertical derecho de otro panel: marcas solo a la derecha
            ax.tick_params(direction="in", which="both", left=False, right=True, length=e.largo_tick,
                           width=e.ancho_borde, labelsize=e.fuente * 0.85)
            if e.aspecto > 0 and len(ejes) == 1:
                ax.set_box_aspect(e.aspecto)
            ax.yaxis.label.set_fontsize(e.fuente)
            for a in ax.get_children():
                nombre = nombre_elemento(a)
                if colores and nombre in colores:
                    poner_color(a, colores[nombre])
    for k, ax in enumerate(ejes):
        _ejes_bonitos(ax, e._replace(aspecto=e.aspecto if len(ejes) == 1 else 0))
        if getattr(ax, "_gemelo_de", None) is not None:
            ax.tick_params(right=False)
        arriba = getattr(ax, "_eje_arriba", None)
        if arriba is not None:  # segundo eje horizontal (conversión del de abajo)
            ax.tick_params(top=False)
            arriba.tick_params(direction="in", which="both", length=e.largo_tick, width=e.ancho_borde,
                               labelsize=e.fuente * 0.85)
            arriba.xaxis.label.set_fontsize(e.fuente)
        for linea in list(ax.lines):
            if linea.get_gid() == "_cero" and not e.ver_ejes_cero:
                linea.remove()
        ax.xaxis.label.set_fontsize(e.fuente)
        ax.yaxis.label.set_fontsize(e.fuente * (0.8 if ax.yaxis.label.get_gid() == "_comun" else 1))
        if e.titulo_x and ax.get_xlabel():
            ax.set_xlabel(e.titulo_x)
        if e.titulo_y and k == 0:
            ax.set_ylabel(e.titulo_y)
        for a in ax.get_children():
            nombre = nombre_elemento(a)
            if colores and nombre in colores:
                poner_color(a, colores[nombre])
        ley = ax.get_legend()
        if ley is not None:
            lugar = ley._loc
            ley.remove()
            if e.ver_leyenda:  # se rehace: toma los colores nuevos y la letra del estilo
                manijas, textos = ax.get_legend_handles_labels()
                gemelo = getattr(ax, "_gemelo_de", None)
                if gemelo is not None:  # también las curvas del eje derecho
                    m2, t2 = gemelo.get_legend_handles_labels()
                    manijas, textos = manijas + m2, textos + t2
                ax.legend(manijas, textos, frameon=False, fontsize=e.fuente * 0.75, loc=lugar)
    if e.ver_nombre and nombre_muestra and ejes:
        titulo = ejes[0].get_title()  # p. ej. «rama descendente»: queda debajo del nombre
        ejes[0].set_title(nombre_muestra + (f"\n{titulo}" if titulo else ""), fontsize=e.fuente * 0.8)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        abajo = alto_tabla(tabla, e) / fig.get_figheight()
        margenes_ajustados(fig, (0, abajo, 1, 1))
    _alinear_titulo_comun(fig, ejes)
    if tabla is not None:
        dibujar_tabla(fig, tabla, e, abajo)
    for a in anotaciones:
        if a.vista == vista and 1 <= a.panel <= len(ejes):
            dibujar_anotacion(ejes[a.panel - 1], a)
    return ejes




GRIS = "#9a9a9a"


def _uno(fig: Figure, xl: str, yl: str):
    """Figura con un solo panel, títulos de los ejes y rectas H = 0 y M = 0."""
    fig.clear()
    ax = fig.add_subplot(111)
    ax.tick_params(direction="in", top=True, right=True)
    ax.set_xlabel(xl)
    ax.set_ylabel(yl)
    ax.axhline(0, color="#bbb", lw=0.6, zorder=0, gid="_cero")
    ax.axvline(0, color="#bbb", lw=0.6, zorder=0, gid="_cero")
    return ax


def _lazo(c: Curvas):
    """(H, M) del ciclo: rama descendente y ascendente seguidas."""
    s = slice(c.tramos.descendente.start, c.tramos.ascendente.stop)
    return c.H[s], c.M[s]


def dibujar_intersecciones(fig: Figure, c: Curvas, aj: Ajustes) -> None:
    """Ciclo con los puntos usados en cada ajuste local de M_r y H_ci."""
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
    """Ciclo, puntos de cada ajuste local, valor en cada intersección, tangente en −H_ci (rama descendente)
    y campos en M = ±M_r/2. Vista inicial: |H| ≤ 3·H_ci."""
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
                gid="Tangente (S*)")
        for k, signo in ((cr.mitad_mas, 1), (cr.mitad_menos, -1)):
            ax.plot(k.valor, signo * mr / 2, "D", ms=6, color="#9467bd", zorder=4,
                    label=r"$M = \pm M_r/2$ (rama descendente)" if signo == 1 else None, gid="M = ±Mᵣ/2")
        h_max = float(np.abs(c.H).max())
        ax.set_xlim(-min(3 * hc, h_max), min(3 * hc, h_max))
    ax.plot([], [], "*", ms=10, color="k", label="valor en la intersección", gid="_")
    ax.legend(frameon=False, fontsize=9, loc="lower right")


def dibujar_bh_muestra(fig: Figure, c: Curvas) -> None:
    """Pastilla: B contra H y el rectángulo del (BH)máx."""
    ax = _uno(fig, "$H$ (Oe)", "$B$ (G)")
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
    """Rama descendente, la tangente en −H_ci y la recta de (0, M_r) a (−H_ci, 0)."""
    ax = _uno(fig, "$H$ (Oe)", f"$M$ ({c.unidad})")
    H, M = _rama(c, "descendente")
    ax.plot(H, M, color="#1f77b4", lw=1.2, label="rama descendente")
    hc, mr, pend = p["hci"], p["mr"], p["pendiente_hc"]
    x = np.linspace(-hc - mr / pend, -hc + mr / pend, 2)
    ax.plot(x, pend * (x + hc), color="#d62728", lw=1.5, label=r"tangente en $-H_{ci}$")
    ax.plot([0, -hc], [mr, 0], color="#2ca02c", lw=1.5, ls="--", label=r"recta $(0, M_r)$ – $(-H_{ci}, 0)$")
    # la tangente corta la recta M = M_r en H = −S*·H_ci (por eso S* se lee en el gráfico)
    ax.axhline(mr, color="#bbb", lw=0.6, ls=":")
    ax.plot(-p["s_estrella"] * hc, mr, "ko", label=r"la tangente llega a $M_r$ en $H = -S^*H_{ci}$")
    ax.set_xlim(-3 * hc, 2 * hc)
    ax.set_ylim(-1.3 * mr, 1.6 * mr)
    ax.legend(frameon=False, fontsize=9)


def dibujar_sfd3(fig: Figure, c: Curvas, p: dict) -> None:
    """Rama descendente con los campos donde M = +M_r/2 y M = −M_r/2."""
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
    ax.set_title(rf"$\Delta H_3$ = {p['dh3']:.0f} Oe;  SFD3 = 1 − $\Delta H_3/H_{{ci}}$ = {p['sfd3']:.3f}", fontsize=10)


def dibujar_area(fig: Figure, c: Curvas, p: dict) -> None:
    """El ciclo con el área encerrada pintada por cuadrante."""
    ax = _uno(fig, "$H$ (Oe)", f"$M$ ({c.unidad})")
    Hg, Md, Ma = _en_grilla(c, 4001)
    for cond, color, lado in (((Hg >= 0), "#1f77b4", "área con H > 0"), ((Hg <= 0), "#ff7f0e", "área con H < 0")):
        ax.fill_between(Hg[cond], np.maximum(Md, 0)[cond], np.maximum(Ma, 0)[cond], color=color, alpha=0.35, gid=lado)
        ax.fill_between(Hg[cond], np.minimum(Md, 0)[cond], np.minimum(Ma, 0)[cond], color=color, alpha=0.2, gid=lado)
    ax.plot(*_lazo(c), color="k", lw=0.8, gid="ciclo")


def dibujar_irreversibilidad(fig: Figure, c: Curvas, p: dict, aj: Ajustes) -> None:
    """Lo que usa el criterio elegido, con H_irr− y H_irr+: ΔM = M_desc − M_asc con la banda de
    tolerancia alrededor del valor de campo alto de cada lado o, con el de pendientes, la diferencia
    de dM/dH entre las ramas y su tolerancia. Abajo, `_distancia_al_cierre`."""
    ir = irreversibilidad(c, aj, p["m_max"])
    hp, hn = ir.campos[aj.criterio_irr]
    tope = float(np.abs(ir.H).max())
    fig.clear()
    ax, ab = fig.subplots(2, 1, sharex=True, gridspec_kw={"hspace": 0})
    for a in (ax, ab):
        a.tick_params(direction="in", top=True, right=True)
        a.axvline(0, color="#bbb", lw=0.6, zorder=0, gid="_cero")
    ax.axhline(0, color="#bbb", lw=0.6, zorder=0, gid="_cero")
    ab.set_xlabel("$H$ (Oe)")
    ax.yaxis.set_major_locator(_SinExtremo(AutoLocator(), "inferior"))
    _distancia_al_cierre(ab, ir, aj, c.unidad)
    if aj.criterio_irr == "pendientes":
        ax.set_ylabel(r"$\Delta\!\left(\dfrac{dM}{dH}\right)$" + f" ({c.unidad}/Oe)")
        ax.plot(ir.H_der, ir.d_pendiente, color="#1f77b4", lw=1, gid="Δ(dM/dH)",
                label=r"$\Delta\!\left(\dfrac{dM}{dH}\right) = \left(\dfrac{dM}{dH}\right)_\mathrm{desc} - \left(\dfrac{dM}{dH}\right)_\mathrm{asc}$")
        for s in (1, -1):
            ax.axhline(s * ir.tolerancia_pendiente, color="#d62728", ls="--", lw=1, gid="tolerancia",
                       label=f"tolerancia: {aj.tol_irr_pendiente:g} % del máximo de " + r"$\left|\dfrac{dM}{dH}\right|$" if s == 1 else None)
    else:
        ax.set_ylabel(r"$\Delta M$" + f" ({c.unidad})")
        ax.plot(ir.H, ir.dM, color="#1f77b4", lw=1, label=r"$\Delta M = M_\mathrm{desc} - M_\mathrm{asc}$", gid="ΔM")
        for s, ref in zip((1, -1), ir.referencia):
            if not math.isfinite(ref):
                continue
            ax.axvspan(s * (tope - aj.ventana_irr_alto), s * tope, color="#999999", alpha=0.2, lw=0,
                       gid="zona de campo alto", label="zona de campo alto" if s == 1 else None)
            for borde in (ref - ir.tolerancia_alto, ref + ir.tolerancia_alto):
                ax.plot([0, s * tope], [borde, borde], color="#d62728", ls="--", lw=1, gid="tolerancia",
                        label=(f"valor de campo alto ± {aj.tol_irr_alto:g} % de " + r"$M(H_\mathrm{máx})$")
                        if s == 1 and borde < ref else None)
    primero = True
    for h in (hn, hp):
        if math.isfinite(h):
            for a in (ax, ab):
                a.axvline(h, color="k", lw=0.8, gid="Hᵢᵣᵣ⁻ y Hᵢᵣᵣ⁺",
                          label=r"$H_\mathrm{irr}^-$ y $H_\mathrm{irr}^+$" if primero and a is ax else None)
            primero = False
    ax.legend(frameon=False, fontsize=9, loc="upper right")


def _distancia_al_cierre(ax, ir: Irreversibilidad, aj: Ajustes, unidad: str) -> None:
    """Panel de abajo de «Campo de irreversibilidad»: en escala logarítmica, cuánto se separan las ramas
    según el criterio, y el límite. Más allá de H_irr la curva queda por debajo del límite hasta el
    campo máximo."""
    criterio = aj.criterio_irr
    if criterio == "pendientes":
        H, y, limite = ir.H_der, np.abs(ir.d_pendiente), ir.tolerancia_pendiente
        titulo = r"$\left|\Delta\!\left(\dfrac{dM}{dH}\right)\right|$" + f" ({unidad}/Oe)"
    else:
        H = ir.H
        ref = np.where(H >= 0, ir.referencia[0], ir.referencia[1])
        y, limite = np.abs(ir.dM - ref), ir.tolerancia_alto
        titulo = r"$|\Delta M - \Delta M_\mathrm{alto}|$" + f" ({unidad})"
    positivo = y > 0
    ax.semilogy(H[positivo], y[positivo], color="#1f77b4", lw=0.8, gid="separación de las ramas (escala log.)")
    if math.isfinite(limite) and limite > 0:
        ax.axhline(limite, color="#d62728", ls="--", lw=1, gid="límite del criterio")
        fondo = np.percentile(y[positivo], 1) if positivo.any() else limite / 100
        ax.set_ylim(max(fondo, limite / 1000) / 2, max(float(y.max()), limite) * 2)
    ax.set_ylabel(titulo)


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
    """dM/dH de las dos ramas, de los datos y suavizada, con el pico y su ancho a media altura."""
    ax = _uno(fig, "$H$ (Oe)", r"$\dfrac{dM}{dH}$" + f" ({c.unidad}/Oe)")
    for cual, color in (("descendente", "#1f77b4"), ("ascendente", "#d62728")):
        d = derivada(c, cual, aj)
        ax.plot(d.H, d.cruda, ".", ms=2, color=color, alpha=0.3)
        ax.plot(d.H, d.suave, color=color, lw=1.3, label=f"rama {cual}")
        ax.plot(d.pico, d.altura, "v", color=color)
        ax.plot(d.bordes, [d.altura / 2] * 2, color=color, lw=2)
    ax.legend(frameon=False, fontsize=9)


def dibujar_pico_dmdh(fig: Figure, c: Curvas, aj: Ajustes, magnitud: str = "M") -> None:
    """Pestaña dM/dH: un panel por rama (descendente arriba, ascendente abajo, mismo eje H) con dM/dH
    de los datos y suavizada, el pico, sus dos anchos a media altura (desde 0 y desde la base) y los demás picos.
    Con `magnitud` = "B", dB/dH (pestaña dB/dH, pastilla), sin el ancho desde 0."""
    fig.clear()
    if magnitud == "B" and c.B is None:
        ax = _uno(fig, "$H$ (Oe)", r"$\dfrac{dB}{dH}$")
        ax.text(0.5, 0.5, "Faltan el diámetro y el espesor de la pastilla.", ha="center", transform=ax.transAxes)
        return
    ejes = fig.subplots(2, 1, sharex=True)
    for ax, cual in zip(ejes, ("descendente", "ascendente")):
        d = derivada(c, cual, aj, magnitud)
        ax.tick_params(direction="in", top=True, right=True)
        ax.axhline(0, color="#bbb", lw=0.6, zorder=0, gid="_cero")
        ax.axvline(0, color="#bbb", lw=0.6, zorder=0, gid="_cero")
        ax.plot(d.H, d.cruda, ".", ms=2, color="#999999", alpha=0.5, label="datos", gid="dM/dH cruda")
        ax.plot(d.H, d.suave, color="#1f77b4", lw=1.3, label="suavizada", gid="dM/dH suavizada")
        otros = [h for h in d.picos if h != d.pico]
        if otros:
            ax.plot(otros, np.interp(otros, d.H, d.suave), "^", color="#9467bd", label="otros picos",
                    gid="Otros picos")
        ax.plot(d.pico, d.altura, "v", color="#d62728", label="pico", gid="Pico")
        if magnitud == "M":
            ax.plot(d.bordes, [d.altura / 2] * 2, color="#d62728", lw=2, label="ancho desde 0",
                    gid="Ancho desde 0")
        ax.plot(d.bordes_base, [(d.altura + d.base) / 2] * 2, color="#2ca02c", lw=2, ls="--",
                label="ancho desde la base", gid="Ancho desde la base")
        ax.plot(d.bordes_base, [d.base] * 2, color="#2ca02c", lw=0.8, ls=":", label="base", gid="Base")
        if aj.ajuste_pico in FUNCIONES_PICO and aj.ajuste_pico != "ninguno":
            try:
                r = ajuste_pico(d, aj.ajuste_pico)
                ax.plot(r.H, r.modelo, color="black", lw=1.0, ls="-.",
                        label=f"ajuste: {FUNCIONES_PICO[aj.ajuste_pico].lower()}", gid="Ajuste")
            except (ValueError, RuntimeError):
                ax.text(0.02, 0.9, "el ajuste no convergió", transform=ax.transAxes, fontsize=8)
        ax.set_ylabel(r"$\dfrac{dB}{dH}$" + " (G/Oe)" if magnitud == "B"
                      else r"$\dfrac{dM}{dH}$" + f" ({c.unidad}/Oe)")
        ax.set_title(f"rama {cual}", fontsize=10)
    ejes[-1].set_xlabel("$H$ (Oe)")
    ejes[0].legend(frameon=False, fontsize=8, loc="upper right")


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
    letras = "/".join(r.modelo for r, _, _ in hechos)  # «A/B»: el mismo título vale para los dos paneles
    ejes[1].set_ylabel(f"$M - M_\\mathrm{{{letras}}}$ ({c.unidad})", fontsize=9, gid="_comun")
    ejes[1]._y_comun = 1 - 0.5 * len(hechos)  # centro de los paneles de residuos, en fracción del primero
    ejes[1].yaxis.set_label_coords(-0.09, ejes[1]._y_comun, transform=ejes[1].transAxes)
    ejes[-1].set_xlabel("$|H|$ (Oe)")
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    # Paneles pegados: sin la marca más baja en el de arriba ni las extremas en los de residuos.
    ax.yaxis.set_major_locator(_SinExtremo(AutoLocator(), "inferior"))
    for ar in ejes[1:]:
        ar.yaxis.set_major_locator(MaxNLocator(nbins=3, prune="both"))


# ----------------------------------------------------------------- tablas


def filas_parametros(nombres: list[str], ps: list[dict], unidades: list[str]) -> list[dict]:
    """Tabla de parámetros: una fila por muestra."""
    filas = []
    for nombre, p, u in zip(nombres, ps, unidades):
        fila = {"muestra": nombre, "unidad_M": u}
        for k, _, _ in PARAMETROS:
            v = p.get(k, math.nan)
            fila[f"{nombre_archivo(k)} [{unidad_de(k, u)}]"] = "" if not math.isfinite(v) else f"{v:.6g}"
        filas.append(fila)
    return filas


# Tablas que dependen de los datos de la muestra o de los ajustes: si ya no corresponden, al guardar otra vez el
# análisis se quita la de la vez anterior.
TABLAS_OPTATIVAS = tuple(f"{t}_{r}" for t in ("dBdH", "ajuste_pico_dMdH", "ajuste_pico_dBdH")
                         for r in ("descendente", "ascendente")) + ("alto_campo_modelo_A", "alto_campo_modelo_B")


def tablas_muestra(c: Curvas, p: dict, aj: Ajustes) -> dict[str, tuple[list[str], list]]:
    """Las curvas calculadas de una muestra, para guardarlas como tablas: nombre del archivo →
    (títulos de las columnas, columnas). Las columnas de una tabla tienen el mismo largo.

    - ciclo: cada punto medido, con su tramo, H, M corregida y B (pastilla).
    - dMdH_descendente / dMdH_ascendente: dM/dH de los datos y suavizada (`derivada`, ajustes de la sección
      dM/dH) y d²M/dH². dBdH_…: lo mismo con B, sin la segunda (pastilla con diámetro y espesor).
    - ajuste_pico_dMdH_… / ajuste_pico_dBdH_…: los puntos ajustados, la función y el residuo (`ajuste_pico`),
      si hay una función elegida. Falta la de la rama que no se pudo ajustar.
    - irreversibilidad_deltaM: ΔM = M_desc − M_asc en la grilla común (`irreversibilidad`).
    - irreversibilidad_pendientes: (dM/dH)_desc − (dM/dH)_asc en su grilla.
    - alto_campo_modelo_A / _B: los puntos ajustados con la ley de aproximación (H < 0 dados vuelta),
      el modelo y el residuo. Falta la del modelo que no se pudo ajustar.
    """
    u = c.unidad
    tramo = np.full(len(c.H), "", dtype=object)
    for nombre in ("inicial", "descendente", "ascendente"):
        tramo[getattr(c.tramos, nombre)] = nombre
    cab = ["punto", "tramo", "H (Oe)", f"M ({u})"]
    cols = [np.arange(1, len(c.H) + 1), tramo, c.H, c.M]
    if c.B is not None:
        cab, cols = cab + ["B (G)"], cols + [c.B]
    tablas = {"ciclo": (cab, cols)}
    for cual in ("descendente", "ascendente"):
        for y, uy in (("M", u),) + ((("B", "G"),) if c.B is not None else ()):
            d = derivada(c, cual, aj, y)
            nombre = f"d{y}/dH"
            cab = ["H (Oe)", f"{nombre} de los datos ({uy}/Oe)", f"{nombre} suavizada ({uy}/Oe)"]
            cols = [d.H, d.cruda, d.suave]
            if y == "M":
                cab, cols = cab + [f"d2M/dH2 de la suavizada ({u}/Oe2)"], cols + [d.segunda]
            tablas[f"d{y}dH_{cual}"] = (cab, cols)
            if aj.ajuste_pico in FUNCIONES_PICO and aj.ajuste_pico != "ninguno":
                try:
                    r = ajuste_pico(d, aj.ajuste_pico)
                except (ValueError, RuntimeError):
                    continue
                f = FUNCIONES_PICO[aj.ajuste_pico].lower()
                tablas[f"ajuste_pico_d{y}dH_{cual}"] = (
                    ["H (Oe)", f"{nombre} de los datos ({uy}/Oe)", f"{f} ajustada ({uy}/Oe)",
                     f"{nombre} de los datos − {f} ({uy}/Oe)"], [r.H, r.datos, r.modelo, r.datos - r.modelo])
    ir = irreversibilidad(c, aj, p["m_max"])
    tablas["irreversibilidad_deltaM"] = (["H (Oe)", f"ΔM = M_desc − M_asc ({u})"], [ir.H, ir.dM])
    tablas["irreversibilidad_pendientes"] = (
        ["H (Oe)", f"(dM/dH)_desc − (dM/dH)_asc ({u}/Oe)"], [ir.H_der, ir.d_pendiente])
    for modelo, f in (("A", _ley_a), ("B", _ley_b)):
        try:
            ley = ley_aproximacion(c, aj.las_hmin, modelo)
        except (ValueError, RuntimeError):
            continue
        Mm = f(ley.H, *ley.valores.values())
        tablas[f"alto_campo_modelo_{modelo}"] = (
            ["signo de H medido", "|H| (Oe)", f"M medida, signo de H ({u})", f"M del modelo {modelo} ({u})",
             f"M medida − M del modelo ({u})"], [ley.signo, ley.H, ley.M, Mm, ley.M - Mm])
    return tablas


# ------------------------------------------------- otras comparaciones (entre muestras)

COLORES_SERIE = ("#1f77b4", "#d62728", "#2ca02c", "#ff7f0e")  # una serie por pestaña (polvo, pastilla)
ESTILOS_EJE = ("o-", "s--")  # parámetro del eje izquierdo y del derecho


class PuntoComparacion(NamedTuple):
    """Una muestra en «Otras comparaciones»."""
    serie: str  # pestaña de donde viene («Polvo», «Pastilla»): cada una es una serie
    muestra: str  # etiqueta de la muestra
    unidad: str  # unidad de M de la muestra
    x: float  # valor en el eje horizontal
    params: dict  # parámetros de la muestra (`parametros`)


def nombre_archivo(clave: str) -> str:
    """Nombre del parámetro en los archivos .csv (con su símbolo en texto simple)."""
    return NOMBRES_ARCHIVO.get(clave, NOMBRES[clave])


def nombre_parametro(clave: str) -> str:
    """Nombre del parámetro en PARAMETROS."""
    return next(n for k, n, _ in PARAMETROS if k == clave)


# ------------------------------------------------- metadatos de las figuras (.png)

CAMPO_PNG = "Description"  # campo de texto del .png donde van


def _linea(nombre: str, valor, unidad: str = "") -> str:
    """«nombre (unidad) = valor», con punto decimal."""
    return f"{nombre}{f' ({unidad})' if unidad else ''} = " + (f"{valor:.6g}" if isinstance(valor, float) else str(valor))


def texto_ajustes(aj: Ajustes) -> list[str]:
    """Los ajustes del cálculo, una línea cada uno. De las opciones, solo los valores que se usan."""
    lineas = [_linea("Puntos de cada ajuste local en las intersecciones", aj.puntos_interseccion),
              _linea("Criterio de H_irr", CRITERIOS_IRR[aj.criterio_irr])]
    if aj.criterio_irr == "alto":
        lineas += [_linea("Tolerancia de H_irr", float(aj.tol_irr_alto), "% de M(H_máx)"),
                   _linea("Zona de campo alto para H_irr", float(aj.ventana_irr_alto), "Oe")]
    else:
        lineas += [_linea("Tolerancia de H_irr", float(aj.tol_irr_pendiente), "% del máximo de |dM/dH|")]
    lineas += [_linea("Suavizado Savitzky–Golay: ventana", aj.ventana_sg, "puntos"),
               _linea("Suavizado Savitzky–Golay: grado del polinomio", aj.orden_sg),
               _linea("Campo máximo de la derivada", float(aj.extremos_dmdh), "% de H_máx"),
               _linea("Prominencia mínima de los picos", float(aj.prominencia_picos), "%"),
               _linea("Función ajustada al pico", FUNCIONES_PICO[aj.ajuste_pico]),
               _linea("Puntos de la susceptibilidad inicial", aj.puntos_chi),
               _linea("Campo mínimo de la ley de aproximación", float(aj.las_hmin), "Oe"),
               _linea("Corrección de la deriva en el tiempo", "sí" if aj.corregir_deriva else "no"),
               _linea("Contribución lineal de alto campo restada", "sí" if aj.corregir_pendiente else "no")]
    if aj.corregir_pendiente:
        lineas.append(_linea("Campo mínimo de la recta de alto campo", float(aj.h_corte), "Oe"))
    return lineas


def texto_muestra(archivo: str, mu: Muestra, unidad_M: str, p: dict) -> list[str]:
    """Archivo, datos de la muestra y sus parámetros calculados (los que tienen valor), una línea cada uno."""
    lineas = [_linea("Archivo", archivo)]
    datos = [("Masa", mu.masa_mg, "mg")]
    if mu.modo == "pastilla":
        datos += [("Diámetro", mu.diametro_mm, "mm"), ("Espesor", mu.espesor_mm, "mm"),
                  ("Dirección del campo", mu.direccion, "")]
    lineas += [_linea(n, float(v) if isinstance(v, (int, float)) else v, u) for n, v, u in datos if v is not None]
    return lineas + [_linea(nombre_archivo(k), float(p[k]), unidad_de(k, unidad_M)) for k, _, _ in PARAMETROS
                     if math.isfinite(p.get(k, math.nan))]


def texto_figura(grafico: str, bloques: list[tuple[str, list[str]]]) -> str:
    """Metadatos de una figura: qué gráfico es, cuándo se guardó y un bloque «[título]» por muestra o ajuste."""
    from datetime import datetime
    partes = [_linea("Programa", "Analizador de ciclos VSM"), _linea("Gráfico", grafico),
              _linea("Guardado", f"{datetime.now():%Y-%m-%d %H:%M}")]
    for titulo, lineas in bloques:
        partes += ["", f"[{titulo}]", *lineas]
    return "\n".join(partes) + "\n"


def rango_h_irr(p: dict) -> tuple[float, float]:
    """(mínimo, máximo) de H_irr: con la tolerancia al doble y a la mitad (a mayor tolerancia, menor H_irr).
    nan el que no se pudo calcular."""
    return p.get("h_irr_doble", math.nan), p.get("h_irr_mitad", math.nan)


def _flecha(sentido: int):
    """Símbolo de flecha vertical que sale del punto, hacia arriba (1) o hacia abajo (−1): largo fijo en la
    figura (la mitad del tamaño del símbolo)."""
    from matplotlib.path import Path as Trazado
    puntos = [(-0.03, 0), (-0.03, 0.72), (-0.16, 0.72), (0, 1), (0.16, 0.72), (0.03, 0.72), (0.03, 0), (-0.03, 0)]
    return Trazado([(x, sentido * y) for x, y in puntos], closed=True)


def _barra_h_irr(ax, x: float, p: dict, color: str, nombre: str) -> None:
    """Barra de error de H_irr (`rango_h_irr`): de H_irr a cada valor calculado. Del lado que no se pudo
    calcular, una flecha de largo fijo; si no se calculó ninguno, sin barra."""
    h, lados = p["h_irr"], rango_h_irr(p)
    if not any(map(math.isfinite, lados)):
        return
    for sentido, v in zip((-1, 1), lados):
        if math.isfinite(v):
            ax.plot([x, x], [h, v], color=color, lw=1.2, gid=nombre, zorder=1.9)
            ax.plot([x], [v], "_", color=color, ms=8, gid=nombre, zorder=1.9)
        else:
            ax.plot([x], [h], ls="none", marker=_flecha(sentido), ms=48, color=color, mew=0, gid=nombre, zorder=1.9)
            ax.margins(y=0.14)  # lugar para la flecha


def paneles_comparacion(claves_y: list[str], dos_por_panel: bool) -> list[list[str]]:
    """Qué parámetros van en cada panel: uno por panel o, de a dos, el segundo en el eje derecho."""
    if dos_por_panel:
        return [claves_y[i:i + 2] for i in range(0, len(claves_y), 2)]
    return [[k] for k in claves_y]


def tabla_comparacion(puntos: list[PuntoComparacion], claves_y: list[str], x_titulo: str,
                      barras_irr: bool) -> tuple[list[str], list]:
    """Los datos del gráfico de «Otras comparaciones», para un .csv: serie, muestra, x y cada
    parámetro con su unidad; con las barras de H_irr, también su mínimo y su máximo."""
    cab = ["serie", "muestra", x_titulo]
    cols = [[p.serie for p in puntos], [p.muestra for p in puntos], [p.x for p in puntos]]
    for k in claves_y:
        unidades = sorted({unidad_de(k, p.unidad) for p in puntos} - {""})
        cab.append(nombre_archivo(k) + (f" ({' / '.join(unidades)})" if unidades else ""))
        cols.append([p.params.get(k, math.nan) for p in puntos])
        if k == "h_irr" and barras_irr:
            rangos = [rango_h_irr(p.params) for p in puntos]
            cab += ["H_irr con la tolerancia al doble o a la mitad: mínimo (Oe)", "máximo (Oe)"]
            cols += [[r[0] for r in rangos], [r[1] for r in rangos]]
    return cab, cols


def dibujar_comparacion(fig: Figure, puntos: list[PuntoComparacion], claves_y: list[str], x_titulo: str,
                        etiquetas_x: list[str] | None, dos_por_panel: bool, eje_arriba: tuple | None,
                        barras_irr: bool) -> None:
    """Parámetros de las muestras contra el eje horizontal elegido: un panel por parámetro, o de a dos
    (el segundo en el eje vertical derecho, con cuadrados y línea discontinua). Una serie por pestaña
    (color). `etiquetas_x`: nombres de las muestras si el eje horizontal es el orden. `eje_arriba`:
    (título, a, b) para un segundo eje horizontal arriba, x' = a·x + b. `barras_irr`: H_irr con
    barras entre la tolerancia al doble y a la mitad (`rango_h_irr`)."""
    fig.clear()
    grupos = paneles_comparacion(claves_y, dos_por_panel)
    ejes = fig.subplots(len(grupos), 1, sharex=True, squeeze=False)[:, 0]
    series = list(dict.fromkeys(p.serie for p in puntos))
    for ax, grupo in zip(ejes, grupos):
        destinos = [ax]
        if len(grupo) == 2:
            derecho = ax.twinx()
            derecho._gemelo = True
            ax._gemelo_de = derecho
            destinos.append(derecho)
        for d, k, estilo in zip(destinos, grupo, ESTILOS_EJE):
            simbolo = SIMBOLOS_PARAMETRO.get(k, nombre_parametro(k))
            for color, serie in zip(COLORES_SERIE, series):
                pts = sorted(((p.x, p.params[k], p) for p in puntos if p.serie == serie and math.isfinite(p.x)
                              and math.isfinite(p.params.get(k, math.nan))), key=lambda q: q[0])
                if not pts:
                    continue
                nombre = f"{serie}: {nombre_parametro(k)}"
                xs, ys = [q[0] for q in pts], [q[1] for q in pts]
                d.plot(xs, ys, estilo, color=color, mfc="white", lw=1.2, gid=nombre,
                       label=f"{serie}, {simbolo}" if len(series) > 1 or len(grupo) > 1 else None)
                if k == "h_irr" and barras_irr:
                    for x, _, p in pts:
                        _barra_h_irr(d, x, p.params, color, nombre)
            unidades = sorted({unidad_de(k, p.unidad) for p in puntos} - {""})
            d.set_ylabel(simbolo + (f" ({' / '.join(unidades)})" if unidades else ""))
        manijas = sum((d.get_legend_handles_labels()[0] for d in destinos), [])
        if manijas:
            ax.legend(frameon=False, fontsize=9, loc="best")
    if etiquetas_x:
        ejes[-1].set_xticks(range(len(etiquetas_x)), etiquetas_x, rotation=30, ha="right")
    else:
        ejes[-1].set_xlabel(x_titulo)
    if eje_arriba is not None:
        titulo, a, b = eje_arriba
        if a:
            arriba = ejes[0].secondary_xaxis("top", functions=(lambda x: a * x + b, lambda y: (y - b) / a))
            arriba.set_xlabel(titulo)
            ejes[0]._eje_arriba = arriba
