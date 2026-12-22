"""Cálculos para difractogramas de rayos X (DRX o XRD) de polvo. Funciones puras, sin ventana.

Cadena de trabajo (cada paso recibe datos y devuelve datos nuevos):

    leer(ruta)                        -> Medicion   (.raw de Bruker RAW1.01 o texto)
    buscar_picos(medicion, k)         -> Picos      (detección + ajuste)
    reflexiones_fase(fase, medicion)  -> FaseXRD    (líneas calculadas de un .cif)
    indexar(picos, fases, tolerancia) -> Indexado   (hkl de cada pico)
    sugerir(picos, biblioteca, ...)   -> Sugerencias (qué fases explican los picos)

La metodología está explicada en README.md. El .cif se lee con cristal.py.
"""

from __future__ import annotations

import csv
import math
import re
import struct
from pathlib import Path
from typing import NamedTuple

import numpy as np
from matplotlib.figure import Figure
from matplotlib.mathtext import MathTextParser
from matplotlib.offsetbox import AnnotationBbox, TextArea, VPacker
from scipy.linalg import solveh_banded
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import curve_fit, least_squares
from scipy.signal import find_peaks, savgol_filter
from scipy.special import expit

import cristal as cr

# Detección de picos
K_DEFECTO = 6.0  # prominencia mínima, en veces el ruido de conteo
SUAVIZADO = 0.10  # σ del suavizado gaussiano, en ° 2θ (solo para detectar)
SUAVIDAD_FONDO = 6.0  # ° 2θ: el fondo no sigue nada más angosto que esto
ANCHO_MIN, ANCHO_MAX = 0.1, 2.0  # ancho admitido de un pico, en ° 2θ
K_DERIVADA = 4.0  # umbral de la segunda derivada (picos dobles), en veces su ruido
VENTANA_DERIVADA = 0.6  # ventana de Savitzky-Golay, en ° 2θ
DIST_DOBLE = (0.25, 1.2)  # separación de un pico doble respecto del principal, en ° 2θ

# Ajuste
MARGEN_AJUSTE = 0.9  # ° 2θ a cada lado del pico
CORRIMIENTO_AJUSTE = 0.25  # lo que puede moverse un pico al ajustarlo, en ° 2θ
VECES_ERROR = 2.0  # la altura ajustada tiene que superar estas veces su error


class Criterios(NamedTuple):
    """Cuándo se acepta un pico y su ajuste. Se cambian en «Criterios del ajuste…»."""
    corrimiento: float = CORRIMIENTO_AJUSTE  # ° 2θ que puede alejarse el centro del máximo
    ancho_min: float = ANCHO_MIN  # FWHM mínimo, ° 2θ (también al detectar)
    ancho_max: float = ANCHO_MAX  # FWHM máximo, ° 2θ (también al detectar)
    veces_error: float = VECES_ERROR  # la altura tiene que ser mayor que estas veces su error

# Indexado
TOLERANCIA_DEFECTO = 1.0  # % en d
COINCIDENCIA = 0.3  # % en d respecto del corrimiento común de la fase
ERROR_CERO = 0.05  # ° 2θ: error de cero/altura admitido (pesa a ángulos bajos)
PICOS_POR_EJE = 2  # picos de más que hay que explicar para correr a y c por separado
INTENSIDAD_MIN = 1.0  # % de la línea más intensa: las más débiles no se usan para indexar
INTENSIDAD_DEBIL = 5.0  # %
MAX_RONDAS = 4  # fases distintas que se buscan en una mezcla

COLORES = ("#0000ff", "#ff00ff", "#008000", "#ff8c00", "#800080", "#008080", "#a52a2a", "#000000")
COLORES_FASE = ("#d62728", "#1f77b4", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#17becf")


# ------------------------------------------------------------- lectura


class Radiacion(NamedTuple):
    """Longitudes de onda del tubo."""
    ka1: float  # Å
    ka2: float  # Å
    relacion: float  # intensidad Kα2/Kα1
    origen: str  # de dónde salió el dato


COBRE = Radiacion(1.5406, 1.54439, 0.5, "Cu, por defecto")


class Medicion(NamedTuple):
    """Un difractograma con sus datos y los métodos elegidos."""
    ruta: Path
    x: np.ndarray  # 2θ, °
    y: np.ndarray  # cuentas
    radiacion: Radiacion
    datos: tuple[tuple[str, str], ...]  # metadata: (nombre, valor)
    avisos: tuple[str, ...] = ()
    suavidad: float = SUAVIDAD_FONDO  # del fondo, en ° 2θ
    metodo_fondo: str = "arPLS"  # de METODOS_FONDO
    metodo_picos: str = "pseudo-Voigt"  # de METODOS_PICOS
    criterios: Criterios = Criterios()

    @property
    def nombre(self) -> str:
        return self.ruta.stem


def _coma(v: float, dec: int) -> str:
    """Número con coma decimal."""
    return f"{v:.{dec}f}".replace(".", ",")


def leer_raw(ruta: str | Path) -> Medicion:
    """Archivo binario de Bruker, versión RAW1.01 (la que exporta el equipo)."""
    ruta = Path(ruta)
    b = ruta.read_bytes()
    if b[:7] != b"RAW1.01":
        version = b[:7].decode("latin1", "replace").strip("\0 ")
        raise ValueError(f"Solo se lee la versión RAW1.01 y este archivo es «{version}». "
                         "Exportalo desde el programa del equipo como RAW1 o como texto (.xy).")
    if len(b) < 1016:
        raise ValueError("El .raw está incompleto: no llega a tener el encabezado.")

    def num(pos, formato):
        return struct.unpack_from("<" + formato, b, pos)[0]

    def texto(pos, largo):
        return b[pos:pos + largo].split(b"\0")[0].decode("latin1").strip()

    rangos, encabezado, n = num(12, "I"), num(712, "I"), num(716, "I")
    inicio, paso, extra = num(728, "d"), num(888, "d"), num(968, "I")
    pos = 712 + encabezado + extra
    if n == 0 or paso <= 0 or pos + 4 * n > len(b):
        raise ValueError("El .raw está incompleto o dañado: faltan puntos.")
    y = np.frombuffer(b, "<f4", n, pos).astype(float)
    x = inicio + paso * np.arange(n)

    ka1, ka2, rel = num(624, "d"), num(632, "d"), num(648, "d")
    anodo = texto(608, 4)
    valida = 0.1 < ka1 < 5 and 0.1 < ka2 < 5 and 0 <= rel <= 1
    radiacion = (Radiacion(ka1, ka2, rel, f"{anodo or 'ánodo sin declarar'}, leída del .raw")
                 if valida else COBRE)
    datos = (
        ("Archivo", ruta.name),
        ("Formato", "Bruker RAW1.01"),
        ("Muestra (identificador del equipo)", texto(326, 60) or "(vacío)"),
        ("Comentario", texto(386, 160) or "(vacío)"),
        ("Fecha (como figura en el archivo)", texto(16, 10)),
        ("Hora", texto(26, 10)),
        ("Operador", texto(36, 72)),
        ("Sitio", texto(108, 218)),
        ("Ánodo", anodo),
        ("Longitud de onda Kα1 (Å)", _coma(ka1, 5)),
        ("Longitud de onda Kα2 (Å)", _coma(ka2, 5)),
        ("Longitud de onda Kα media (Å)", _coma(num(616, "d"), 5)),
        ("Longitud de onda Kβ (Å)", _coma(num(640, "d"), 5)),
        ("Relación de intensidad Kα2/Kα1", _coma(rel, 2)),
        ("Tensión del tubo (kV)", str(num(936, "I"))),
        ("Corriente del tubo (mA)", str(num(940, "I"))),
        ("2θ inicial (°)", _coma(x[0], 4)),
        ("2θ final (°)", _coma(x[-1], 4)),
        ("Paso (° 2θ)", _coma(paso, 5)),
        ("Cantidad de puntos", str(n)),
        ("Tiempo por paso declarado (s)", _coma(num(904, "f"), 1)),
        ("Radio del goniómetro (mm)", _coma(num(564, "f"), 1)),
        ("Rendija de divergencia (°)", _coma(num(568, "f"), 2)),
        ("Intensidad mínima / máxima (cuentas)", f"{y.min():.0f} / {y.max():.0f}"),
    )
    avisos = (() if valida else ("El .raw no trae una longitud de onda válida: se usa Cu.",)) + (
        (f"El archivo tiene {rangos} rangos de medición: se muestra solo el primero.",)
        if rangos > 1 else ())
    return Medicion(ruta, x, y, radiacion, datos, avisos)


def _numeros(linea: str) -> list[float] | None:
    """Números de una línea de datos; acepta coma decimal (10,5 200) y coma separadora."""
    if "," in linea and "." not in linea and len(re.split(r"[\s;]+", linea.strip())) >= 2:
        linea = linea.replace(",", ".")
    try:
        return [float(p) for p in re.split(r"[\s;,]+", linea.strip()) if p]
    except ValueError:
        return None


def leer_texto(ruta: str | Path) -> Medicion:
    """Texto de dos columnas (2θ, intensidad); ignora encabezados y comentarios."""
    ruta = Path(ruta)
    lineas = ruta.read_text(encoding="utf-8", errors="replace").splitlines()
    filas = [f[:2] for f in map(_numeros, lineas) if f and len(f) >= 2]
    if len(filas) < 20:
        raise ValueError("No se encontraron dos columnas de números (2θ e intensidad).")
    x, y = np.array(filas, float).T
    if np.any(np.diff(x) <= 0):
        raise ValueError("La primera columna (2θ) no es creciente.")
    encabezado = tuple(
        (c.strip(), v.strip()) for c, _, v in
        (l.lstrip("# ").partition(":") for l in lineas if l.startswith("#")) if v.strip())
    datos = (("Archivo", ruta.name), ("Formato", "texto, dos columnas"),
             ("2θ inicial (°)", _coma(x[0], 4)), ("2θ final (°)", _coma(x[-1], 4)),
             ("Cantidad de puntos", str(len(x)))) + encabezado
    return Medicion(ruta, x, y, COBRE, datos,
                    ("El archivo de texto no trae la longitud de onda: se usa Cu.",))


def leer(ruta: str | Path) -> Medicion:
    """Abre un .raw o un archivo de texto."""
    return leer_raw(ruta) if Path(ruta).suffix.lower() == ".raw" else leer_texto(ruta)


def texto_xy(m: Medicion) -> str:
    """Contenido del .xy exportado: metadata como comentarios y dos columnas."""
    cabeza = ["# INFORMACION TECNICA DEL DIFRACTOGRAMA"]
    cabeza += [f"# {n} : {v}" for n, v in m.datos]
    cabeza += ["# " + "-" * 50, "# Pos.[2Th]   Intensity"]
    return "\n".join(cabeza + [f"{a:10.5f} {b:12.2f}" for a, b in zip(m.x, m.y)]) + "\n"


# ------------------------------------------------------ d, 2θ, doblete


def d_de_2theta(dos_theta, onda: float):
    """Ley de Bragg: d = λ / (2 sen θ)."""
    return onda / (2 * np.sin(np.radians(np.asarray(dos_theta) / 2)))


def dos_theta_de_d(d, onda: float):
    """Ley de Bragg al revés: 2θ = 2 · arcsen(λ / 2d)."""
    return 2 * np.degrees(np.arcsin(onda / (2 * np.asarray(d))))


def posicion_ka2(dos_theta, rad: Radiacion):
    """2θ donde aparece la línea Kα2 del pico cuya Kα1 está en `dos_theta`."""
    s = np.sin(np.radians(np.asarray(dos_theta) / 2)) * rad.ka2 / rad.ka1
    return 2 * np.degrees(np.arcsin(np.clip(s, -1, 1)))


# ------------------------------------------------------ fondo y detección


def lambda_fondo(m: Medicion) -> float:
    """Peso de la suavidad: λ = (L / 2π·paso)⁴."""
    return (m.suavidad / float(np.median(np.diff(m.x))) / (2 * math.pi)) ** 4


def pasos_fondo(m: Medicion):
    """Fondo arPLS (mínimos cuadrados penalizados con pesos asimétricos; Baek et al., 2015).

    Busca la curva z que minimiza Σ w·(y − z)² + λ·Σ (z'')². Los puntos que sobresalen de
    la curva más que el ruido (los picos) pierden peso en cada vuelta, así que el fondo pasa
    por el medio del ruido y no por debajo. Entrega (z, w) de cada vuelta; la última es el fondo.
    """
    y, n = m.y, len(m.y)
    lam = lambda_fondo(m)
    banda, d = np.zeros((3, n)), (1.0, -2.0, 1.0)
    for i in range(3):
        for j in range(i, 3):
            banda[2 - (j - i), j:n - 2 + j] += lam * d[i] * d[j]
    w = np.ones(n)
    for _ in range(50):
        a = banda.copy()
        a[2] += w
        z = solveh_banded(a, w * y)
        resto = y - z
        neg = resto[resto < 0]
        if len(neg) < 2 or neg.std() == 0:
            yield z, w
            return
        nuevo = expit(-np.clip(2 * (resto - (2 * neg.std() - neg.mean())) / neg.std(), -500, 500))
        listo = np.linalg.norm(nuevo - w) < 1e-3 * np.linalg.norm(w)
        yield z, nuevo
        w = nuevo
        if listo:
            return


def calcular_fondo(m: Medicion) -> np.ndarray:
    """Fondo con el método elegido."""
    return METODOS_FONDO[m.metodo_fondo](m)


def fondo_arpls(m: Medicion) -> np.ndarray:
    """El fondo: la última vuelta de pasos_fondo."""
    z = m.y
    for z, _ in pasos_fondo(m):
        pass
    return z


# Para agregar un método: una función Medicion -> fondo, y su explicación en metodologia.py
METODOS_FONDO = {"arPLS": fondo_arpls}


class Senal(NamedTuple):
    """Datos suavizados, fondo y señal/ruido de cada punto."""
    suave: np.ndarray
    fondo: np.ndarray
    relacion: np.ndarray  # (suave − fondo) / ruido


def calcular_senal(m: Medicion) -> Senal:
    """Señal sobre ruido. El ruido de conteo es √N, reducido por el suavizado."""
    paso = float(np.median(np.diff(m.x)))
    s = max(SUAVIZADO / paso, 0.8)
    suave = gaussian_filter1d(m.y, s)
    ruido = np.sqrt(np.maximum(suave, 1.0) / max(2 * math.sqrt(math.pi) * s, 1.0))
    fondo = calcular_fondo(m)
    return Senal(suave, fondo, (suave - fondo) / ruido)


def _dobles(m: Medicion, principales: np.ndarray) -> np.ndarray:
    """Picos escondidos al costado de otro: mínimos marcados de la segunda derivada."""
    if len(principales) == 0:
        return np.array([])
    paso = float(np.median(np.diff(m.x)))
    w = max(int(VENTANA_DERIVADA / paso) | 1, 7)
    if w >= len(m.x):
        return np.array([])
    curv = -savgol_filter(m.y, w, 2, deriv=2)
    impulso = np.zeros(4 * w + 1)
    impulso[2 * w] = 1
    ganancia = math.sqrt(float((savgol_filter(impulso, w, 2, deriv=2) ** 2).sum()))
    ruido = np.sqrt(np.maximum(gaussian_filter1d(m.y, w / 4), 1.0)) * ganancia
    ind, _ = find_peaks(curv / ruido, height=K_DERIVADA, prominence=K_DERIVADA)
    aceptados = []
    for t in m.x[ind]:
        dist = t - principales
        cerca = principales[int(np.argmin(np.abs(dist)))]
        if not DIST_DOBLE[0] <= abs(t - cerca) <= DIST_DOBLE[1]:
            continue
        # La Kα2 del pico principal no es otro pico
        if abs(t - float(posicion_ka2(cerca, m.radiacion))) < 0.1:
            continue
        aceptados.append(t)
    return np.array(aceptados)


def principales(m: Medicion, s: Senal, k: float) -> np.ndarray:
    """Índices de los máximos con prominencia ≥ k y ancho admitido."""
    paso = float(np.median(np.diff(m.x)))
    cr = m.criterios
    return find_peaks(s.relacion, prominence=k, width=(cr.ancho_min / paso, cr.ancho_max / paso))[0]


def detectar(m: Medicion, k: float = K_DEFECTO) -> np.ndarray:
    """Posiciones 2θ aproximadas de los picos (antes del ajuste)."""
    pos = m.x[principales(m, calcular_senal(m), k)]
    return np.sort(np.concatenate([pos, _dobles(m, pos)]))


# ------------------------------------------------------------- ajuste


class Pico(NamedTuple):
    """Un pico medido."""
    dos_theta: float  # ° (Kα1)
    err_dos_theta: float
    d: float  # Å
    altura: float  # cuentas sobre el fondo (Kα1)
    area: float  # cuentas·° (Kα1 + Kα2)
    err_area: float
    fwhm: float  # °, ancho total a media altura (incluye el del equipo)
    err_fwhm: float
    eta: float  # 0 = Gauss, 1 = Lorentz
    senal: float  # veces el ruido
    origen: str  # "automático" o "manual"
    ajustado: bool
    base: float = 0.0  # corrección local del fondo en dos_theta, cuentas
    pendiente: float = 0.0  # y su pendiente, cuentas/°
    motivo: str = ""  # si no se aceptó el ajuste: qué criterio falló, con los valores
    prueba: tuple = ()  # el ajuste rechazado: (centro, altura, FWHM, η, base, pendiente)


def pseudo_voigt(x, x0, altura, fwhm, eta):
    """η·Lorentz + (1 − η)·Gauss, las dos con el mismo ancho y altura 1."""
    u = ((x - x0) / fwhm) ** 2
    return altura * (eta / (1 + 4 * u) + (1 - eta) * np.exp(-4 * math.log(2) * u))


def _area_unitaria(fwhm, eta):
    """Área de una pseudo-Voigt de altura 1."""
    return fwhm * (eta * math.pi / 2 + (1 - eta) * math.sqrt(math.pi / (4 * math.log(2))))


def perfil(x, pico: Pico, rad: Radiacion):
    """Pico completo: Kα1 + Kα2."""
    return (pseudo_voigt(x, pico.dos_theta, pico.altura, pico.fwhm, pico.eta)
            + pseudo_voigt(x, posicion_ka2(pico.dos_theta, rad), rad.relacion * pico.altura,
                           pico.fwhm, pico.eta))


def _sin_ajuste(m: Medicion, s: Senal, t: float, origen: str) -> Pico:
    """Pico medido directamente sobre los datos suavizados."""
    i = int(np.argmin(np.abs(m.x - t)))
    neta = s.suave - s.fondo
    alt = max(float(neta[i]), 1e-9)
    a = b = i
    while a > 0 and neta[a] > alt / 2:
        a -= 1
    while b < len(neta) - 1 and neta[b] > alt / 2:
        b += 1
    ancho = float(min(max(m.x[b] - m.x[a], m.criterios.ancho_min), m.criterios.ancho_max))
    return Pico(float(m.x[i]), math.nan, float(d_de_2theta(m.x[i], m.radiacion.ka1)), alt,
                alt * _area_unitaria(ancho, 0.5), math.nan, ancho, math.nan, 0.5,
                float(s.relacion[i]), origen, False)


def grupos_de_ajuste(pos: list[float], dist: float = 2 * MARGEN_AJUSTE) -> list[list[int]]:
    """Índices de picos consecutivos que se solapan y hay que ajustar juntos."""
    grupos: list[list[int]] = []
    for i, p in enumerate(pos):
        if grupos and p - pos[i - 1] < dist:
            grupos[-1].append(i)
        else:
            grupos.append([i])
    return grupos


def _ajustar_grupo(m: Medicion, s: Senal, pos: list[float], origenes: list[str]) -> list[Pico]:
    """Ajusta juntos los picos que se solapan: fondo + recta + una pseudo-Voigt (Kα1 + Kα2) por pico."""
    crudos = [_sin_ajuste(m, s, t, o) for t, o in zip(pos, origenes)]
    zona = (m.x >= pos[0] - MARGEN_AJUSTE) & (m.x <= pos[-1] + MARGEN_AJUSTE)
    x, y, fondo = m.x[zona], m.y[zona], s.fondo[zona]
    if len(x) < 4 * len(pos) + 4:
        return [c._replace(motivo=f"la zona de ajuste tiene {len(x)} puntos y hacen falta al menos "
                                  f"4 · {len(pos)} picos + 4 = {4 * len(pos) + 4}") for c in crudos]
    xm = x.mean()

    def modelo(x, b0, b1, *p):
        total = fondo + b0 + b1 * (x - xm)  # fondo general + corrección local
        for x0, alt, w, eta in zip(*[iter(p)] * 4):
            total = total + pseudo_voigt(x, x0, alt, w, eta) + pseudo_voigt(
                x, posicion_ka2(x0, m.radiacion), m.radiacion.relacion * alt, w, eta)
        return total

    cr = m.criterios
    p0, inf, sup = [0.0, 0.0], [-np.inf, -np.inf], [np.inf, np.inf]
    for c in crudos:
        alt = max(c.altura / (1 + m.radiacion.relacion / 2), 1.0)
        # el ajuste puede salir del rango admitido, para poder decir que salió
        ancho0 = min(max(c.fwhm, 1.2 * cr.ancho_min, 0.45 * cr.ancho_min), 0.3 * cr.ancho_max)
        p0 += [c.dos_theta, alt, ancho0, 0.5]
        inf += [c.dos_theta - cr.corrimiento, 0.0, 0.4 * cr.ancho_min, 0.0]
        sup += [c.dos_theta + cr.corrimiento, 20 * alt + 100, cr.ancho_max, 1.0]
    try:
        p, cov = curve_fit(modelo, x, y, p0=p0, bounds=(inf, sup),
                           sigma=np.sqrt(np.maximum(y, 1.0)), absolute_sigma=True, max_nfev=400,
                           x_scale=np.maximum(np.abs(p0), 0.1))
    except RuntimeError:
        # Se repite el mismo cálculo solo para saber dónde quedó la curva al cortarse
        sig = np.sqrt(np.maximum(y, 1.0))
        q = least_squares(lambda v: (modelo(x, *v) - y) / sig, p0, bounds=(inf, sup), max_nfev=400,
                          x_scale=np.maximum(np.abs(p0), 0.1)).x
        return [c._replace(motivo="el ajuste no llegó al mínimo de la suma de (datos − curva)² / N "
                                  "después de calcular la curva 400 veces; en punteado, donde quedó",
                           prueba=tuple(float(v) for v in q[2 + 4 * i:6 + 4 * i])
                           + (float(q[0] + q[1] * (q[2 + 4 * i] - xm)), float(q[1])))
                for i, c in enumerate(crudos)]
    except (ValueError, np.linalg.LinAlgError) as e:
        return [c._replace(motivo=f"el cálculo del ajuste dio un error numérico ({type(e).__name__})")
                for c in crudos]

    picos = []
    for i, c in enumerate(crudos):
        j = 2 + 4 * i
        x0, alt, w, eta = (float(v) for v in p[j:j + 4])
        cv = cov[j:j + 4, j:j + 4]
        ex, ea, ew = (math.sqrt(abs(float(cv[q, q]))) for q in range(3))
        base, pendiente = float(p[0] + p[1] * (x0 - xm)), float(p[1])
        motivos = _motivos(cr, c.dos_theta, x0, alt, w, ex, ea, ew)
        if motivos:
            picos.append(c._replace(motivo="; ".join(motivos),
                                    prueba=(x0, alt, w, eta, base, pendiente)))
            continue
        unidad = _area_unitaria(w, eta) * (1 + m.radiacion.relacion)
        # Propagación: área = altura · u(w, η)
        grad = np.array([0.0, unidad, alt * unidad / w,
                         alt * w * (math.pi / 2 - math.sqrt(math.pi / (4 * math.log(2))))
                         * (1 + m.radiacion.relacion)])
        picos.append(Pico(x0, ex, float(d_de_2theta(x0, m.radiacion.ka1)), alt, alt * unidad,
                          math.sqrt(max(float(grad @ cv @ grad), 0.0)), w, ew, eta,
                          c.senal, c.origen, True, base, pendiente))
    return picos


def _motivos(cr: Criterios, maximo, x0, alt, w, ex, ea, ew) -> list[str]:
    """Los criterios que no cumple un ajuste, cada uno con sus valores. Vacía = se acepta."""
    motivos = []
    if abs(x0 - maximo) > 0.98 * cr.corrimiento:
        motivos.append(f"el centro quedó en {_coma(x0, 3)}°, a {_coma(abs(x0 - maximo), 3)}° del máximo "
                       f"de los datos ({_coma(maximo, 3)}°): llegó al límite de ±{_g(cr.corrimiento)}°")
    if w <= cr.ancho_min:
        motivos.append(f"FWHM = {_coma(w, 3)}°, menor que el mínimo admitido de {_g(cr.ancho_min)}°")
    elif w >= 0.98 * cr.ancho_max:
        motivos.append(f"FWHM = {_coma(w, 3)}°, llegó al máximo admitido de {_g(cr.ancho_max)}°")
    if not np.isfinite([ex, ea, ew]).all():
        motivos.append("no se pudo calcular el error de posición, altura o ancho: la curva casi no "
                       "cambia al mover ese valor")
    elif alt <= cr.veces_error * ea:
        motivos.append(f"altura A = {alt:.0f} ± {ea:.0f} cuentas: menor que {_g(cr.veces_error)} × error "
                       f"= {cr.veces_error * ea:.0f}, no se distingue de 0")
    return motivos


def _g(v: float) -> str:
    """Número sin ceros de más, con coma decimal."""
    return f"{v:g}".replace(".", ",")


def texto_criterios(cr: Criterios) -> str:
    """Los criterios en una línea, para la metadata y «¿Cómo se hizo?»."""
    return (f"centro a menos de {_g(cr.corrimiento)}° del máximo; FWHM entre {_g(cr.ancho_min)} y "
            f"{_g(cr.ancho_max)}°; altura mayor que {_g(cr.veces_error)} × su error")


# Para agregar un método: una función con los mismos argumentos que _ajustar_grupo
METODOS_PICOS = {"pseudo-Voigt": _ajustar_grupo}


def ajustar(m: Medicion, posiciones, origenes=None) -> tuple[Pico, ...]:
    """Ajusta los picos que están en `posiciones` (°); los solapados, juntos."""
    posiciones = [float(p) for p in posiciones]
    origenes = list(origenes or ["automático"] * len(posiciones))
    orden = np.argsort(posiciones)
    pos, ori = [posiciones[i] for i in orden], [origenes[i] for i in orden]
    s = calcular_senal(m)
    picos = [p for g in grupos_de_ajuste(pos)
             for p in METODOS_PICOS[m.metodo_picos](m, s, [pos[i] for i in g], [ori[i] for i in g])]
    return tuple(sorted(picos, key=lambda p: p.dos_theta))


def buscar_picos(m: Medicion, k: float = K_DEFECTO) -> tuple[Pico, ...]:
    """Detecta y ajusta todos los picos."""
    return ajustar(m, detectar(m, k))


def agregar_pico(m: Medicion, picos: tuple[Pico, ...], t: float,
                 busqueda: float = 0.3) -> tuple[Pico, ...]:
    """Agrega a mano el máximo más cercano a `t` y vuelve a ajustar a sus vecinos."""
    s = calcular_senal(m)
    zona = np.flatnonzero(np.abs(m.x - t) <= busqueda)
    if len(zona) == 0:
        return picos
    nuevo = float(m.x[zona[int(np.argmax((s.suave - s.fondo)[zona]))]])
    if any(abs(p.dos_theta - nuevo) < 0.12 for p in picos):
        return picos
    return ajustar(m, [p.dos_theta for p in picos] + [nuevo],
                   [p.origen for p in picos] + ["manual"])


def quitar_pico(m: Medicion, picos: tuple[Pico, ...], i: int) -> tuple[Pico, ...]:
    """Saca un pico y vuelve a ajustar los demás."""
    quedan = picos[:i] + picos[i + 1:]
    return ajustar(m, [p.dos_theta for p in quedan], [p.origen for p in quedan])


# ------------------------------------------------- líneas de cada fase


class FaseXRD(NamedTuple):
    """Una ficha con sus líneas de polvo."""
    fase: cr.Fase
    d: np.ndarray  # Å, de mayor a menor
    dos_theta: np.ndarray  # °
    intensidad: np.ndarray  # % de la línea más intensa
    multiplicidad: np.ndarray
    hkl: tuple[str, ...]
    parte_c: np.ndarray | None = None  # cuánto depende cada d del eje c (0 a 1); ver parte_del_eje_c


def texto_hkl(h) -> str:
    """Escribe un hkl: «311», o «1 0 10» si hay índices negativos o de dos cifras."""
    h = [int(v) for v in h]
    return ("" if all(0 <= v < 10 for v in h) else " ").join(str(v) for v in h)


def _clave_hkl(h) -> tuple:
    """Orden para elegir la escritura más simple de un hkl."""
    return (sum(v >= 0 for v in h), tuple(h))


def _representante(h, rotaciones: np.ndarray) -> tuple[int, ...]:
    """De los hkl equivalentes por simetría, el de escritura más simple (311 y no -1 3 1)."""
    eq = np.vstack([np.einsum("j,njk->nk", h, rotaciones), -np.einsum("j,njk->nk", h, rotaciones)])
    return max((tuple(int(v) for v in e) for e in eq), key=_clave_hkl)


def lorentz_polarizacion(dos_theta):
    """(1 + cos²2θ) / (sen²θ · cosθ), geometría de polvo sin monocromador."""
    t = np.radians(np.asarray(dos_theta) / 2)
    return (1 + np.cos(2 * t) ** 2) / (np.sin(t) ** 2 * np.cos(t))


def un_eje_distinto(celda) -> bool:
    """True si la celda es hexagonal, trigonal o tetragonal: a = b y un eje c distinto."""
    a, b, c, al, be, ga = celda
    return (abs(a - b) < 1e-3 * a and abs(a - c) > 1e-3 * a and abs(al - 90) < 0.01
            and abs(be - 90) < 0.01 and min(abs(ga - 90), abs(ga - 120)) < 0.01)


def parte_del_eje_c(hkl: np.ndarray, d: np.ndarray, c: float) -> np.ndarray:
    """Cuánto depende cada distancia d del eje c: 0 = nada (110), 1 = solo de c (003).

    En una celda con un eje distinto, 1/d² = (parte de a) + l²/c². Esto es (l²/c²) / (1/d²).
    """
    return (hkl[:, 2] * d / c) ** 2


def reflexiones_fase(fase: cr.Fase, onda: float, desde: float = 5.0,
                     hasta: float = 90.0) -> FaseXRD:
    """Líneas de polvo de la fase: junta los hkl con el mismo d y calcula su intensidad."""
    r = cr.reflexiones(fase, 2 * math.sin(math.radians(hasta / 2)) / onda)
    if len(r.d) == 0:
        raise ValueError("La fase no tiene reflexiones en el rango medido.")
    orden = np.argsort(-r.d)
    d, f2, h = r.d[orden], r.f2[orden], r.h3[orden] // 3
    cortes = np.flatnonzero(np.abs(np.diff(d)) / d[1:] > 1e-5) + 1
    grupos = np.split(np.arange(len(d)), cortes)
    dg = np.array([d[g].mean() for g in grupos])
    tt = dos_theta_de_d(dg, onda)
    inten = np.array([f2[g].sum() for g in grupos]) * lorentz_polarizacion(tt)
    hkl = tuple("/".join(texto_hkl(v) for v in sorted(
        {_representante(h[i], fase.rotaciones) for i in g}, key=_clave_hkl, reverse=True))
        for g in grupos)
    parte_c = None
    if un_eje_distinto(fase.celda):
        todas = parte_del_eje_c(h, d, fase.celda[2])
        parte_c = np.array([np.average(todas[g], weights=f2[g] + 1e-9) for g in grupos])
    v = tt >= desde
    if not v.any():
        raise ValueError("La fase no tiene reflexiones en el rango medido.")
    return FaseXRD(fase, dg[v], tt[v], 100 * inten[v] / inten[v].max(),
                   np.array([len(g) for g in grupos])[v],
                   tuple(t for t, ok in zip(hkl, v) if ok),
                   None if parte_c is None else parte_c[v])


def cargar_fase(ruta: str | Path, m: Medicion) -> FaseXRD:
    """Lee una ficha y calcula sus líneas en el rango medido."""
    return reflexiones_fase(cr.leer_cif(ruta), m.radiacion.ka1, float(m.x[0]), float(m.x[-1]))


def cargar_biblioteca(carpeta: str | Path, m: Medicion
                      ) -> tuple[tuple[FaseXRD, ...], tuple[str, ...]]:
    """Todas las fases de la carpeta y los mensajes de las que no se pudieron leer."""
    fases, errores = [], []
    for ruta in sorted(Path(carpeta).rglob("*.cif")):
        try:
            fases.append(cargar_fase(ruta, m))
        except Exception as e:  # noqa: BLE001  (un .cif malo no frena a los demás)
            errores.append(f"{ruta.name}: {e}")
    return tuple(fases), tuple(errores)


# ------------------------------------------------------------ indexado


class Asignacion(NamedTuple):
    """El plano que le tocó a un pico."""
    fase: int  # posición en la lista de fases
    linea: int  # posición en las líneas de la fase
    diferencia: float  # % de d medido respecto de la ficha
    dudoso: str  # motivo, o "" si está bien
    obs_calc: float  # intensidad medida / calculada (1 = la esperada)


class Corrimiento(NamedTuple):
    """Cuánto más grande (+) o más chica (−) es la red real que la de la ficha, en %."""
    a: float
    c: float  # igual a `a`, salvo que los ejes se hayan corrido por separado


class CeldaMedida(NamedTuple):
    """Parámetros de red calculados con los picos asignados."""
    valores: tuple[tuple[str, float, float | None], ...]  # (nombre, Å, error o None)
    picos: int


class ResumenFase(NamedTuple):
    """Cómo le fue a una fase con todos los picos."""
    corrimiento: Corrimiento
    explicados: int
    cobertura: float  # parte de la intensidad calculada que aparece, 0 a 1
    faltan: tuple[str, ...]  # líneas intensas que no aparecen
    celda: CeldaMedida | None = None


class Indexado(NamedTuple):
    """Resultado de comparar los picos con las fases."""
    asignaciones: tuple[Asignacion | None, ...]  # una por pico
    otros: tuple[str, ...]  # otros candidatos de cada pico
    resumen: tuple[ResumenFase, ...]  # uno por fase


def _ventana(dos_theta: np.ndarray) -> np.ndarray:
    """Diferencia admitida en d (%) respecto del corrimiento común.

    COINCIDENCIA más lo que produce un error de ERROR_CERO en 2θ: Δd/d = cotg θ · Δθ.
    """
    t = np.radians(dos_theta / 2)
    return COINCIDENCIA + 100 * np.radians(ERROR_CERO / 2) / np.tan(t)


def texto_corrimiento(c: Corrimiento) -> str:
    """P. ej. «0,55 %», o «a −0,25 %, c −1,00 %»."""
    if c.a == c.c:
        return f"{_coma(c.a, 2)} %"
    return f"a {_coma(c.a, 2)} %, c {_coma(c.c, 2)} %"


def texto_celda_medida(m: CeldaMedida | None) -> str:
    """P. ej. «a = 3,114 ± 0,001 Å, c = 22,57 ± 0,02 Å»."""
    if m is None:
        return ""
    partes = []
    for nombre, v, e in m.valores:
        partes.append(f"{nombre} = {_coma(v, 3)}" + (f" ± {_coma(max(e, 0.001), 3)}" if e is not None
                                                    else "") + " Å")
    return ", ".join(partes)


def correr(f: FaseXRD, c: Corrimiento) -> np.ndarray:
    """Cuánto cambia la d de cada línea de la ficha (%) con ese corrimiento de los ejes.

    Con un solo corrimiento, todas cambian lo mismo. Con a y c por separado, cada línea cambia
    según cuánto depende de c (w):  1/d'² = [ (1 − w)/(1 + a)² + w/(1 + c)² ] / d².
    """
    if f.parte_c is None or c.a == c.c:
        return np.full(len(f.d), float(c.a))
    w = f.parte_c
    return 100 * (((1 - w) / (1 + c.a / 100) ** 2 + w / (1 + c.c / 100) ** 2) ** -0.5 - 1)


def _diferencias(picos, f: FaseXRD) -> np.ndarray:
    """% de d medido respecto de cada línea de la ficha; (picos, líneas)."""
    return 100 * (np.array([p.d for p in picos])[:, None] / f.d[None, :] - 1)


def _mejor(opciones: list[Corrimiento], valores: np.ndarray) -> int:
    """El de mayor puntaje; entre los que empatan, el que menos corre la red."""
    iguales = np.flatnonzero(valores >= valores.max() - 1e-9)
    return int(min(iguales, key=lambda i: (max(abs(opciones[i].a), abs(opciones[i].c)),
                                           abs(opciones[i].a - opciones[i].c))))


def corrimiento_comun(picos, f: FaseXRD, tolerancia: float, usar=None) -> Corrimiento:
    """Corrimiento de la red (%) que hace coincidir más intensidad de la fase con los picos.

    1. Se prueba correr toda la red por igual, entre −tolerancia y +tolerancia.
    2. Si la celda tiene un eje distinto (hexagonal, trigonal, tetragonal) se prueba también
       correr a y c por separado. Se acepta solo si explica al menos PICOS_POR_EJE picos más:
       con más libertad siempre se coincide mejor, y eso solo no dice nada.
    """
    if not picos:
        return Corrimiento(0.0, 0.0)
    dif = _diferencias(picos, f)
    vent = _ventana(np.array([p.dos_theta for p in picos]))[:, None]
    fila = np.ones(len(picos), bool) if usar is None else np.asarray(usar)
    peso = np.sqrt(f.intensidad) * (f.intensidad >= INTENSIDAD_MIN)
    alcance = (np.abs(dif) <= tolerancia + 0.1 + vent).any(axis=0) & (peso > 0)  # las demás no llegan
    dif, peso = dif[:, alcance], peso[alcance]

    def probar(opciones):
        """(mejor opción, su puntaje, picos que explica)"""
        valores, explicados = [], []
        for c in opciones:
            lejos = np.abs(dif - correr(f, c)[alcance]) / vent
            cerca = np.clip(1 - lejos, 0, None) * fila[:, None]
            valores.append(float((cerca.max(axis=0) * peso).sum()) if dif.size else 0.0)
            explicados.append(int(((lejos <= 1).any(axis=1) & fila).sum()))
        i = _mejor(opciones, np.array(valores))
        return opciones[i], valores[i], explicados[i]

    def pasos(centro, ancho, paso):
        n = round(ancho / paso)
        return [v for v in (round(centro + paso * i, 4) for i in range(-n, n + 1))
                if abs(v) <= tolerancia + 1e-9]

    igual = probar([Corrimiento(v, v) for v in pasos(0.0, tolerancia, 0.05)])
    if f.parte_c is None:
        return igual[0]
    libre = probar([Corrimiento(a, c) for a in pasos(0.0, tolerancia, 0.2)
                    for c in pasos(0.0, tolerancia, 0.2)])
    libre = probar([Corrimiento(a, c) for a in pasos(libre[0].a, 0.2, 0.05)
                    for c in pasos(libre[0].c, 0.2, 0.05)])
    return libre[0] if libre[1] > igual[1] and libre[2] >= igual[2] + PICOS_POR_EJE else igual[0]


def celda_medida(picos, f: FaseXRD, asignados) -> CeldaMedida | None:
    """Parámetros de red que mejor reproducen las d de los picos asignados: [(pico, línea)].

    Cuadrados mínimos sobre (d de la ficha / d medida)² = (1 − w)·X + w·Y, con w la parte que
    depende de c. Entonces a = a_ficha / √X y c = c_ficha / √Y. Si la celda no tiene un eje
    distinto, o los picos no alcanzan para separar a de c, X = Y: toda la celda se agranda o se
    achica por igual. Los picos de ángulo alto pesan más
    (1/_ventana): el cero del equipo los afecta menos.
    """
    if not asignados:
        return None
    i, j = np.array(asignados).T
    peso = 1 / _ventana(np.array([picos[k].dos_theta for k in i]))
    y = (f.d[j] / np.array([picos[k].d for k in i])) ** 2
    M = np.ones((len(j), 1))
    if f.parte_c is not None:
        dos = np.column_stack([1 - f.parte_c[j], f.parte_c[j]])
        if np.linalg.svd(dos, compute_uv=False)[-1] > 0.1:  # hay picos que dependen de cada eje
            M = dos
    Mp = M * peso[:, None]
    x = np.linalg.lstsq(Mp, y * peso, rcond=None)[0]
    sobran = len(j) - len(x)
    err = [None] * len(x)
    if sobran:
        var = float(((Mp @ x - y * peso) ** 2).sum()) / sobran
        err = list(np.sqrt(var * np.diag(np.linalg.inv(Mp.T @ Mp))))
    a, b, cc = f.fase.celda[:3]
    lados = [("a", a, 0)] + ([] if abs(a - b) < 1e-3 * a else [("b", b, 0)]) + (
        [] if abs(a - cc) < 1e-3 * a else [("c", cc, len(x) - 1)])
    return CeldaMedida(tuple(
        (n, v / math.sqrt(x[q]), None if err[q] is None else float(v * err[q] / (2 * x[q] ** 1.5)))
        for n, v, q in lados), len(j))


def _resumen(picos, f: FaseXRD, c: Corrimiento, asignados: list[tuple[int, int]]) -> ResumenFase:
    """Cuánto de la fase aparece, qué falta y qué celda dan los picos asignados."""
    if not picos:
        return ResumenFase(c, 0, 0.0, ())
    vent = _ventana(np.array([p.dos_theta for p in picos]))[:, None]
    vista = (np.abs(_diferencias(picos, f) - correr(f, c)) <= vent).any(axis=0)
    faltan = tuple(h for h, i, v in zip(f.hkl, f.intensidad, vista) if i >= 25 and not v)
    return ResumenFase(c, len(asignados), float(f.intensidad[vista].sum() / f.intensidad.sum()),
                       faltan, celda_medida(picos, f, asignados))


def indexar(picos: tuple[Pico, ...], fases: tuple[FaseXRD, ...],
            tolerancia: float = TOLERANCIA_DEFECTO) -> Indexado:
    """Propone fase y hkl para cada pico."""
    if not picos or not fases:
        return Indexado((None,) * len(picos), ("",) * len(picos),
                        tuple(_resumen(picos, f, Corrimiento(0.0, 0.0), []) for f in fases))
    tt = np.array([p.dos_theta for p in picos])
    vent = _ventana(tt)
    ejes = [corrimiento_comun(picos, f, tolerancia) for f in fases]
    corr = [correr(f, c) for f, c in zip(fases, ejes)]  # de cada fase, uno por línea
    difs = [_diferencias(picos, f) for f in fases]

    elegidas: list[tuple[int, int, float] | None] = []
    otros = []
    for i in range(len(picos)):
        cand = []
        for k, f in enumerate(fases):
            margen = tolerancia + vent[i] - COINCIDENCIA
            cerca = (np.abs(difs[k][i]) <= margen) | (np.abs(difs[k][i] - corr[k]) <= vent[i])
            for j in np.flatnonzero(cerca & (f.intensidad >= INTENSIDAD_MIN)):
                costo = abs(difs[k][i, j] - corr[k][j]) / vent[i]
                # A igual distancia se prefiere la línea más intensa
                costo += 0.5 * max(0.0, 1 - math.log10(f.intensidad[j]))
                cand.append((costo, k, int(j)))
        cand.sort()
        elegidas.append((cand[0][1], cand[0][2], cand[0][0]) if cand else None)
        otros.append("; ".join(f"{fases[k].fase.nombre} {fases[k].hkl[j]} "
                               f"({difs[k][i, j]:+.2f} %)".replace(".", ",")
                               for _, k, j in cand[1:4]))

    # Una línea de la ficha explica un solo pico: el más cercano
    motivo = [""] * len(picos)
    for i, e in enumerate(elegidas):
        if e is None:
            continue
        k, j, costo = e
        if abs(difs[k][i, j] - corr[k][j]) > vent[i]:
            motivo[i] = "se aparta del corrimiento de la fase"
        elif any(o and o[:2] == (k, j) and (o[2], q) < (costo, i) for q, o in enumerate(elegidas)):
            motivo[i] = "otro pico coincide mejor con esta línea"

    # Escala de cada fase: mediana de (medida / calculada) de sus picos confiables
    razon = [picos[i].area / fases[e[0]].intensidad[e[1]] if e else math.nan
             for i, e in enumerate(elegidas)]
    escala = []
    for k, f in enumerate(fases):
        r = [razon[i] for i, e in enumerate(elegidas) if e and e[0] == k and not motivo[i]
             and f.intensidad[e[1]] >= INTENSIDAD_DEBIL]
        escala.append(float(np.median(r)) if r else math.nan)

    asign = []
    for i, e in enumerate(elegidas):
        if e is None:
            asign.append(None)
            continue
        k, j, _ = e
        oc = razon[i] / escala[k]
        if not motivo[i] and fases[k].intensidad[j] < INTENSIDAD_DEBIL and not oc < 5:
            motivo[i] = "pico mucho más intenso que lo calculado"
        asign.append(Asignacion(k, j, float(difs[k][i, j]), motivo[i], float(oc)))
    resumen = tuple(_resumen(picos, f, ejes[k], [(i, a.linea) for i, a in enumerate(asign)
                                                 if a and a.fase == k and not a.dudoso])
                    for k, f in enumerate(fases))
    return Indexado(tuple(asign), tuple(otros), resumen)


# --------------------------------------------------- sugerir compuestos


class Sugerencia(NamedTuple):
    """Una fase posible y qué tan bien explica los picos."""
    ronda: int  # 1 = sobre todos los picos; 2 = sobre los que quedan; ...
    fase: FaseXRD
    puntaje: float  # 0 a 100
    calidad: str  # "buena", "parcial" o "pobre"
    corrimiento: Corrimiento
    cobertura: float  # parte de la intensidad calculada que aparece
    explicada: float  # parte de la intensidad medida (todos los picos) que explica
    picos: tuple[int, ...]  # índices de los picos que explica
    equivalente: bool  # explica los mismos picos que la mejor, casi igual de bien


class Sugerencias(NamedTuple):
    """La lista de fases posibles y los picos que nadie explica."""
    lista: tuple[Sugerencia, ...]
    sin_explicar: tuple[int, ...]


def elementos_de(texto: str) -> frozenset[str]:
    """'Fe, Co O' -> {Fe, Co, O}. Vacío = sin filtro."""
    el = [e.capitalize() for e in re.findall(r"[A-Za-z]+", texto)]
    malos = [e for e in el if e not in cr.NUMERO_ATOMICO]
    if malos:
        raise ValueError("No son símbolos de elementos: " + ", ".join(malos))
    return frozenset(el)


def _evaluar(picos, areas, libres, f: FaseXRD, tolerancia: float, ronda: int) -> Sugerencia:
    """Puntaje de una fase con los picos que quedan libres en esta ronda."""
    c = corrimiento_comun(picos, f, tolerancia, libres)
    vent = _ventana(np.array([p.dos_theta for p in picos]))[:, None]
    coincide = (np.abs(_diferencias(picos, f) - correr(f, c)) <= vent) & (f.intensidad >= INTENSIDAD_MIN)
    nuevos = np.flatnonzero(coincide.any(axis=1) & libres)
    cobertura = float(f.intensidad[coincide.any(axis=0)].sum() / f.intensidad.sum())
    explicada = float(areas[nuevos].sum() / areas.sum())
    quedan = float(areas[nuevos].sum() / areas[libres].sum())
    calidad = ("buena" if cobertura >= 0.6 and len(nuevos) >= 3 else
               "parcial" if cobertura >= 0.4 and len(nuevos) >= 2 else "pobre")
    return Sugerencia(ronda, f, 100 * cobertura * quedan, calidad, c, cobertura, explicada,
                      tuple(int(i) for i in nuevos), False)


def sugerir(picos: tuple[Pico, ...], biblioteca: tuple[FaseXRD, ...],
            tolerancia: float = TOLERANCIA_DEFECTO, permitidos: frozenset[str] = frozenset(),
            por_ronda: int = 5) -> Sugerencias:
    """Ordena las fases de la biblioteca por lo bien que explican los picos.

    puntaje = (intensidad calculada que aparece) × (intensidad medida, de la que queda,
    que explica). A igual puntaje va primero la de menor corrimiento. La mejor se acepta, se retiran sus picos y se repite (mezclas).
    """
    if not picos:
        return Sugerencias((), ())
    candidatas = [f for f in biblioteca
                  if not permitidos or set(f.fase.elementos) <= permitidos]
    areas = np.array([p.area for p in picos])
    libres = np.ones(len(picos), bool)
    lista: list[Sugerencia] = []
    for ronda in range(1, MAX_RONDAS + 1):
        if not libres.any():
            break
        ev = sorted((_evaluar(picos, areas, libres, f, tolerancia, ronda) for f in candidatas),
                    key=lambda s: (-round(s.puntaje), max(abs(s.corrimiento.a), abs(s.corrimiento.c))))
        ev = [s for s in ev if s.picos][:por_ronda]
        if not ev:
            break
        mejor = ev[0]
        lista += [mejor] + [s._replace(equivalente=set(s.picos) == set(mejor.picos)
                                       and s.puntaje >= 0.8 * mejor.puntaje) for s in ev[1:]]
        if mejor.calidad == "pobre":  # no se da por buena: se muestra y se termina
            break
        libres[list(mejor.picos)] = False
    return Sugerencias(tuple(lista), tuple(int(i) for i in np.flatnonzero(libres)))


# ------------------------------------------------------------- figuras

SIMBOLOS = {"ninguno": "", "círculo": "o", "cuadrado": "s", "triángulo": "^", "rombo": "D",
            "punto": ".", "cruz": "x"}


class Estilo(NamedTuple):
    """Todo lo que se puede cambiar del aspecto del gráfico."""
    linea: bool = True
    ancho_linea: float = 1.0
    simbolo: str = "círculo"
    tam_simbolo: float = 3.5
    hueco: bool = True  # símbolo con centro blanco
    fuente: float = 16
    fuente_hkl: float = 12
    fuente_fases: float = 11
    titulo_x: str = r"$2\theta$ ($^\circ$)"
    titulo_y: str = "cuentas"
    largo_tick: float = 5.0
    ancho_borde: float = 1.0
    ver_leyenda: bool = True
    ver_marcas: bool = True  # triángulo sobre cada pico
    ver_hkl: bool = True
    ver_fases: bool = True  # líneas de las fichas, abajo
    ver_fondo: bool = True
    ver_ajuste: bool = True
    color_fondo: str = "#ff8c00"
    color_ajuste: str = "#000000"
    ancho_barras: float = 1.5
    misma_escala: bool = True  # en el apilado
    ancho_cm: float = 25.0
    alto_cm: float = 12.0  # de cada difractograma
    alto_fase_cm: float = 2.4
    ppp: int = 300
    comentario: str = ""  # texto libre sobre el gráfico; vacío = no se dibuja
    fuente_comentario: float = 12
    comentario_x: float = 0.01  # posición de su esquina superior izquierda, en fracción del eje
    comentario_y: float = 0.97


ESPACIO_APILADO_CM = 0.8  # en el apilado, entre un difractograma (con sus fases) y el siguiente


def texto_valido(texto: str) -> bool:
    """Falso si tiene una fórmula ($…$) que matplotlib no puede dibujar."""
    try:
        MathTextParser("path").parse(texto or " ")
        return True
    except ValueError:
        return False


class Traza(NamedTuple):
    """Un difractograma con su análisis, listo para dibujar."""
    medicion: Medicion
    picos: tuple[Pico, ...]
    fases: tuple[FaseXRD, ...]
    indexado: Indexado
    color: str
    nombre: str
    con_fondo: bool = True  # ya se calculó el fondo


def titulo_fase(f: cr.Fase) -> str:
    """Nombre y fórmula; si la ficha no trae nombre (o el nombre es la fórmula), solo uno."""
    if f.nombre.replace(" ", "") == f.formula.replace(" ", ""):
        return f.nombre
    return f.formula if f.nombre == f.ruta.stem else f"{f.nombre} · {f.formula}"


def color_fase(colores: dict[str, str], f: FaseXRD) -> str:
    """Color con que se dibuja una fase."""
    return colores.get(str(f.fase.ruta), "#d62728")


def curva_ajuste(m: Medicion, picos, fondo: np.ndarray) -> np.ndarray:
    """Lo que se ajustó: en la zona de cada grupo, fondo + corrección local + picos."""
    total = fondo.copy()
    for g in grupos_de_ajuste([p.dos_theta for p in picos]):
        ajustados = [picos[i] for i in g if picos[i].ajustado]
        if not ajustados:
            continue
        zona = ((m.x >= picos[g[0]].dos_theta - MARGEN_AJUSTE)
                & (m.x <= picos[g[-1]].dos_theta + MARGEN_AJUSTE))
        x, p = m.x[zona], ajustados[0]
        total[zona] += p.base + p.pendiente * (x - p.dos_theta) + sum(
            perfil(x, q, m.radiacion) for q in ajustados)
    return total


def _dibujar_traza(ax, t: Traza, colores, e: Estilo, altura: float, elegido: int | None):
    """Dibuja un difractograma con su fondo, ajuste, marcas y hkl."""
    m = t.medicion
    simbolo = SIMBOLOS.get(e.simbolo, "o")
    ax.plot(m.x, m.y, ls="-" if e.linea or not simbolo else "none", lw=e.ancho_linea,
            color=t.color, marker=simbolo or None, ms=e.tam_simbolo,
            mfc="white" if e.hueco else t.color, mec=t.color, mew=0.8, label=t.nombre)
    if t.con_fondo and (e.ver_fondo or e.ver_ajuste):
        fondo = calcular_fondo(m)
        if e.ver_ajuste and t.picos:
            ax.plot(m.x, curva_ajuste(m, t.picos, fondo), color=e.color_ajuste, lw=1.2, zorder=4)
        if e.ver_fondo:
            ax.plot(m.x, fondo, color=e.color_fondo, lw=1.5, zorder=5)
    for i, (p, a) in enumerate(zip(t.picos, t.indexado.asignaciones)):
        color = color_fase(colores, t.fases[a.fase]) if a else "black"
        zona = np.abs(m.x - p.dos_theta) < max(1.5 * p.fwhm, 0.3)
        y0 = (float(m.y[zona].max()) if zona.any() else float(m.y.max())) + 0.03 * altura
        if i == elegido:
            ax.axvspan(p.dos_theta - p.fwhm, p.dos_theta + p.fwhm, color="gold", alpha=0.4, lw=0)
        if e.ver_marcas:
            ax.plot([p.dos_theta], [y0], marker="v", color=color, ms=5, ls="none",
                    mfc=color if a and not a.dudoso else "white", zorder=6)
        if e.ver_hkl:
            texto = t.fases[a.fase].hkl[a.linea] + ("?" if a.dudoso else "") if a else (
                "?" if t.fases else _coma(p.dos_theta, 2))
            ax.annotate(texto, (p.dos_theta, y0), xytext=(0, 5), textcoords="offset points",
                        rotation=90, ha="center", va="bottom", fontsize=e.fuente_hkl, color=color,
                        clip_on=True, zorder=6)


class Fila(NamedTuple):
    """Una franja del gráfico, de arriba abajo."""
    tipo: str  # "difractograma", "fase" o "espacio"
    traza: Traza | None
    fase: FaseXRD | None
    alto_cm: float


def filas_figura(trazas, e: Estilo) -> list[Fila]:
    """Cada difractograma con sus fases justo debajo; entre uno y el siguiente, un espacio."""
    filas = []
    for i, t in enumerate(trazas):
        if i:
            filas.append(Fila("espacio", None, None, ESPACIO_APILADO_CM))
        filas.append(Fila("difractograma", t, None, e.alto_cm))
        filas += [Fila("fase", t, f, e.alto_fase_cm) for f in (t.fases if e.ver_fases else ())]
    return filas


def tamano_figura(trazas, e: Estilo) -> tuple[float, float]:
    """Ancho y alto en pulgadas."""
    return e.ancho_cm / 2.54, sum(f.alto_cm for f in filas_figura(trazas, e)) / 2.54


def dibujar(fig: Figure, trazas: tuple[Traza, ...], colores: dict[str, str], e: Estilo = Estilo(),
            elegido: int | None = None) -> list:
    """Cada difractograma con las líneas de sus fases debajo; varios, uno abajo del otro.

    Sirve para uno solo o para varios. Devuelve los ejes de los difractogramas.
    """
    fig.clear()
    filas = filas_figura(trazas, e)
    ejes = fig.subplots(len(filas), 1, sharex=True, squeeze=False, gridspec_kw={
        "hspace": 0.0, "height_ratios": [f.alto_cm for f in filas]})[:, 0]
    todas = [t.medicion for t in trazas]
    de_trazas = []
    for ax, fila in zip(ejes, filas):
        if fila.tipo == "espacio":
            ax.set_axis_off()
            continue
        if fila.tipo == "fase":
            f, color = fila.fase, color_fase(colores, fila.fase)
            ax.vlines(f.dos_theta, 0, f.intensidad, color=color, lw=e.ancho_barras)
            ax.set_ylim(0, 165)  # las barras llegan a 100: arriba queda lugar para el nombre
            ax.set_yticks([])
            ax.text(0.995, 0.94, f"{titulo_fase(f.fase)}  ({f.fase.referencia})",
                    transform=ax.transAxes, ha="right", va="top", fontsize=e.fuente_fases,
                    color=color, bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85,
                                       "pad": 1})
            continue
        t = fila.traza
        de_trazas.append(ax)
        grupo = todas if e.misma_escala else [t.medicion]
        lo, hi = min(float(m.y.min()) for m in grupo), max(float(m.y.max()) for m in grupo)
        alto = max(hi - lo, 1.0)
        _dibujar_traza(ax, t, colores, e, alto, elegido)
        rotulos = t.picos and (e.ver_hkl or e.ver_marcas)
        ax.set_ylim(max(0.0, lo - 0.1 * alto), hi + (0.3 if rotulos else 0.1) * alto)
        ax.set_ylabel(e.titulo_y, fontsize=e.fuente)
        if e.ver_leyenda:
            ax.legend(fontsize=e.fuente, frameon=False, loc="upper right")
    ejes[0].set_xlim(min(m.x[0] for m in todas) - 1, max(m.x[-1] for m in todas) + 1)
    if e.comentario.strip():
        de_trazas[0].add_artist(cuadro_comentario(e))
    for ax in (a for a, fila in zip(ejes, filas) if fila.tipo != "espacio"):
        ax.tick_params(axis="both", which="both", direction="in", top=True, right=True,
                       labelsize=e.fuente, length=e.largo_tick, width=e.ancho_borde)
        for borde in ax.spines.values():
            borde.set_linewidth(e.ancho_borde)
        if ax is not ejes[-1]:
            ax.tick_params(axis="x", labelbottom=False)
    ejes[-1].set_xlabel(e.titulo_x, fontsize=e.fuente)
    fig.align_ylabels(de_trazas)
    acomodar(fig, e)
    return de_trazas


def cuadro_comentario(e: Estilo) -> AnnotationBbox:
    """El comentario, renglón por renglón (cada uno puede tener fórmulas entre $), en un recuadro
    blanco cuya esquina superior izquierda está en (comentario_x, comentario_y) del eje."""
    renglones = [TextArea(r if texto_valido(r) else r.replace("$", r"\$"),
                          textprops={"fontsize": e.fuente_comentario})
                 for r in e.comentario.strip().split("\n")]
    cuadro = AnnotationBbox(VPacker(children=renglones, align="left", pad=0, sep=2),
                            (e.comentario_x, e.comentario_y), xycoords="axes fraction",
                            box_alignment=(0, 1), frameon=True, pad=0.3, zorder=8)
    cuadro.patch.set(facecolor="white", edgecolor="none", alpha=0.85)
    cuadro.set_gid("comentario")
    return cuadro


def acomodar(fig: Figure, e: Estilo) -> None:
    """Márgenes según el tamaño de la letra y de la figura."""
    w, h = fig.get_size_inches()
    u = e.fuente / 72  # alto de la letra, en pulgadas
    izq, abajo = min(5.2 * u / w, 0.4), min((3.2 * u + 0.05) / h, 0.4)
    fig.subplots_adjust(left=izq, right=1 - 0.15 / w, top=1 - 0.12 / h, bottom=abajo)


CAMPO_PNG = "Description"  # campo de texto del .png donde van los metadatos


def guardar_figura(ruta: str | Path, trazas, colores, e: Estilo = Estilo(),
                   xlim=None, ylim=None, metadatos: str = "", con_pdf: bool = False) -> Path:
    """Guarda el gráfico; con xlim/ylim, solo la zona que se está viendo. `metadatos`: texto que va adentro del
    .png. `con_pdf`: guarda también la misma figura en un .pdf vectorial (para LaTeX), con el mismo nombre."""
    fig = Figure(figsize=tamano_figura(trazas, e))
    ejes = dibujar(fig, trazas, colores, e)
    if xlim:
        ejes[0].set_xlim(*xlim)
    if ylim and len(ejes) == 1:
        ejes[0].set_ylim(*ylim)
    ruta = Path(ruta)
    png = ruta.suffix.lower() == ".png"
    fig.savefig(ruta, dpi=e.ppp, facecolor="white", metadata={CAMPO_PNG: metadatos} if png and metadatos else None)
    if con_pdf:
        fig.savefig(ruta.with_suffix(".pdf"), facecolor="white")
    return ruta


# ------------------------------------------------------------ guardado


def filas_picos(picos, fases, ind: Indexado) -> list[dict[str, object]]:
    """Tabla de resultados, una fila por pico."""
    mayor = max((p.area for p in picos), default=1.0)
    r = lambda v, n: "" if v is None or not math.isfinite(v) else round(v, n)  # noqa: E731
    filas = []
    for i, (p, a) in enumerate(zip(picos, ind.asignaciones)):
        f = fases[a.fase] if a else None
        filas.append({
            "pico": i + 1, "2theta_grados": r(p.dos_theta, 4),
            "error_2theta_grados": r(p.err_dos_theta, 4), "d_medido_A": r(p.d, 4),
            "altura_cuentas": r(p.altura, 1), "area_cuentas_grado": r(p.area, 2),
            "error_area": r(p.err_area, 2), "intensidad_relativa_%": r(100 * p.area / mayor, 1),
            "FWHM_grados": r(p.fwhm, 3), "error_FWHM_grados": r(p.err_fwhm, 3),
            "eta": r(p.eta, 2) if p.ajustado else "", "senal_ruido": r(p.senal, 1),
            "origen": p.origen, "ajustado": "sí" if p.ajustado else "no",
            "motivo_sin_ajuste": p.motivo,
            "fase": f.fase.nombre if f else "sin asignar",
            "cif": f.fase.ruta.name if f else "", "hkl": f.hkl[a.linea] if f else "",
            "d_ficha_A": r(f.d[a.linea], 4) if f else "",
            "diferencia_d_%": r(a.diferencia, 2) if a else "",
            "intensidad_ficha_%": r(f.intensidad[a.linea], 1) if f else "",
            "intensidad_medida/calculada": r(a.obs_calc, 2) if a else "",
            "dudoso": a.dudoso if a else "", "otros_candidatos": ind.otros[i],
        })
    return filas


def guardar_csv(filas: list[dict[str, object]], ruta: Path) -> None:
    """Guarda una tabla en un .csv."""
    with open(ruta, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0]))
        w.writeheader()
        w.writerows(filas)


def exportar_xy(m: Medicion, ruta: str | Path) -> Path:
    """Guarda el difractograma como texto de dos columnas."""
    ruta = Path(ruta)
    with open(ruta, "w", encoding="utf-8", newline="\n") as f:
        f.write(texto_xy(m))
    return ruta


def filas_metadata(t: Traza, tolerancia: float, k: float) -> tuple[tuple[str, str], ...]:
    """(dato, valor): lo que trae la medición, los parámetros del análisis y el resultado de cada fase. Sin picos,
    solo la medición y la longitud de onda."""
    m = t.medicion
    onda = (("Longitud de onda usada Kα1 (Å)", _coma(m.radiacion.ka1, 5)),
            ("Longitud de onda usada Kα2 (Å)", _coma(m.radiacion.ka2, 5)),
            ("Origen de la longitud de onda", m.radiacion.origen))
    if not t.picos:
        return m.datos + onda
    parametros = (("— Análisis —", ""),) + onda + (
        ("Altura mínima de un pico (veces el ruido)", _coma(k, 1)),
        ("Método del fondo", m.metodo_fondo), ("Método de los picos", m.metodo_picos),
        ("Suavidad del fondo (° 2θ)", _coma(m.suavidad, 1)),
        ("Criterios del ajuste" + ("" if m.criterios == Criterios() else " (cambiados)"),
         texto_criterios(m.criterios)),
        ("Diferencia máxima con la ficha (% en d)", _coma(tolerancia, 2)))
    por_fase = tuple((f"Fase {f.fase.nombre} ({f.fase.ruta.name})",
                      f"{s.explicados} picos; corrimiento {texto_corrimiento(s.corrimiento)}; "
                      f"celda medida: {texto_celda_medida(s.celda) or '—'}; "
                      f"cobertura {100 * s.cobertura:.0f} %"
                      + (f"; faltan {', '.join(s.faltan)}" if s.faltan else "")
                      + (f"; AVISO: {f.fase.aviso}" if f.fase.aviso else ""))
                     for f, s in zip(t.fases, t.indexado.resumen))
    return m.datos + parametros + por_fase


def texto_figura(trazas, ks, tolerancia: float) -> str:
    """Metadatos de una figura: programa, fecha y, de cada difractograma, `filas_metadata` y sus picos.
    `ks`: altura mínima con que se buscaron los picos de cada uno."""
    from datetime import datetime
    partes = ["Programa = Indexador de difractogramas", f"Guardado = {datetime.now():%Y-%m-%d %H:%M}"]
    for t, k in zip(trazas, ks):
        partes += ["", f"[Difractograma: {t.nombre}]"]
        partes += [f"{a} = {b}" if b else a for a, b in filas_metadata(t, tolerancia, k)]
        if t.picos:
            partes.append("— Picos: 2θ (°); d (Å); I rel. (%); fase y hkl —")
            mayor = max(p.area for p in t.picos) or 1.0
            for i, (p, a) in enumerate(zip(t.picos, t.indexado.asignaciones), 1):
                f = t.fases[a.fase] if a else None
                plano = f"{f.fase.nombre} {f.hkl[a.linea]}{' (dudoso)' if a.dudoso else ''}" if f else "sin asignar"
                partes.append(f"Pico {i} = {_coma(p.dos_theta, 3)}; {_coma(p.d, 4)}; "
                              f"{_coma(100 * p.area / mayor, 1)}; {plano}")
    return "\n".join(partes) + "\n"


def guardar_resultados(t: Traza, colores: dict[str, str], e: Estilo, tolerancia: float, k: float,
                       carpeta: Path) -> Path:
    """Crea `carpeta` (no tiene que existir) con la figura (.png y .pdf), los picos, la metadata y el .xy."""
    m, picos, fases, ind = t.medicion, t.picos, t.fases, t.indexado
    if not picos:
        raise ValueError("Todavía no hay picos para guardar.")
    carpeta = Path(carpeta)
    carpeta.mkdir(parents=True)
    guardar_figura(carpeta / f"{m.nombre}_indexado.png", (t,), colores, e,
                   metadatos=texto_figura((t,), (k,), tolerancia), con_pdf=True)
    guardar_csv(filas_picos(picos, fases, ind), carpeta / f"{m.nombre}_picos.csv")
    guardar_csv([{"dato": a, "valor": b} for a, b in filas_metadata(t, tolerancia, k)],
                carpeta / f"{m.nombre}_metadata.csv")
    exportar_xy(m, carpeta / f"{m.nombre}.xy")
    return carpeta
