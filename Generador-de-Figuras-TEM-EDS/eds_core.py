"""Lectura del EDS y armado de la figura TEM + EDS (funciones puras, sin ventana).

La figura tiene la imagen a la izquierda y, a la derecha, el espectro con sus picos
rotulados, un inset opcional y la tabla de cuantificación. Ver README.md.
"""

from __future__ import annotations

import re
import struct
from pathlib import Path
from typing import NamedTuple

import numpy as np

import imagen as im
from lineas import LINEAS, NOMBRES, SIMBOLOS

EXTENSION = ".anaeds"
SIN_CALIBRAR = 0.0  # valor de ev_canal cuando el archivo no lo dice
VECES_RUIDO = 4  # cuánto tiene que sobresalir un pico para rotularlo
ANCHO_MINIMO = 0.05  # keV: lo más que se puede acercar el zoom


# ------------------------------------------------------------- lectura


class Espectro(NamedTuple):
    """Un espectro EDS."""
    x: np.ndarray  # canal (1, 2, 3…) o energía en keV
    cuentas: np.ndarray
    ev_canal: float | None  # None: x ya está en keV; SIN_CALIBRAR: hay que preguntarlo
    elementos: tuple[str, ...]  # los marcados en EDAX, si el archivo los trae
    ruta: Path


class Cuantificacion(NamedTuple):
    """La tabla de composición del equipo."""
    metodo: str
    filas: tuple[tuple[str, float, float], ...]  # elemento, % en peso, % atómico
    ruta: Path


def _leer_spc(ruta: Path) -> Espectro:
    """Espectro .spc de EDAX (binario)."""
    b = ruta.read_bytes()
    try:
        inicio, n = struct.unpack_from("<ih", b, 28)
        ev, = struct.unpack_from("<i", b, 384)
        cantidad, = struct.unpack_from("<h", b, 638)
        z = struct.unpack_from(f"<{min(max(cantidad, 0), 48)}H", b, 640)
        cuentas = np.frombuffer(b, "<i4", n, inicio).astype(float)
    except (struct.error, ValueError) as e:
        raise ValueError("No es un .spc de EDAX o está dañado.") from e
    if n < 10 or not 0 < ev <= 100 or cuentas.min() < 0:
        raise ValueError("No es un .spc de EDAX o es de una versión desconocida.")
    elementos = tuple(dict.fromkeys(SIMBOLOS[i - 1] for i in z if 4 <= i <= len(SIMBOLOS)))
    return Espectro(np.arange(1.0, n + 1), cuentas, float(ev), elementos, ruta)


def _numeros(linea: str) -> list[float] | None:
    """Números de una línea de texto, o None si no los tiene."""
    if ";" in linea or "\t" in linea:
        partes = re.split(r"[;\t]", linea.replace(",", "."))
    else:
        partes = re.split(r"[,\s]+", linea.strip())
    try:
        return [float(p) for p in partes if p.strip()]
    except ValueError:
        return None


def _leer_texto(ruta: Path) -> Espectro:
    """Dos columnas: canal o energía, y cuentas. Lo que no sea un par de números se saltea."""
    filas = [v[:2] for v in map(_numeros, ruta.read_text("latin-1").splitlines())
             if v and len(v) >= 2]
    if len(filas) < 10:
        raise ValueError("No se encontraron dos columnas de números (canal o energía, y cuentas).")
    x, cuentas = np.array(filas).T
    paso = np.diff(x)
    if (paso <= 0).any():
        raise ValueError("La primera columna tiene que ser el canal o la energía, en orden.")
    if (paso == 1).all():  # canales: el .spc del mismo nombre dice cuánto vale cada uno
        gemelo = ruta.with_suffix(".spc")
        if gemelo.is_file():
            try:
                otro = _leer_spc(gemelo)
                return Espectro(x, cuentas, otro.ev_canal, otro.elementos, ruta)
            except ValueError:
                pass
        return Espectro(x, cuentas, SIN_CALIBRAR, (), ruta)
    return Espectro(x / 1000 if x[-1] > 100 else x, cuentas, None, (), ruta)


def leer_espectro(ruta: str | Path) -> Espectro:
    """Abre un .spc o un archivo de texto."""
    ruta = Path(ruta)
    return (_leer_spc if ruta.suffix.lower() == ".spc" else _leer_texto)(ruta)


def leer_cuantificacion(ruta: str | Path) -> Cuantificacion:
    """Tabla «Element  Weight %  Atomic %» del .txt de EDAX."""
    ruta = Path(ruta)
    lineas = ruta.read_text("latin-1").splitlines()
    inicio = next((i for i, t in enumerate(lineas)
                   if re.match(r"\s*Elem\w*\s+W\w*\s*%\s+At\w*\s*%", t, re.I)), None)
    if inicio is None:
        raise ValueError("No se encontró la tabla de elementos con % en peso y % atómico.")
    filas = []
    for t in lineas[inicio + 1:]:
        m = re.match(r"\s*([A-Z][a-z]?)\s*[KLM]\s+([\d.,]+)\s+([\d.,]+)(\s|$)", t)
        if m:
            filas.append((m[1], *(float(v.replace(",", ".")) for v in m.group(2, 3))))
        elif filas:
            break
    if not filas:
        raise ValueError("La tabla de elementos está vacía.")
    metodo = next((t.strip() for t in lineas[:inicio] if t.strip()), "")
    return Cuantificacion(metodo, tuple(filas), ruta)


# ------------------------------------------------------------- contenido y aspecto


class Contenido(NamedTuple):
    """Lo que se puede elegir de esta figura en particular."""
    titulo: str = ""
    elementos: tuple[str, ...] = ()
    vista: tuple[float, float] = (0.0, 10.0)  # keV que se muestran
    alto: tuple[float, float] | None = None  # cuentas que se muestran; None = automático
    ampliar: bool = False
    zona: tuple[float, float] = (0.0, 1.0)  # keV del inset
    zona_alto: tuple[float, float] | None = None
    zona_elegida: tuple[float, float] = (0.0, 1.0)  # a la que vuelve el doble clic
    lugar: tuple[float, float] | None = None  # del inset; None = donde tape menos
    tamano: tuple[float, float] = (0.38, 0.42)  # del inset, en fracción del gráfico
    suavizado: int = 1  # canales que se promedian
    nota: str = ""
    ocultos: tuple[str, ...] = ()  # rótulos quitados a mano


class Estilo(NamedTuple):
    """Aspecto, común a todas las figuras."""
    fuente: float = 13
    fuente_titulo: float = 17
    fuente_picos: float = 10
    fuente_tabla: float = 11
    fuente_escala: float = 16
    color: str = "#c0392b"
    ancho_linea: float = 0.9
    relleno: bool = True
    contraste_min: float = 0.5  # percentiles de la imagen
    contraste_max: float = 99.5
    ver_titulo: bool = True
    ver_escala: bool = True
    ver_tabla: bool = True
    ver_nota: bool = True
    solo_visibles: bool = True
    parte_imagen: float = 45  # % del ancho
    ancho_cm: float = 45
    alto_cm: float = 21
    ppp: int = 200
    formato: str = "png"


def energia(e: Espectro) -> np.ndarray:
    """En keV."""
    return e.x if e.ev_canal is None else e.x * e.ev_canal / 1000


def suavizar(cuentas: np.ndarray, n: int) -> np.ndarray:
    """Promedio móvil de n canales (1 = sin suavizar)."""
    return cuentas if n <= 1 else np.convolve(cuentas, np.ones(n) / n, mode="same")


def leer_elementos(texto: str) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """(elementos, lo que no se entendió) de un texto como «fe, co o»."""
    dados = [t.capitalize() for t in re.split(r"[\s,;]+", texto) if t]
    return (tuple(dict.fromkeys(t for t in dados if t in LINEAS)),
            tuple(t for t in dados if t not in LINEAS))


def vista_inicial(e: Espectro) -> tuple[float, float]:
    """Rango de energía que se muestra al abrir: hasta 10 keV."""
    return 0.0, min(10.0, float(energia(e)[-1]))


def nota_de(c: Cuantificacion | None) -> str:
    """Solo lo que dice el archivo: el método de cuantificación."""
    return f"Cuantificación: {c.metodo}" if c and c.metodo else ""


def relacion_atomica(c: Cuantificacion, elementos: tuple[str, ...]) -> str:
    """Relación entre los % atómicos de esos elementos, llevada a 100."""
    valores = {f[0]: f[2] for f in c.filas}
    faltan = [s for s in elementos if s not in valores]
    if faltan:
        raise ValueError(f"No está en la tabla: {', '.join(faltan)}.")
    total = sum(valores[s] for s in elementos)
    if len(elementos) < 2 or total <= 0:
        raise ValueError("Hacen falta al menos dos elementos de la tabla.")
    return (f"Relación atómica {':'.join(elementos)} = "
            + ":".join(f"{100 * valores[s] / total:.0f}" for s in elementos))


def contenido_inicial(e: Espectro, c: Cuantificacion | None, titulo: str) -> Contenido:
    """Punto de partida para un espectro recién abierto: solo datos de los archivos."""
    elementos = tuple(f[0] for f in c.filas if f[0] in LINEAS) if c else e.elementos
    return Contenido(titulo=titulo, elementos=elementos, vista=vista_inicial(e), nota=nota_de(c))


# ------------------------------------------------------------- zoom


def acercar(lim: tuple[float, float], centro: float, factor: float, tope: float
            ) -> tuple[float, float]:
    """Zoom horizontal alrededor de `centro`, sin salirse del espectro."""
    a, b = centro - (centro - lim[0]) / factor, centro + (lim[1] - centro) / factor
    if b - a < ANCHO_MINIMO:
        return lim
    if b - a >= tope:
        return 0.0, tope
    return correr((a, b), 0.0 if a >= 0 and b <= tope else -a if a < 0 else tope - b, tope)


def correr(lim: tuple[float, float], paso: float, tope: float = float("inf")
           ) -> tuple[float, float]:
    """Corre los límites sin cambiar el ancho ni salirse de [0, tope]."""
    paso = min(max(paso, -lim[0]), tope - lim[1])
    return lim[0] + paso, lim[1] + paso


# ------------------------------------------------------------- rótulos


class Rotulo(NamedTuple):
    """Un rótulo: texto, energía y altura."""
    texto: str
    energia: float
    altura: float  # cuentas en el pico


def ancho_pico(e: float) -> float:
    """Ancho típico (keV, a media altura) de un pico en un detector de ~133 eV en el Mn."""
    return float(np.sqrt(max(133**2 + 2500 * (e - 5.895), 50**2))) / 1000


class SobreCostados(NamedTuple):
    """Cuánto se destaca una línea de sus dos costados, en cuentas por canal."""
    centro: float
    izquierda: float
    derecha: float
    costados: float  # promedio de los dos
    ruido: float  # lo que varía por azar la diferencia centro − costados


def _media(E: np.ndarray, cuentas: np.ndarray, a: float, b: float) -> tuple[float, int]:
    """(promedio de las cuentas entre a y b keV, cantidad de canales)."""
    z = cuentas[(E >= a) & (E <= b)]
    return (float(z.mean()), len(z)) if len(z) else (0.0, 1)


def medir_sobre_costados(E: np.ndarray, cuentas: np.ndarray, e: float) -> SobreCostados:
    """Promedio en el centro de la línea (± un cuarto de su ancho) y a un ancho a cada lado."""
    w = ancho_pico(e)
    centro, n = _media(E, cuentas, e - 0.25 * w, e + 0.25 * w)
    izq, n1 = _media(E, cuentas, e - 1.3 * w, e - w)
    der, n2 = _media(E, cuentas, e + w, e + 1.3 * w)
    ruido = np.sqrt(max(centro, 1) / n + (izq + der + 1) / (2 * (n1 + n2)))
    return SobreCostados(centro, izq, der, (izq + der) / 2, float(ruido))


def supera_fondo(E: np.ndarray, cuentas: np.ndarray, e: float) -> bool:
    """True si la línea supera el fondo de la zona.

    El fondo se toma como el valor que deja por debajo al 25 % de los canales a ± 1 keV.
    """
    w = ancho_pico(e)
    centro, n = _media(E, cuentas, e - 0.25 * w, e + 0.25 * w)
    zona = cuentas[(E > max(e - 1, 0.15)) & (E < e + 1)]
    return bool(len(zona)) and bool(
        centro - np.percentile(zona, 25) > VECES_RUIDO * np.sqrt(max(centro, 1) / n))


def lineas_visibles(E: np.ndarray, cuentas: np.ndarray, elemento: str) -> dict[str, float]:
    """{línea: energía} de un elemento que se distinguen en el espectro.

    La principal (Kα) tiene que ser un máximo: sobresalir más de VECES_RUIDO del promedio de sus
    dos costados. Si está, las demás solo tienen que superar el fondo de la zona, porque suelen
    caer en el costado de otro pico. Si la Kα pasa de 12 keV puede faltar por el voltaje o el
    detector, y entonces se prueba con la Lα (y, del mismo modo, con la M).
    """
    posibles = {n: e for n, e in zip(NOMBRES, LINEAS[elemento]) if 0 < e < E[-1]}
    for principal in ("Kα", "Lα", "M"):
        e = posibles.get(principal)
        if e is None:
            continue
        s = medir_sobre_costados(E, cuentas, e)
        if s.centro - s.costados > VECES_RUIDO * s.ruido:
            return {n: v for n, v in posibles.items()
                    if n == principal or supera_fondo(E, cuentas, v)}
        if e < 12:
            break
    return {}


def rotulos(esp: Espectro, c: Contenido, lo: float, hi: float, solo_visibles: bool
            ) -> list[Rotulo]:
    """Rótulos que entran entre lo y hi keV, sin que se pisen.

    Las L (hasta 2 keV) de dos elementos casi juntas se escriben en uno solo («Fe/Co L»). Si
    dos rótulos se pisan queda el de la línea más fuerte (α antes que β; después, más cuentas).
    """
    E, suaves = energia(esp), suavizar(esp.cuentas, c.suavizado)
    candidatos = []  # (texto, energía, orden)
    blandas = []
    for s in c.elementos:
        lineas = (lineas_visibles(E, esp.cuentas, s) if solo_visibles
                  else dict(zip(NOMBRES, LINEAS[s])))
        for nombre, e in lineas.items():
            if not lo < e < hi:
                continue
            if nombre == "Lα" and e < 2:
                blandas.append((s, e))
            elif not (nombre == "Lβ" and e < 2):
                candidatos.append((f"{s} {nombre}", e, NOMBRES.index(nombre) % 2))
    grupo: list[tuple[str, float]] = []
    for s, e in sorted(blandas, key=lambda b: b[1]) + [("", np.inf)]:
        if grupo and e - grupo[-1][1] > 0.1:
            candidatos.append(("/".join(g[0] for g in grupo) + " L",
                               float(np.mean([g[1] for g in grupo])), 0))
            grupo = []
        grupo.append((s, e))

    def altura(e):
        z = suaves[(E > e - 0.06) & (E < e + 0.06)]
        return float(z.max()) if len(z) else 0.0

    todos = sorted(((orden, -altura(e), t, e) for t, e, orden in candidatos
                    if t not in c.ocultos))
    quedan: list[Rotulo] = []
    for _, menos, t, e in todos:
        if all(abs(e - q.energia) > 0.016 * (hi - lo) for q in quedan):
            quedan.append(Rotulo(t, e, -menos))
    return sorted(quedan, key=lambda q: q.energia)


def sin_pico(esp: Espectro, elementos: tuple[str, ...]) -> list[str]:
    """Elementos pedidos que no tienen ningún pico claro."""
    E = energia(esp)
    return [s for s in elementos if not lineas_visibles(E, esp.cuentas, s)]


# ------------------------------------------------------------- figura


class Dibujo(NamedTuple):
    """Lo que la ventana necesita para responder al mouse."""
    marco: tuple[float, float, float, float] | None = None  # del espectro, en la figura
    textos: tuple = ()  # rótulos (Text de matplotlib) que se pueden quitar
    espectro: object = None  # ejes
    ampliacion: object = None


def _curva(ax, E, y, lo, hi, est: Estilo):
    """Dibuja el espectro entre dos energías."""
    z = (E >= lo) & (E <= hi)
    if est.relleno:
        ax.fill_between(E[z], y[z], color=est.color, alpha=0.35, lw=0)
    ax.plot(E[z], y[z], color=est.color, lw=est.ancho_linea)
    ax.set_xlim(lo, hi)


def _rotular(ax, lista: list[Rotulo], alto_pt: float, fuente: float, maximo: float,
             alto: tuple[float, float] | None) -> list:
    """Fija la escala vertical y escribe los rótulos.

    En automático deja lugar arriba para que entren; si el zoom corta un pico, su rótulo queda
    junto al borde de arriba.
    """
    largos = [(0.62 * len(r.texto) * fuente + 8) / alto_pt for r in lista]
    if alto is None:
        alto = 0.0, max([1.08 * maximo] + [r.altura / max(1 - largo, 0.3)
                                           for r, largo in zip(lista, largos)]) or 1.0
    ax.set_ylim(*alto)
    return [ax.annotate(r.texto, (r.energia, min(r.altura, alto[1] - largo * (alto[1] - alto[0]))),
                        xytext=(0, 4), textcoords="offset points", ha="center", va="bottom",
                        fontsize=fuente, rotation=90)
            for r, largo in zip(lista, largos) if r.altura >= alto[0]]


def _lugar_libre(ax, E, y, lista, alto_pt, fuente, margen, ancho) -> float:
    """Posición horizontal donde el inset tapa menos."""
    (lo, hi), (abajo, tope) = ax.get_xlim(), ax.get_ylim()
    z = (E >= lo) & (E <= hi)
    fx = np.r_[E[z], [r.energia for r in lista]]
    fy = np.r_[y[z], [r.altura for r in lista]]
    fx, fy = (fx - lo) / (hi - lo), (fy - abajo) / (tope - abajo)
    if lista:
        fy[-len(lista):] += [0.62 * len(r.texto) * fuente / alto_pt for r in lista]
    lugares = np.linspace(margen + 0.01, max(0.98 - ancho, margen + 0.02), 40)
    tapa = np.array([max(fy[(fx > a - margen) & (fx < a + ancho + 0.01)], default=0)
                     for a in lugares])
    buenos = lugares[tapa <= max(tapa.min() + 0.02, 0.4)]
    return float(buenos[len(buenos) // 2])


def dibujar_espectro(fig, marco, esp: Espectro, c: Contenido, est: Estilo) -> Dibujo:
    """El espectro y su inset, en el marco (x, y, ancho, alto) de la figura."""
    x0, y0, w, h = marco
    ancho, alto = fig.get_size_inches()
    alto_pt = 72 * alto * h
    E, y = energia(esp), suavizar(esp.cuentas, c.suavizado)

    ax = fig.add_axes(marco)
    _curva(ax, E, y, *c.vista, est)
    lista = rotulos(esp, c, *c.vista, est.solo_visibles)
    util = y[(E > max(c.vista[0], 0.15)) & (E <= c.vista[1])]  # antes está el pico de ruido
    textos = _rotular(ax, lista, alto_pt, est.fuente_picos, util.max() if len(util) else 1, c.alto)
    ax.set_xlabel("Energía (keV)", fontsize=est.fuente)
    ax.set_ylabel("Cuentas", fontsize=est.fuente)
    ax.set_title("Espectro EDS", fontsize=1.08 * est.fuente, y=1)  # y fijo: dibuja más rápido
    ax.tick_params(labelsize=0.85 * est.fuente)

    ins = None
    if c.ampliar:
        chica = 0.8 * est.fuente_picos
        aw, ah = c.tamano
        fx, fy = c.lugar or (
            _lugar_libre(ax, E, y, lista, alto_pt, est.fuente_picos,
                         4.5 * chica / (72 * ancho * w), aw), 0.95 - ah)
        ins = fig.add_axes([x0 + fx * w, y0 + fy * h, aw * w, ah * h], zorder=5)
        _curva(ins, E, y, *c.zona, est)
        z = y[(E >= c.zona[0]) & (E <= c.zona[1])]
        cerca = rotulos(esp, c, *c.zona, est.solo_visibles)
        textos += _rotular(ins, cerca, ah * alto_pt, chica, z.max() if len(z) else 1, c.zona_alto)
        ins.tick_params(labelsize=chica)
        ins.set_title("", y=1)
    return Dibujo(marco, tuple(textos), ax, ins)


def dibujar(fig, img: im.Imagen | None, esp: Espectro | None, cuant: Cuantificacion | None,
            c: Contenido, est: Estilo, limites: tuple[float, float] | None = None) -> Dibujo:
    """Arma la figura completa. Las medidas salen del tamaño de las letras.

    `limites`: valores de la imagen que van a negro y a blanco (si no, salen del contraste).
    """
    fig.clear()
    ancho, alto = fig.get_size_inches()
    pt_x, pt_y = 1 / (72 * ancho), 1 / (72 * alto)  # un punto, en fracción de la figura
    titulo = est.ver_titulo and c.titulo
    arriba = 1 - (2.1 * est.fuente_titulo if titulo else 8) * pt_y
    if titulo:
        fig.text(0.5, 1 - 0.6 * est.fuente_titulo * pt_y, c.titulo, ha="center", va="top",
                 fontsize=est.fuente_titulo, parse_math=False)
    techo = arriba - (2.0 * est.fuente * pt_y if esp else 0)  # lugar para «Espectro EDS»
    izquierda = 12 * pt_x
    if img is not None:
        parte = est.parte_imagen / 100 if esp else 1 - 2 * izquierda
        ax = fig.add_axes([izquierda, 12 * pt_y, parte, techo - 12 * pt_y])
        lo, hi = limites or im.limites_contraste(img.datos,
                                                 (est.contraste_min, est.contraste_max))
        ax.imshow(img.datos, cmap="gray", vmin=lo, vmax=hi, interpolation="lanczos")
        ax.set_anchor("N")
        ax.set_axis_off()
        if est.ver_escala:
            im.dibujar_barra_escala(ax, img, est.fuente_escala)
        izquierda += parte
    if esp is None:
        return Dibujo()

    x0 = izquierda + 5.5 * est.fuente * pt_x
    w = 1 - 16 * pt_x - x0
    base = 10 * pt_y
    if est.ver_nota and c.nota.strip():
        renglones = c.nota.strip().split("\n")
        h = 1.35 * est.fuente_tabla * 0.92 * len(renglones) * pt_y
        fig.text(x0 + w / 2, base + h, "\n".join(renglones), ha="center", va="top",
                 fontsize=0.92 * est.fuente_tabla, linespacing=1.25, parse_math=False)
        base += h + 10 * pt_y
    if cuant is not None and est.ver_tabla:
        h = 1.65 * est.fuente_tabla * (len(cuant.filas) + 1) * pt_y
        at = fig.add_axes([x0, base, w, h])
        at.set_axis_off()
        tabla = at.table(cellText=[[s, f"{p:.1f}", f"{a:.1f}"] for s, p, a in cuant.filas],
                         colLabels=["Elemento", "% en peso", "% atómico"], cellLoc="center",
                         bbox=[0, 0, 1, 1])
        tabla.auto_set_font_size(False)
        tabla.set_fontsize(est.fuente_tabla)
        base += h + 8 * pt_y
    y0 = base + 3.6 * est.fuente * pt_y
    if techo - y0 < 0.15 or w < 0.15:
        raise ValueError("El contenido no entra en la figura: aumentar su tamaño o reducir el de las letras.")
    return dibujar_espectro(fig, (x0, y0, w, techo - y0), esp, c, est)


def imagen_reducida(img: im.Imagen, ancho: float, alto: float) -> im.Imagen:
    """Copia con los píxeles justos para verla en ese tamaño (vista previa más rápida)."""
    from PIL import Image as PILImage

    filas, cols = img.datos.shape
    k = min(1.0, ancho / cols, alto / filas)
    if k == 1:
        return img
    datos = np.asarray(PILImage.fromarray(img.datos.astype(np.float32)).resize(
        (max(round(cols * k), 1), max(round(filas * k), 1)), PILImage.Resampling.LANCZOS))
    return img._replace(datos=datos, pixel=img.pixel * cols / datos.shape[1])
