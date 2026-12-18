"""Qué se hizo y cómo: explicación de cada paso de la figura, con los valores de este análisis.

Son los textos que muestra la pantalla «¿Cómo se hizo?» y los que se guardan en
…_metodologia.txt. Cada paso es (qué se hizo, cómo se hizo, funciones del programa que lo hacen)
y, si tiene gráfico, la función que lo dibuja. Los valores salen de las mismas funciones que
arman la figura (eds_core.py e imagen.py): si ahí cambia un criterio, hay que revisar el texto.
"""

from __future__ import annotations

import math

import numpy as np

import eds_core as ec
import imagen as im
from lineas import LINEAS, NOMBRES
from pantalla_como import documento, guardar  # noqa: F401  (se usan como mt.documento, mt.guardar)


def _n(x: float, cifras: int = 4) -> str:
    """Número con coma decimal y `cifras` significativas."""
    if x == 0 or not math.isfinite(x):
        return "0" if x == 0 else "—"
    dec = max(0, cifras - 1 - math.floor(math.log10(abs(x))))
    return f"{x:.{dec}f}".replace(".", ",")


def _imagen(img: im.Imagen, est: ec.Estilo) -> str:
    """Escala, barra y contraste de la imagen TEM."""
    filas, cols = img.datos.shape
    lineas = [f"Archivo: {img.ruta.name}, de {cols} × {filas} píxeles.", ""]
    if img.unidad == "nm":
        largo = im.largo_redondo(cols * img.pixel / 8)
        lineas += [
            f"Escala: 1 píxel = {_n(img.pixel)} nm (la del archivo, o la que se escribió en la ventana).",
            f"Ancho de la imagen = {cols} · {_n(img.pixel)} = {_n(cols * img.pixel)} nm",
            "",
            "Barra de escala: el largo redondo (1, 2 o 5, por 10, 100…) más grande que no pase de un "
            "octavo del ancho.",
            f"  {_n(cols * img.pixel)} / 8 = {_n(cols * img.pixel / 8)} nm  →  barra de {largo:g} nm = "
            f"{_n(largo / img.pixel)} píxeles"]
    else:
        lineas.append("La imagen no trae la escala: no se dibuja la barra.")
    lo, hi = im.limites_contraste(img.datos, (est.contraste_min, est.contraste_max))
    return "\n".join(lineas + [
        "",
        f"Contraste: el {_n(est.contraste_min, 2)} % de píxeles más oscuros va a negro y el "
        f"{_n(100 - est.contraste_max, 2)} % más claro va a blanco. Entre los dos, el gris es proporcional.",
        f"  Negro: {_n(lo)} o menos.   Blanco: {_n(hi)} o más.",
        "Cambia cómo se ve, no los datos del archivo."])


def _espectro(esp: ec.Espectro, c: ec.Contenido) -> str:
    """De canales a energía, y el suavizado."""
    E = ec.energia(esp)
    lineas = [
        f"Archivo: {esp.ruta.name}, con {len(E)} puntos entre {_n(float(E[0]))} y {_n(float(E[-1]))} keV.",
        "",
        "El haz de electrones hace que cada elemento emita rayos X de energías fijas, que lo "
        "identifican. El detector cuenta cuántos llegan de cada energía: las cuentas.",
        ""]
    if esp.ev_canal is None:
        lineas.append("El archivo ya trae la energía de cada punto.")
    else:
        lineas += [
            "El archivo trae canales (casilleros de energía). Para pasar a energía:",
            "  E = canal · ancho del canal / 1000     E en keV, ancho en eV",
            f"  Ancho del canal = {_n(esp.ev_canal)} eV (del .spc, o el que se escribió en la ventana)"]
    lineas += ["", f"Suavizado: cada punto se dibuja como el promedio de {c.suavizado} canales vecinos."
               if c.suavizado > 1 else "Sin suavizar: se dibujan los datos tal cual."]
    if c.suavizado > 1:
        lineas.append("Es solo para el dibujo: no cambia la cuantificación ni qué picos se reconocen.")
    return "\n".join(lineas)


def _rotulado(solo_visibles: bool) -> str:
    """El criterio general para poner un rótulo."""
    lineas = [
        "Idea: las energías que emite cada elemento están en tablas (base xraydb). Para cada elemento "
        "de la lista, el programa mira si hay un pico en esas energías. No busca elementos: los de la "
        "lista salen del archivo del equipo o los escribe quien arma la figura.",
        "",
        "Nombres: la letra dice en qué capa del átomo quedó el hueco (K, L o M); α y β, desde dónde "
        "vino el electrón que lo llenó. La α es la más intensa."]
    if solo_visibles:
        lineas += [
            "",
            "Cálculo, para cada elemento:",
            "  1. Línea principal (Kα): se promedian las cuentas en el centro y a los dos costados.",
            "     sobresale = centro − promedio de los costados",
            "     Se rotula si sobresale más de 4 veces el ruido.",
            "     ruido: lo que varían por azar esos promedios. Al contar N rayos X, el azar es √N, y "
            "baja al promediar varios canales.",
            "     ruido = √( centro / n + (izquierda + derecha) / (2 · n costados) )     n: cantidad "
            "de canales promediados",
            "  2. Si está, las demás líneas del elemento se rotulan cuando superan el fondo de la zona "
            "(también 4 veces el ruido). Se les pide menos porque suelen caer al costado de otro pico.",
            "  3. Si la Kα pasa de 12 keV puede no aparecer, por el voltaje o el detector: entonces "
            "se prueba con la Lα, y después con la M."]
    else:
        lineas += ["", "«Rotular solo los picos que se ven» está desactivado: se rotulan todas las "
                       "líneas de los elementos de la lista, haya o no un pico."]
    return "\n".join(lineas + [
        "",
        "En el dibujo, las L de elementos casi juntas van en un solo rótulo («Fe/Co L»). Si dos "
        "rótulos se pisan, queda el de la línea más fuerte.",
        "",
        "Cuidado: un pico puede coincidir con la energía de un elemento y ser de otro. El rótulo no "
        "lo identifica por sí solo."])


def _principal(E: np.ndarray, cuentas: np.ndarray, elemento: str) -> tuple[str, float] | None:
    """(nombre, energía) de la línea que decide si el elemento se rotula."""
    posibles = {n: e for n, e in zip(NOMBRES, LINEAS[elemento]) if 0 < e < E[-1]}
    vistas = ec.lineas_visibles(E, cuentas, elemento)
    orden = [n for n in ("Kα", "Lα", "M") if n in posibles]
    nombre = next((n for n in orden if n in vistas), orden[0] if orden else None)
    return (nombre, posibles[nombre]) if nombre else None


def _elemento(esp: ec.Espectro, elemento: str, solo_visibles: bool) -> str:
    """La prueba de un elemento, con sus números."""
    E = ec.energia(esp)
    principal, vistas = _principal(E, esp.cuentas, elemento), ec.lineas_visibles(E, esp.cuentas, elemento)
    if principal is None:
        return "Sus líneas quedan fuera del rango del espectro."
    nombre, e = principal
    s = ec.medir_sobre_costados(E, esp.cuentas, e)
    w = ec.ancho_pico(e)
    lineas = [
        f"Línea principal: {nombre}, en {_n(e)} keV.",
        f"Ancho que suele tener un pico ahí (a media altura): {_n(1000 * w, 3)} eV.",
        "",
        f"  Centro = {_n(s.centro)} cuentas por canal",
        f"  Costados = {_n(s.izquierda)} y {_n(s.derecha)}; promedio {_n(s.costados)}",
        f"  Sobresale = {_n(s.centro)} − {_n(s.costados)} = {_n(s.centro - s.costados)}",
        f"  Ruido = {_n(s.ruido, 3)}",
        f"  Sobresale {_n((s.centro - s.costados) / s.ruido, 3)} veces el ruido. Hacen falta más de "
        f"{ec.VECES_RUIDO}: {'se ve' if nombre in vistas else 'no hay un pico claro'}.",
        ""]
    otras = [f"{n} ({_n(v)} keV)" for n, v in vistas.items() if n != nombre]
    if nombre in vistas:
        lineas.append("También superan el fondo: " + ", ".join(otras) + "." if otras else
                      "Ninguna otra de sus líneas supera el fondo.")
    else:
        lineas.append("Que no haya un pico claro no prueba que el elemento no esté." + (
            "" if solo_visibles else " Se rotula igual, porque así está elegido en «Aspecto…»."))
    return "\n".join(lineas + [
        "", "En el gráfico: en azul, la zona del centro; en gris, los costados. Las líneas de puntos "
            "son las otras energías del elemento."])


def dibujar_elemento(fig, esp: ec.Espectro, elemento: str) -> None:
    """El espectro alrededor de la línea principal, con las zonas que se promedian."""
    fig.clear()
    ax = fig.add_subplot()
    fig.subplots_adjust(left=0.08, right=0.98, top=0.97, bottom=0.16)
    E = ec.energia(esp)
    principal = _principal(E, esp.cuentas, elemento)
    ax.set_xlabel("Energía (keV)")
    ax.set_ylabel("Cuentas")
    if principal is None:
        return
    nombre, e = principal
    w = ec.ancho_pico(e)
    zona = (E > e - 5 * w) & (E < e + 5 * w)
    ax.step(E[zona], esp.cuentas[zona], where="mid", color="black", lw=1)
    ax.axvspan(e - 0.25 * w, e + 0.25 * w, color="#1f77b4", alpha=0.35, lw=0, label=f"{nombre}: centro")
    ax.axvspan(e - 1.3 * w, e - w, color="#888888", alpha=0.4, lw=0, label="costados")
    ax.axvspan(e + w, e + 1.3 * w, color="#888888", alpha=0.4, lw=0)
    s = ec.medir_sobre_costados(E, esp.cuentas, e)
    ax.hlines(s.costados, e - 1.3 * w, e + 1.3 * w, color="#555", ls="--", lw=1)
    for n, v in zip(NOMBRES, LINEAS[elemento]):
        if n != nombre and e - 5 * w < v < e + 5 * w:
            ax.axvline(v, color="#d62728", ls=":", lw=1.2, label=n)
    ax.set_xlim(e - 5 * w, e + 5 * w)
    ax.set_ylim(0, None)
    ax.legend(frameon=False)


def _tabla(cuant: ec.Cuantificacion) -> str:
    """De dónde sale la tabla y cómo se relacionan sus dos columnas."""
    return "\n".join([
        f"Archivo: {cuant.ruta.name}." + (f"  Método: {cuant.metodo}." if cuant.metodo else ""),
        "",
        "Los porcentajes los calculó el programa del equipo (EDAX). Acá solo se copian.",
        "",
        "Las dos columnas dicen lo mismo de otra manera:",
        "  % atómico: de cada 100 átomos, cuántos son de ese elemento.",
        "  % en peso: de cada 100 gramos, cuántos son de ese elemento.",
        "  % atómico = (% en peso / M) / Σ (% en peso / M) · 100     M: masa atómica; Σ: suma sobre "
        "todos los elementos",
        ""] + [f"  {s}:  {_n(p, 3)} % en peso,  {_n(a, 3)} % atómico" for s, p, a in cuant.filas] + [
        "",
        "Incluye todo lo que el equipo tuvo en cuenta: también la grilla (Cu) y el carbono, si están "
        "en la lista."])


def _relacion(cuant: ec.Cuantificacion, nota: str) -> str:
    """La cuenta de cada relación atómica escrita en los comentarios."""
    valores = {f[0]: f[2] for f in cuant.filas}
    lineas = ["Compara solo algunos elementos, dejando afuera a los demás (la grilla, por ejemplo).",
              "", "  parte de cada uno = 100 · % atómico / suma de los % atómicos elegidos", ""]
    for elementos in _relaciones(cuant, nota):
        total = sum(valores[s] for s in elementos)
        lineas += [f"  {s}:  100 · {_n(valores[s], 3)} / {_n(total, 4)} = {100 * valores[s] / total:.0f}"
                   for s in elementos] + [""]
    return "\n".join(lineas).rstrip()


def _relaciones(cuant: ec.Cuantificacion, nota: str) -> list[tuple[str, ...]]:
    """Los elementos de cada relación atómica que sigue en los comentarios tal como se calculó."""
    halladas = []
    for renglon in nota.splitlines():
        if renglon.startswith("Relación atómica ") and " = " in renglon:
            elementos = tuple(renglon[len("Relación atómica "):].split(" = ")[0].split(":"))
            try:
                if ec.relacion_atomica(cuant, elementos) == renglon.strip():
                    halladas.append(elementos)
            except ValueError:
                pass
    return halladas


def pasos_figura(img: im.Imagen | None, esp: ec.Espectro | None, cuant: ec.Cuantificacion | None,
                 c: ec.Contenido, est: ec.Estilo) -> list[tuple]:
    """Los pasos de la figura, en orden. Vacío si no hay nada abierto."""
    pasos = []
    if img is not None:
        pasos.append(("Se leyó la imagen TEM", _imagen(img, est),
                      (im.cargar_imagen, im.limites_contraste, im.largo_redondo)))
    if esp is not None:
        pasos.append(("Se leyó el espectro EDS", _espectro(esp, c),
                      (ec.leer_espectro, ec.energia, ec.suavizar)))
        if c.elementos:
            pasos.append(("Se rotularon los picos", _rotulado(est.solo_visibles),
                          (ec.rotulos, ec.lineas_visibles)))
        E = ec.energia(esp)
        for s in c.elementos:
            vistas = ec.lineas_visibles(E, esp.cuentas, s)
            pasos.append((f"{s}: " + (", ".join(vistas) if vistas else "sin un pico claro"),
                          _elemento(esp, s, est.solo_visibles),
                          (ec.lineas_visibles, ec.medir_sobre_costados, ec.supera_fondo),
                          lambda fig, s=s: dibujar_elemento(fig, esp, s)))
        if c.ampliar:
            pasos.append(("Se agregó el inset", f"Es el mismo espectro, ampliado entre {_n(c.zona[0], 3)} "
                          f"y {_n(c.zona[1], 3)} keV. No se recalcula nada: cambian los límites de los "
                          "ejes.", (ec.dibujar_espectro,)))
    if cuant is not None:
        pasos.append(("Se copió la cuantificación", _tabla(cuant), (ec.leer_cuantificacion,)))
        if _relaciones(cuant, c.nota):
            pasos.append(("Se calculó la relación atómica", _relacion(cuant, c.nota),
                          (ec.relacion_atomica,)))
    return pasos
