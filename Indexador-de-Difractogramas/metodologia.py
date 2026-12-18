"""Qué se hizo y cómo: explicación y gráfico de cada cálculo, con los valores de este análisis.

Son los que muestra la pantalla «¿Cómo se hizo?» y, sin los gráficos, los que se guardan en
…_metodologia.txt. Cada paso es (qué se hizo, cómo se hizo, funciones del programa que lo hacen,
función que dibuja el gráfico). Todo sale de las mismas funciones y constantes que usa el
análisis (xrd_core.py y cod.py): si ahí cambia un criterio, hay que revisar la explicación.
"""

from __future__ import annotations

import math

import numpy as np
from matplotlib.figure import Figure
from scipy.signal import peak_prominences

import cod
import xrd_core as dx
from pantalla_como import documento, guardar  # noqa: F401  (se usan como mt.documento, mt.guardar)

GRIS = "#9a9a9a"
c = dx._coma  # número con coma decimal: c(valor, decimales)


def _g(v: float) -> str:
    """Número corto, con coma decimal."""
    return f"{v:g}".replace(".", ",")


def _potencia(v: float) -> str:
    """Número grande como 5,3 · 10⁶."""
    e = math.floor(math.log10(v))
    return f"{c(v / 10 ** e, 1)} · 10" + str(e).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))


# ------------------------------------------------------------- gráficos


def _ejes(fig: Figure, alturas):
    """Prepara la figura con los paneles pedidos, uno debajo del otro."""
    fig.clear()
    ejes = fig.subplots(len(alturas), 1, sharex=True, squeeze=False,
                        gridspec_kw={"height_ratios": alturas, "hspace": 0.0})[:, 0]
    for ax in ejes:
        ax.tick_params(direction="in", top=True, right=True, which="both")
    ejes[-1].set_xlabel(r"$2\theta$ ($^\circ$)")
    fig.subplots_adjust(left=0.08, right=0.98, top=0.97, bottom=0.15)
    return ejes


def dibujar_fondo(fig: Figure, m: dx.Medicion) -> None:
    """Las primeras vueltas del fondo, la final, y cuánto pesó cada punto."""
    vueltas = list(dx.pasos_fondo(m))
    fondo, peso = vueltas[-1]
    ax, ap = _ejes(fig, (3, 1))
    ax.plot(m.x, m.y, ".", ms=2, color=GRIS, label="datos")
    mostrar = [i for i in (0, 1, 2, 4) if i < len(vueltas) - 1]
    for i, color in zip(mostrar, ("#c6dbef", "#9ecae1", "#4292c6", "#08519c")):
        ax.plot(m.x, vueltas[i][0], color=color, lw=1.3, label=f"vuelta {i + 1}")
    ax.plot(m.x, fondo, color="#ff8c00", lw=2, label=f"final (vuelta {len(vueltas)})")
    ax.set_ylabel("cuentas")
    ax.legend(frameon=False, fontsize=9)
    ap.fill_between(m.x, 0, peso, color="#ff8c00", alpha=0.5, lw=0)
    ap.set_ylim(0, 1.1)
    ap.set_ylabel("peso w")


def dibujar_deteccion(fig: Figure, m: dx.Medicion, k: float) -> None:
    """Datos suavizados y señal/ruido, con los máximos aceptados y los descartados por poco."""
    s = dx.calcular_senal(m)
    det = dx.principales(m, s, k)
    casi = np.setdiff1d(dx.principales(m, s, k / 2), det)
    ax, ar = _ejes(fig, (1, 1.4))
    ax.plot(m.x, m.y, ".", ms=2, color=GRIS, label="datos")
    ax.plot(m.x, s.suave, color="#1f77b4", lw=1, label="datos suavizados")
    ax.plot(m.x, s.fondo, color="#ff8c00", lw=1.5, label="fondo")
    ax.set_ylabel("cuentas")
    ax.legend(frameon=False, fontsize=9)
    ar.plot(m.x, s.relacion, color="#1f77b4", lw=0.8)
    for ind, color, texto in ((det, "#d62728", f"aceptados: prominencia ≥ {_g(k)}"),
                              (casi, GRIS, f"descartados: entre {_g(k / 2)} y {_g(k)}")):
        if len(ind):
            prom = peak_prominences(s.relacion, ind)[0]
            alto = s.relacion[ind]
            ar.vlines(m.x[ind], alto - prom, alto, color=color, lw=2)
            ar.plot(m.x[ind], alto, "v", ms=6, color=color, label=texto)
    for i, t in enumerate(dx._dobles(m, m.x[det])):
        ar.axvline(t, color="#2ca02c", ls="--", lw=1,
                   label=None if i else "segundo pico, al costado de otro")
    ar.axhline(0, color="black", lw=0.5)
    ar.set_yscale("symlog", linthresh=10)  # lineal hasta 10, logarítmica más arriba
    ar.set_ylabel("señal / ruido")
    ar.legend(frameon=False, fontsize=9)


def _grupo(picos, i: int) -> list[int]:
    """Los picos que se ajustaron junto con el pico i (él incluido)."""
    return next(g for g in dx.grupos_de_ajuste([q.dos_theta for q in picos]) if i in g)


def _resto(m: dx.Medicion, picos, i: int, fondo: np.ndarray):
    """(zona del ajuste, curva ajustada, resto en veces el ruido, χ² reducido) del pico i."""
    grupo = _grupo(picos, i)
    zona = ((m.x >= picos[grupo[0]].dos_theta - dx.MARGEN_AJUSTE)
            & (m.x <= picos[grupo[-1]].dos_theta + dx.MARGEN_AJUSTE))
    total = dx.curva_ajuste(m, picos, fondo)[zona]
    resto = (m.y[zona] - total) / np.sqrt(np.maximum(m.y[zona], 1))
    return zona, total, resto, float((resto ** 2).sum()) / max(zona.sum() - 2 - 4 * len(grupo), 1)


def _dentro(m: dx.Medicion, picos, i: int, fondo: np.ndarray) -> str:
    """Porcentaje de puntos de la zona cuyo resto está entre −2 y +2 veces el ruido."""
    return f"{100 * np.mean(np.abs(_resto(m, picos, i, fondo)[2]) <= 2):.0f}"


def dibujar_pico(fig: Figure, m: dx.Medicion, picos, i: int, fondo: np.ndarray) -> None:
    """El pico separado en fondo, Kα1 y Kα2, y abajo lo que falta explicar."""
    p = picos[i]
    zona, total, resto, _ = _resto(m, picos, i, fondo)
    x = m.x[zona]
    ax, *abajo = _ejes(fig, (3, 1) if p.ajustado else (1,))
    ax.plot(x, m.y[zona], "o", ms=3.5, mfc="white", color=GRIS, label="datos")
    ax.plot(x, fondo[zona], color="#ff8c00", lw=1.5, label="fondo")
    ax.set_ylabel("cuentas")
    if not p.ajustado:
        ax.axvline(p.dos_theta, color="#d62728", lw=1, label="máximo de los datos suavizados")
        if p.prueba:
            x0, alt, w, eta, b0, b1 = p.prueba
            base = fondo[zona] + b0 + b1 * (x - x0)
            rechazado = dx.Pico(x0, 0, 0, alt, 0, 0, w, 0, eta, 0, "", True)
            ax.plot(x, base + dx.perfil(x, rechazado, m.radiacion), color="black", lw=1.5, ls=":",
                    label="ajuste rechazado" + (" (solo este pico)" if len(_grupo(picos, i)) > 1
                                                 else ""))
        ax.legend(frameon=False, fontsize=9)
        return
    base = fondo[zona] + p.base + p.pendiente * (x - p.dos_theta)
    ka2 = float(dx.posicion_ka2(p.dos_theta, m.radiacion))
    for x0, alt, color, texto in ((p.dos_theta, p.altura, "#1f77b4", "Kα1"),
                                  (ka2, m.radiacion.relacion * p.altura, "#2ca02c", "Kα2")):
        ax.fill_between(x, base, base + dx.pseudo_voigt(x, x0, alt, p.fwhm, p.eta),
                        color=color, alpha=0.35, lw=0, label=texto)
    ax.plot(x, base, color="#ff8c00", lw=1, ls="--", label="fondo corregido")
    ax.plot(x, total, color="black", lw=1.5, label="suma")
    ax.legend(frameon=False, fontsize=9)
    ar, = abajo
    tope = max(4, 1.1 * float(np.abs(resto).max()))
    ar.axhspan(-2, 2, color="#dddddd")
    ar.plot(x, resto, ".", ms=4, color="black")
    ar.set_ylabel("resto / ruido")
    ar.set_ylim(-tope, tope)


def dibujar_lineas(fig: Figure, f: dx.FaseXRD, color: str) -> None:
    """Las líneas calculadas de la ficha: posición e intensidad."""
    ax, = _ejes(fig, (1,))
    ax.vlines(f.dos_theta, 0, f.intensidad, color=color, lw=1.5)
    for t, i, h in zip(f.dos_theta, f.intensidad, f.hkl):
        if i >= 10:
            ax.annotate(h, (t, i), xytext=(0, 3), textcoords="offset points", ha="center",
                        rotation=90, fontsize=9, color=color)
    ax.set_ylim(0, 125)
    ax.set_ylabel("intensidad calculada (%)")


def dibujar_diferencias(fig: Figure, t: dx.Traza, colores, tolerancia: float) -> None:
    """Diferencia en d de cada pico con su plano, y la que se espera según el corrimiento."""
    ax, = _ejes(fig, (1,))
    ax.axhspan(-tolerancia, tolerancia, color="#eeeeee")
    ax.axhline(0, color="black", lw=0.5)
    ax.set_ylabel("d medida − d ficha (%)")
    ax.set_xlim(t.medicion.x[0], t.medicion.x[-1])
    ax.set_ylim(-1.4 * tolerancia, 1.4 * tolerancia)
    for j, (f, r) in enumerate(zip(t.fases, t.indexado.resumen)):
        color, esperado = dx.color_fase(colores, f), dx.correr(f, r.corrimiento)
        if r.corrimiento.a == r.corrimiento.c:
            ax.axhline(r.corrimiento.a, color=color, lw=1, label=f.fase.nombre)
        else:
            fuertes = f.intensidad >= dx.INTENSIDAD_MIN
            ax.plot(f.dos_theta[fuertes], esperado[fuertes], "_", ms=14, mew=1.5, color=color,
                    label=f.fase.nombre)
        for p, a in zip(t.picos, t.indexado.asignaciones):
            if a and a.fase == j:
                ax.plot(p.dos_theta, a.diferencia, "o", color=color,
                        mfc="white" if a.dudoso else color)
                ax.annotate(f.hkl[a.linea], (p.dos_theta, a.diferencia), xytext=(0, 7),
                            textcoords="offset points", ha="center", color=color, fontsize=9)
    ax.legend(frameon=False, fontsize=9, title="línea = diferencia esperada; punto = medida")


# --------------------------------------------------------------- textos


def _lectura(m: dx.Medicion) -> str:
    """Qué se leyó del archivo."""
    r = m.radiacion
    return "\n".join([
        f"Archivo: {m.ruta.name}, con {len(m.x)} puntos entre {c(m.x[0], 2)} y {c(m.x[-1], 2)}° (2θ).",
        "",
        "2θ es el ángulo entre el haz que llega y el que sale. Para cada 2θ, el equipo contó "
        "cuántos fotones llegaron: las cuentas.",
        "",
        f"Longitud de onda (λ): Kα1 = {c(r.ka1, 5)} Å y Kα2 = {c(r.ka2, 5)} Å ({r.origen}).",
        "El tubo emite las dos a la vez, así que cada pico es en realidad un par. La Kα2 tiene "
        f"{_g(r.relacion)} de la intensidad de la Kα1.",
        "",
        "De 2θ a distancia entre planos (ley de Bragg):",
        "  d = λ / (2 · sen θ)     con λ la de Kα1 y θ la mitad de 2θ",
    ] + [f"\nAviso: {a}" for a in m.avisos])


def _fondo(m: dx.Medicion) -> str:
    """Cómo se calculó el fondo."""
    vueltas = list(dx.pasos_fondo(m))
    peso = vueltas[-1][1]
    return "\n".join([
        "Idea: el fondo es una curva suave que pasa por el medio del ruido, sin meterse en los "
        "picos. Método arPLS.",
        "",
        "Cálculo:",
        "  1. Se busca la curva z que cumple dos cosas a la vez: pasar cerca de los datos y ser "
        "suave. Es la que da el menor valor de",
        "     Σ w · (y − z)²  +  λs · Σ (z″)²",
        "     y: los datos.  z: el fondo.  z″: cuánto se curva z.  Σ: suma sobre todos los puntos.",
        "     w: peso, cuánto cuenta cada punto (de 0 a 1).",
        "     λs: cuánto importa que sea suave. (No es la longitud de onda.)",
        "  2. En la vuelta 1 todos los puntos pesan 1, y la curva sube en los picos.",
        "  3. Los puntos que quedan por encima de la curva más que el ruido son picos: su peso baja "
        "hacia 0. El ruido se mide con los puntos que quedan por debajo.",
        "  4. Se repite hasta que los pesos casi no cambian.",
        "",
        "En esta medición:",
        f"  Suavidad S = {_g(m.suavidad)}°: el fondo no sigue nada más angosto que eso.",
        f"  λs = (S / (2π · paso))⁴ = {_potencia(dx.lambda_fondo(m))}     paso: distancia entre puntos, en °",
        f"  Vueltas: {len(vueltas)}.   Puntos que contaron (w > 0,5): {100 * np.mean(peso > 0.5):.0f} %",
        "",
        "Qué mirar: si la curva naranja sube debajo de un pico, aumentar la suavidad. Si no sigue "
        "una ondulación real, bajarla. En el panel de abajo, donde w vale 0 ese punto no contó.",
        "",
        "Referencia: Baek et al., Analyst 140 (2015) 250.",
    ])


def _deteccion(m: dx.Medicion, picos, k: float) -> str:
    """Cómo se detectaron los picos."""
    det = dx.principales(m, dx.calcular_senal(m), k)
    casi = np.setdiff1d(dx.principales(m, dx.calcular_senal(m), k / 2), det)
    return "\n".join([
        "Idea: un pico es un máximo que sobresale del ruido.",
        "",
        "Cálculo:",
        f"  1. Se suavizan los datos, promediando cada punto con sus vecinos a unos {_g(dx.SUAVIZADO)}° "
        "(promedio gaussiano). Solo para detectar: el ajuste usa los datos originales.",
        "  2. Ruido: al contar N fotones, el azar hace variar la cuenta en √N. Al suavizar, baja:",
        "     ruido = √( N / (2·√π·s) )     s: ancho del suavizado, en cantidad de puntos",
        "  3. Señal/ruido = (datos suavizados − fondo) / ruido. Es la curva de abajo: cuántas veces "
        "sobresale del ruido cada punto.",
        "  4. A cada máximo se le mide la prominencia (línea vertical): cuánto hay que bajar desde "
        "él antes de poder subir a otro más alto.",
        f"  5. Se acepta si la prominencia es al menos {_g(k)} (la «altura mínima» de la ventana) y el "
        f"ancho está entre {_g(m.criterios.ancho_min)} y {_g(m.criterios.ancho_max)}° (de «Criterios del "
        "ajuste»).",
        f"  6. Un pico pegado a otro (a {_g(dx.DIST_DOBLE[0])}–{_g(dx.DIST_DOBLE[1])}°) no llega a ser un "
        "máximo: se lo busca por la curvatura, que cambia donde hay un segundo pico (segunda "
        f"derivada, {_g(dx.K_DERIVADA)} veces su ruido). La Kα2 no se cuenta como otro pico.",
        "",
        "En esta medición:",
        f"  Aceptados: {len(det)}.   Al costado de otro: {len(dx._dobles(m, m.x[det]))}.   "
        f"Agregados a mano: {sum(p.origen == 'manual' for p in picos)}.   "
        f"Descartados por poco: {len(casi)}.   En la tabla: {len(picos)}.",
        "",
        "Qué mirar: si un triángulo gris es un pico real, bajar la altura mínima o agregarlo con "
        "clic derecho.",
    ])


def _ajuste(m: dx.Medicion, picos) -> str:
    """Cómo se ajusta la forma de los picos."""
    r = m.radiacion
    juntos = [g for g in dx.grupos_de_ajuste([p.dos_theta for p in picos]) if len(g) > 1]
    return "\n".join([
        "Idea: en vez de leer el máximo a ojo, se busca la curva que mejor pasa por los datos. Su "
        "posición, altura y ancho son los del pico.",
        "",
        f"Cálculo, con los datos originales a ±{_g(dx.MARGEN_AJUSTE)}° de cada pico:",
        "  1. Se arma una curva: fondo + una recta chica de corrección + el pico.",
        "  2. El pico es una pseudo-Voigt, una mezcla de dos formas de campana:",
        "     A · [ η · Lorentz + (1 − η) · Gauss ]",
        "     A: altura.  η (eta): qué parte es Lorentz, de 0 a 1.",
        "     Gauss = exp(−4 · ln 2 · u²)     Lorentz = 1 / (1 + 4u²)     u = (2θ − centro) / FWHM",
        "     FWHM: ancho del pico a la mitad de su altura. Es el mismo para las dos.",
        "     Gauss es la forma que suele dar el equipo; Lorentz, de colas más largas, la que dan los "
        "cristales chicos.",
        f"  3. Se le suma la Kα2: la misma forma, con {_g(r.relacion)} de la altura, en el ángulo que da "
        "la ley de Bragg con su λ.",
        "  4. Se cambian posición, altura, ancho y η hasta que sea mínima la suma de "
        "(datos − curva)² / N     N: cuentas de cada punto. Se divide por N porque el ruido de contar "
        "es √N.",
        "  5. Los picos que se solapan se ajustan juntos."
        + (f" Acá: {'; '.join(' con '.join(str(i + 1) for i in g) for g in juntos)}." if juntos else ""),
        "",
        "Errores (±): salen del ajuste, según cuánto puede moverse cada valor sin que la curva deje "
        "de pasar por los datos. No incluyen el cero del equipo ni la altura de la muestra.",
        "",
        "Un ajuste se acepta si cumple estos criterios (se cambian en «Criterios del ajuste…»): "
        f"{dx.texto_criterios(m.criterios)}. Si no, o si el cálculo no llega a un mínimo, se informa "
        "«sin ajuste» con el motivo.",
        "",
        "El gráfico y los números de cada pico están en los pasos que siguen.",
    ])


def _pico(t: dx.Traza, i: int, fondo: np.ndarray, tolerancia: float) -> str:
    """Resultado de un pico: posición, forma y plano."""
    m, p = t.medicion, t.picos[i]
    r, grupo = m.radiacion, _grupo(t.picos, i)
    lineas = ["POSICIÓN, ALTURA Y ANCHO", ""]
    if not p.ajustado:
        lineas += [
            "Sin ajuste. Motivo: " + (p.motivo + "." if p.motivo else
                                      "no está registrado, porque este análisis se guardó con una "
                                      "versión anterior del programa. «Buscar picos» lo recalcula."),
            "",
            f"Criterios para aceptar el ajuste: {dx.texto_criterios(m.criterios)}; y que el cálculo "
            "llegue a un mínimo. Se cambian en «Criterios del ajuste…», al lado de «Buscar picos».",
        ] + ([f"En el gráfico, en punteado, la curva que dio el ajuste rechazado: centro "
              f"{c(p.prueba[0], 3)}°, altura {p.prueba[1]:.0f} cuentas, FWHM {c(p.prueba[2], 3)}°."]
             if p.prueba else []) + [
            "",
            f"Se informa el máximo de los datos suavizados: 2θ = {c(p.dos_theta, 3)}°, ancho ≈ "
            f"{c(p.fwhm, 2)}°, d = {c(p.d, 4)} Å."]
    else:
        lineas += [
            "Curva ajustada: fondo + pseudo-Voigt (Kα1 + Kα2)"
            + (f", junto con {len(grupo) - 1} más porque se solapan." if len(grupo) > 1 else "."),
            "",
            "Resultado:",
            f"  2θ (Kα1) = {c(p.dos_theta, 3)} ± {c(p.err_dos_theta, 3)}°",
            f"  Altura A = {p.altura:.0f} cuentas.   η = {c(p.eta, 2)} (0 = Gauss, 1 = Lorentz)",
            f"  FWHM (ancho a la mitad de la altura) = {c(p.fwhm, 3)} ± {c(p.err_fwhm, 3)}°. Incluye el "
            "ancho que agrega el equipo.",
            f"  Área (Kα1 + Kα2) = {c(p.area, 1)} ± {c(p.err_area, 1)} cuentas·°",
            f"  d = λ / (2 · sen θ) = {c(r.ka1, 5)} / (2 · sen {c(p.dos_theta / 2, 3)}°) = {c(p.d, 4)} Å",
            f"  χ² reducido = {c(_resto(m, t.picos, i, fondo)[3], 2)}: promedio de (resto / ruido)². Cerca "
            "de 1, la curva explica los datos salvo el ruido.",
            f"  Puntos dentro de ±2 veces el ruido (banda gris de abajo): {_dentro(m, t.picos, i, fondo)} %. "
            "Si la diferencia fuera solo ruido, serían 95 %.",
        ]
    if not t.fases:
        return "\n".join(lineas)
    a, vent = t.indexado.asignaciones[i], float(dx._ventana(np.array([p.dos_theta]))[0])
    lineas += ["", "", "PLANO (hkl)", ""]
    if a is None:
        return "\n".join(lineas + [
            f"Sin asignar: ninguna fase agregada tiene un plano con d a menos de {_g(tolerancia)} % "
            "(más el margen por error de cero). Puede ser de una fase que falta agregar."])
    f, k = t.fases[a.fase], t.indexado.resumen[a.fase].corrimiento
    esperada = float(dx.correr(f, k)[a.linea])
    lineas += [
        f"{f.hkl[a.linea]} de {f.fase.nombre} ({f.fase.ruta.name}):",
        f"  d de la ficha = {c(f.d[a.linea], 4)} Å",
        f"  Diferencia = (d medida − d ficha) / d ficha = {c(a.diferencia, 2)} %",
        f"  Diferencia esperada, por el corrimiento de la fase ({dx.texto_corrimiento(k)}) = "
        f"{c(esperada, 2)} %",
        f"  Se aparta {c(abs(a.diferencia - esperada), 2)} %. Se admite {c(vent, 2)} %:",
        f"     {_g(dx.COINCIDENCIA)} + 100 · Δθ / tan θ     Δθ: {_g(dx.ERROR_CERO / 2)}° (en radianes), por "
        f"un error de {_g(dx.ERROR_CERO)}° en 2θ: cero del equipo o altura de la muestra. Pesa más a "
        "ángulos bajos.",
        "Entre los planos posibles gana el que menos se aparta; si empatan, el más intenso.",
    ]
    if math.isfinite(a.obs_calc):
        lineas += ["", f"Intensidad medida / calculada = {c(a.obs_calc, 2)}   (1 = la esperada, comparada "
                       "con los otros picos de la fase). Lejos de 1 puede ser orientación "
                       "preferencial o un pico de otra fase en el mismo lugar."]
    lineas += ["", f"Dudoso: {a.dudoso}." if a.dudoso else "No quedó como dudoso."]
    if t.indexado.otros[i]:
        lineas.append(f"Otros planos posibles: {t.indexado.otros[i]}")
    return "\n".join(lineas)


def _lineas_fase(f: dx.FaseXRD) -> str:
    """Cómo se calcularon las líneas de una ficha."""
    q = f.fase
    celda = ", ".join(f"{n} = {c(v, 4)} Å" for n, v in zip("abc", q.celda))
    angulos = ", ".join(f"{n} = {_g(round(v, 3))}°" for n, v in zip("αβγ", q.celda[3:]))
    return "\n".join([
        "Idea: con la celda y los átomos del .cif se calcula en qué ángulos tiene que haber picos y "
        "qué intensidad.",
        "",
        f"Ficha: {q.ruta.name} ({q.nombre}, {q.formula}, {q.grupo})",
        f"Celda: {celda}; {angulos}",
        "",
        "Cálculo:",
        "  1. Distancia de cada plano (hkl):  g = h·a* + k·b* + l·c*     d = 1 / |g|",
        "     a*, b*, c*: ejes de la red recíproca, que salen de la celda.",
        "  2. Ángulo del pico:  2θ = 2 · arcsen( λ / (2d) )",
        "  3. Factor de estructura, sumando los átomos de la celda:  F = Σ f · exp[2πi (h·x + k·y + l·z)]",
        "     F: cuánto difracta ese plano.  x, y, z: posición de cada átomo.  f: cuánto dispersa "
        "cada átomo (se aproxima por su número atómico × ocupación).",
        "  4. Intensidad = Σ |F|² · (1 + cos²2θ) / (sen²θ · cosθ)",
        "     La suma junta todos los planos con la misma d. El resto es el factor de Lorentz y "
        "polarización: el efecto de la geometría del equipo.",
        "  Se muestra en % de la línea más intensa.",
        "",
        f"Dieron {len(f.d)} líneas en el rango medido.",
        "Las intensidades son orientativas: no incluyen vibración de los átomos, absorción ni "
        "orientación preferencial.",
    ] + ([f"\nAviso sobre la ficha: {q.aviso}"] if q.aviso else []))


def _comparacion(t: dx.Traza, tolerancia: float) -> str:
    """Cómo se compararon las fases con los picos."""
    lineas = [
        "Idea: la red real puede ser un poco más grande o más chica que la de la ficha. Eso corre "
        "todos los picos de la fase de manera ordenada, no cada uno por su lado.",
        "",
        "Cálculo, para cada fase:",
        f"  1. Se prueban corrimientos de la red entre −{_g(tolerancia)} y +{_g(tolerancia)} % (la "
        "«diferencia máxima» de la ventana) y queda el que hace coincidir más picos, dando más "
        "peso a las líneas más intensas.",
        "  2. Si la celda tiene un eje distinto (hexagonal, trigonal o tetragonal) se prueba además "
        "correr a y c por separado. Se acepta solo si así se explican al menos "
        f"{dx.PICOS_POR_EJE} picos más: con más libertad siempre se coincide mejor, y eso solo no "
        "prueba nada.",
        "     Cada línea se corre según cuánto depende de c:",
        "     1/d² = [ (1 − w) / (1 + a)² + w / (1 + c)² ] / d_ficha²",
        "     w: parte que depende de c (0 en (110), 1 en (003)).  a y c: los corrimientos.",
        f"  3. Cada pico recibe el plano que menos se aparta de ese corrimiento. Se usan líneas de al "
        f"menos {_g(dx.INTENSIDAD_MIN)} % de intensidad calculada.",
        "  4. Un pico queda «dudoso» (símbolo vacío) si se aparta demasiado, si otro pico coincide "
        "mejor con el mismo plano, o si es más de 5 veces más intenso que lo calculado para una "
        "línea débil.",
        "",
        "Resultado:",
    ]
    for f, r in zip(t.fases, t.indexado.resumen):
        lineas.append(f"  {f.fase.nombre}: corrimiento {dx.texto_corrimiento(r.corrimiento)}; "
                      f"{r.explicados} picos; aparece el {100 * r.cobertura:.0f} % de la intensidad "
                      "calculada." + (f" Faltan líneas intensas: {', '.join(r.faltan)}."
                                      if r.faltan else ""))
    return "\n".join(lineas + [
        "",
        "Qué mirar: los puntos de cada fase tienen que caer sobre su línea. Si se apartan más a "
        "ángulos bajos, suele ser la altura de la muestra o el cero del equipo.",
        "Que una ficha coincida no prueba que sea esa fase: otra con la misma estructura y una celda "
        "parecida da los mismos picos."])


def _celda(t: dx.Traza, j: int) -> str:
    """Cómo se calculó la celda medida de una fase."""
    f, medida = t.fases[j], t.indexado.resumen[j].celda
    usados = [(i + 1, p, a) for i, (p, a) in enumerate(zip(t.picos, t.indexado.asignaciones))
              if a and a.fase == j and not a.dudoso]
    # ¿a y c se calcularon por separado? Si no, los dos cambian en la misma proporción
    v = {n: x for n, x, _ in medida.valores}
    separados = "c" in v and f.parte_c is not None and abs(
        v["c"] / v["a"] * f.fase.celda[0] / f.fase.celda[2] - 1) > 1e-9
    lineas = ["Idea: cada d medida, con su (hkl), dice cuánto mide la celda. De la ficha se usan los "
              "(hkl) y la forma de la celda, no su tamaño.", ""]
    if separados:
        lineas += [
            "La celda tiene dos lados distintos, a y c. Para cada pico:",
            "  (d_ficha / d)² = (1 − w) · X + w · Y",
            "  w: parte de esa línea que depende de c.  X = (a_ficha / a)².  Y = (c_ficha / c)².",
            "X e Y se buscan por cuadrados mínimos: los que mejor cumplen esa igualdad en todos los "
            "picos a la vez.", ""]
        lineas += [f"  pico {n}  ({f.hkl[a.linea]}):  d = {c(p.d, 4)} Å   w = {c(f.parte_c[a.linea], 2)}"
                   for n, p, a in usados]
    else:
        lineas += ["Se agranda o se achica toda la celda por igual. Cada pico da un valor:",
                   "  a = a_ficha · d / d_ficha" + ("     (en una red cúbica es lo mismo que "
                   "a = d · √(h² + k² + l²))" if len(medida.valores) == 1 else ""), ""]
        lineas += [f"  pico {n}  ({f.hkl[a.linea]}):  a = {c(f.fase.celda[0] * p.d / f.d[a.linea], 4)} Å"
                   for n, p, a in usados]
        lineas += ["", "Se combinan por cuadrados mínimos."]
    lineas += ["Los picos de ángulo alto pesan más: un error en el cero del equipo los afecta menos.",
               "", f"Celda medida: {dx.texto_celda_medida(medida)}",
               "Ficha: " + ", ".join(f"{n} = {c(dict(zip('abc', f.fase.celda))[n], 3)} Å"
                                     for n in v), ""]
    if any(e is not None for _, _, e in medida.valores):
        lineas.append("El ± mide cuánto discrepan los picos entre sí (se informa 0,001 Å como "
                      "mínimo). No incluye el cero del equipo ni la altura de la muestra.")
    else:
        lineas.append("No lleva ± porque no sobran picos para comparar.")
    return "\n".join(lineas + ["No es un refinamiento Rietveld: usa solo las posiciones de los picos."])


# ---------------------------------------------------------------- pasos


def pasos_xrd(t: dx.Traza, colores: dict[str, str], k: float, tolerancia: float) -> list[tuple]:
    """Los pasos de este análisis, en orden: lectura, fondo, detección, cada pico y cada fase."""
    m = t.medicion
    pasos = [(f"Se leyó {m.ruta.name}", _lectura(m), (dx.leer, dx.d_de_2theta))]
    if not t.con_fondo:
        return pasos
    pasos.append(("Se calculó el fondo", _fondo(m), (dx.pasos_fondo, dx.lambda_fondo),
                  lambda fig: dibujar_fondo(fig, m)))
    if not t.picos:
        return pasos
    fondo = dx.calcular_fondo(m)
    pasos.append((f"Se buscaron los picos: {len(t.picos)}", _deteccion(m, t.picos, k),
                  (dx.detectar, dx.calcular_senal, dx.principales, dx._dobles),
                  lambda fig: dibujar_deteccion(fig, m, k)))
    pasos.append(("Se ajustó la forma de cada pico", _ajuste(m, t.picos),
                  (dx.ajustar, dx._ajustar_grupo, dx._motivos, dx.texto_criterios, dx.pseudo_voigt,
                   dx.grupos_de_ajuste)))
    for i, (p, a) in enumerate(zip(t.picos, t.indexado.asignaciones)):
        que = f"Pico {i + 1}: {c(p.dos_theta, 2)}°" + (
            f", {t.fases[a.fase].hkl[a.linea]}{' (dudoso)' if a.dudoso else ''}" if a else
            ", sin asignar" if t.fases else "")
        pasos.append((que, _pico(t, i, fondo, tolerancia),
                      (dx._ajustar_grupo, dx._motivos) + ((dx.indexar,) if t.fases else ()),
                      lambda fig, i=i: dibujar_pico(fig, m, t.picos, i, fondo)))
    if t.fases:
        pasos.append(("Se compararon las fases con los picos", _comparacion(t, tolerancia),
                      (dx.indexar, dx.corrimiento_comun, dx.correr),
                      lambda fig: dibujar_diferencias(fig, t, colores, tolerancia)))
    for j, (f, r) in enumerate(zip(t.fases, t.indexado.resumen)):
        pasos.append((f"Líneas de {f.fase.nombre}", _lineas_fase(f),
                      (dx.reflexiones_fase, dx.lorentz_polarizacion, dx.cr.leer_cif,
                       dx.cr.reflexiones),
                      lambda fig, f=f: dibujar_lineas(fig, f, dx.color_fase(colores, f))))
        if r.celda:
            pasos.append((f"Celda medida de {f.fase.nombre}", _celda(t, j), (dx.celda_medida,)))
    return pasos


def pasos_busqueda(en_cod: bool, tolerancia: float) -> list[tuple]:
    """Cómo se buscan fases: en COD (con lista y preselección) o en la base local."""
    pasos = []
    if en_cod:
        pasos += [("Se pide la lista de fichas a COD", "\n".join([
            "Hay cuatro maneras de buscar. A COD solo se le manda lo que escribís.",
            "",
            "  Por elementos, «solo estos, o parte»: se pide cada combinación (Fe; Co; Fe-O; …; "
            "Co-Fe-O), con las fichas que tienen exactamente esos elementos. Por eso tarda más cuantos "
            "más pongas: con 8 son 255 consultas.",
            "  Por elementos, «todos estos y hasta N más»: una sola consulta, como en el sitio de COD. "
            "Trae las que tienen todos los que pusiste y hasta N elementos más. Sirve para encontrar "
            "la misma estructura con otro metal. Con C y H entran miles de compuestos orgánicos: "
            f"conviene combinarlo con una celda o un nombre. Además se piden solo celdas de hasta {cod.VOLUMEN_MAX:g} Å³; si aun "
            f"así son más de {cod.MAX_FICHAS_OTROS}, no se piden y se avisa.",
            "  Por nombre: las fichas que tienen esa palabra en el nombre, el mineral o el título del "
            "trabajo. Está en inglés. El título puede traer fichas que no tienen que ver.",
            "  Por celda: las fichas con esos lados, más o menos el margen que pongas. Alcanza con un "
            "lado. Sirve para encontrar la misma estructura con otros metales.",
            "",
            "Nombre y celda se pueden usar juntos, y es una sola consulta. Si además hay elementos, "
            "filtran lo que vuelve, según la opción elegida.",
            "",
            f"Las listas se guardan {cod.DIAS_CACHE} días en esta computadora, para no volver a "
            "pedirlas.",
        ]), (cod.listar, cod.listar_con_otros, cod.listar_por, cod.con_elementos, cod.con_otros,
             cod.combinaciones)),
            ("Se eligen las que vale la pena comparar", "\n".join([
                "La lista trae la celda, sin los átomos. Alcanza para saber dónde puede haber líneas, "
                "no su intensidad.",
                "",
                "Cálculo:",
                "  1. Cada pico que coincide con una línea suma −log₁₀(p).",
                "     p: probabilidad de que coincida por casualidad. Una celda muy grande tiene líneas "
                "en todos lados, p es casi 1 y no suma nada.",
                "  2. Se resta lo que se esperaría solo por azar.",
                "  3. De las fichas casi iguales (misma composición y grupo, volumen dentro de 1,5 %) "
                "queda la que mejor cae.",
                "  4. Se bajan las primeras, tantas como diga «Fichas a comparar».",
                f"  5. Si entre las últimas bajadas hay alguna buena o parcial, puede haber más: se "
                f"bajan {cod.BLOQUE} más, y así, hasta {cod.MAX_VECES} veces «Fichas a comparar».",
                "",
                "Si buscás por nombre no se descarta ninguna por este puntaje: solo se ordenan.",
                f"Se dejan afuera las que no tienen los átomos, las de más de {cod.VOLUMEN_MAX:g} Å³ y, si "
                "está tildado, las medidas a presión o temperatura no ambiente.",
                "",
                "Límite: puede quedar afuera una fase con muy pocos picos. Si sospechás de una, "
                "buscala por nombre o aumentá «Fichas a comparar».",
            ]), (cod.preseleccionar, cod.puntaje_celda, cod.lineas_de_celda, cod.hay_buenas))]
    pasos += [("Se compara cada ficha con los picos", "\n".join([
        "De cada ficha se calculan las líneas y su intensidad, y se busca cuánto hay que correr la "
        f"red para que coincida, hasta ±{_g(tolerancia)} % (la «diferencia máxima» de la ventana "
        "principal).",
        "",
        "  puntaje = (aparece de lo calculado) × (explica de lo medido) × 100",
        "  Aparece de lo calculado: qué parte de la intensidad de la ficha tiene un pico medido.",
        "  Explica de lo medido: qué parte de la intensidad medida cae en líneas de la ficha. Para el "
        "puntaje se cuentan solo los picos que quedan en esa ronda; en la tabla, todos.",
        "",
        "«Corrimiento de la red»: cuánto más grande (+) o más chica (−) es que la ficha. Si dice a y "
        f"c, se corrieron por separado, porque así se explican al menos {dx.PICOS_POR_EJE} picos más.",
        "A igual puntaje va primero la que menos hay que correr.",
        "",
        "Calidad:  buena, si aparece el 60 % o más y explica 3 picos o más;  parcial, 40 % y 2 picos;  "
        "pobre, el resto.",
    ]), (dx.sugerir, dx._evaluar, dx.corrimiento_comun)),
        ("Se buscan mezclas", "\n".join([
            "La mejor se acepta, se sacan sus picos y se repite con los que quedan. La 2.ª ronda busca "
            f"la segunda fase, y así hasta {dx.MAX_RONDAS}.",
            "",
            "Cuidado:",
            "  · Solo encuentra lo que está en la base.",
            "  · «=» explica los mismos picos casi igual de bien: con XRD no se distinguen.",
            "  · Las intensidades son orientativas; con orientación preferencial cambian mucho.",
        ]), (dx.sugerir,))]
    return pasos
