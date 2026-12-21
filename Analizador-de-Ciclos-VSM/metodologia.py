"""Qué se hizo y cómo: explicación y gráfico de cada cálculo, con los valores de esta muestra.

Son los pasos que muestra la pantalla «¿Cómo se hizo?» y, sin los gráficos, los que se guardan en
…_metodologia.txt. Cada paso es (qué se hizo, cómo se hizo, funciones del programa que lo hacen,
función que dibuja el gráfico). Todo sale de las mismas funciones y constantes que usa el análisis
(vsm_core.py): si ahí cambia un criterio, hay que revisar la explicación.
"""

from __future__ import annotations

import math

import numpy as np
from matplotlib.figure import Figure

import vsm_core as vc
from pantalla_como import documento, escribir, guardar, preparar_indices, sin_formato  # noqa: F401  (se usan como mt.…)

GRIS = "#9a9a9a"


def n(v: float, dec: int = 3) -> str:
    """Número con coma decimal; «—» si no se pudo calcular."""
    if v is None or not math.isfinite(v):
        return "—"
    if v != 0 and (abs(v) >= 1e5 or abs(v) < 1e-3):
        return f"{v:.{dec}e}".replace(".", ",")
    return f"{v:.{dec}g}".replace(".", ",") if abs(v) < 1 else f"{v:.{dec}f}".replace(".", ",")


def _dibujar_lectura(fig: Figure, med: vc.Medicion) -> None:
    """Momento medido contra campo, con cada tramo de otro color."""
    fig.clear()
    ax = fig.add_subplot(111)
    ax.tick_params(direction="in", top=True, right=True)
    t = vc.tramos(med)
    for s, color, texto in ((t.inicial, "#2ca02c", "tramo inicial"), (t.descendente, "#1f77b4", "rama descendente"),
                            (t.ascendente, "#d62728", "rama ascendente")):
        ax.plot(med.H[s], med.m[s], color=color, lw=1, label=texto)
    ax.set_xlabel("H aplicado (Oe)")
    ax.set_ylabel("m (emu)")
    ax.legend(frameon=False, fontsize=9)


def _dibujar_correcciones(fig: Figure, c: vc.Curvas) -> None:
    """Ciclo con el campo aplicado y, si se corrigió, con el campo interno."""
    fig.clear()
    ax = fig.add_subplot(111)
    ax.tick_params(direction="in", top=True, right=True)
    s = slice(c.tramos.descendente.start, c.tramos.ascendente.stop)
    ax.plot(c.H_aplicado[s], c.M[s], color=GRIS, lw=1, label="con H aplicado")
    if c.N is not None:
        ax.plot(c.H[s], c.M[s], color="#1f77b4", lw=1.2, label=f"con H interno (N = {n(c.N)})")
    if c.chi_alto is not None:
        h = np.array([c.H_aplicado.min(), c.H_aplicado.max()])
        ax.plot(h, c.ms_alto * np.sign(h), "--", color="#d62728", lw=1,
                label="Ms_alto (después de restar χ_alto·H)")
    ax.set_xlabel("H (Oe)")
    ax.set_ylabel(f"M ({c.unidad})")
    ax.axhline(0, color="#bbb", lw=0.6)
    ax.axvline(0, color="#bbb", lw=0.6)
    ax.legend(frameon=False, fontsize=9)


def _dibujar_bh(fig: Figure, c: vc.Curvas) -> None:
    """B(H) con el rectángulo del (BH)máx."""
    vc.dibujar_paneles(fig, [vc.Serie("", c, "#1f77b4", 1, vc.Ajustes())], "bh", vc.Estilo(ver_leyenda=False))


def pasos_vsm(nombre: str, med: vc.Medicion, mu: vc.Muestra, c: vc.Curvas, p: dict, aj: vc.Ajustes):
    """Lista de pasos [(qué, cómo, funciones, dibujar)] de una muestra."""
    u = c.unidad
    pasos = []
    t = c.tramos
    masa = f"{n(mu.masa_mg)} mg" if mu.masa_mg else "sin masa"
    pasos.append((
        "Lectura del archivo",
        f"Archivo: {med.ruta}\n\n"
        f"Del .dat se leen los bloques «Field Data» (campo H, en Oe) y «MomentX Data» (momento m, en "
        f"emu): {len(med.H)} puntos. Los vértices del ciclo salen del Setup (VertexPts = "
        f"{', '.join(map(str, med.vertices)) or 'no hay: se buscan el máximo y el mínimo de H'}): "
        f"tramo inicial = puntos {t.inicial.start}–{t.inicial.stop - 1}, rama descendente = "
        f"{t.descendente.start}–{t.descendente.stop - 1}, rama ascendente = {t.ascendente.start}–"
        f"{t.ascendente.stop - 1}.\n\nMasa: {masa}, ingresada por el usuario (el archivo del equipo no la "
        f"trae: el campo Mass está vacío).",
        [vc.leer_dat, vc.tramos], lambda fig: _dibujar_lectura(fig, med)))

    texto = [f"Modo: {mu.modo}."]
    if c.unidad == "emu/g":
        texto.append(f"M = m / masa = m / {n(mu.masa_mg / 1000, 4)} g (emu/g).")
    elif c.unidad == "emu/cm³":
        texto.append(f"Volumen del cilindro V = π (d/2)² t, con d = {n(mu.diametro_mm)} mm y t = "
                     f"{n(mu.espesor_mm)} mm: V = {n(c.volumen, 4)} cm³. M = m / V (emu/cm³).")
        if c.densidad:
            texto.append(f"Densidad de la pastilla = masa / V = {n(c.densidad)} g/cm³.")
    else:
        texto.append("Sin masa: M = m (emu).")
    if c.deriva is not None:
        texto.append(
            f"Corrección de la deriva en el tiempo: δ = M al final del ciclo − M al principio (los dos en "
            f"+Hmáx; promedio de {vc.PUNTOS_DERIVA} puntos en cada punta) = {n(c.deriva)} {u}. Con el orden de "
            f"los puntos como medida del tiempo, se resta una recta: M_k → M_k − δ·(k − a)/(c − a), con a = "
            f"{c.tramos.descendente.start} (primer punto de la rama descendente) y c = "
            f"{c.tramos.ascendente.stop - 1} (último de la ascendente).")
    else:
        texto.append("Sin corrección de deriva.")
    if c.chi_alto is not None:
        texto.append(
            f"Corrección de la pendiente de alto campo: con los puntos |H| ≥ {n(aj.h_corte, 0)} Oe se "
            f"ajusta M = Ms_alto · signo(H) + χ_alto · H (mínimos cuadrados): Ms_alto = {n(c.ms_alto)} {u}, "
            f"χ_alto = {n(c.chi_alto)} {u}/Oe. Después M → M − χ_alto · H.")
    else:
        texto.append("Sin corrección de pendiente.")
    if c.N is not None:
        texto.append(
            f"Factor desmagnetizante del cilindro (aproximación del notebook PoderMagnetico_02; a "
            f"verificar): α = t/d = {n(mu.espesor_mm / mu.diametro_mm)}; N_OP = 1 − α/√(α² + 1); "
            f"N_IP = (1 − N_OP)/2. Dirección {mu.direccion}: N = {n(c.N)}. Campo interno estimado "
            f"H_int = H − 4π N M (no medido). Inducción B = H + 4π M (G), con el campo aplicado H, que es "
            f"el que mide el equipo.")
    texto += [f"Avisos: {' '.join(c.avisos)}"] if c.avisos else []
    pasos.append(("Normalización y correcciones", "\n\n".join(texto),
                  [vc.preparar, vc.corregir_deriva, vc.deriva_temporal, vc.recta_alto_campo, vc.volumen_cm3,
                   vc.factor_desmagnetizante],
                  lambda fig: _dibujar_correcciones(fig, c)))

    pasos.append((
        "Remanencia Mr y coercitividad Hci",
        f"En cada rama se ajusta una recta a los {aj.puntos_interseccion} puntos alrededor de la intersección con el eje "
        f"(ajuste local: promedia el ruido solo ahí, sin suavizar el resto del ciclo).\n\n"
        f"Mr: recta M = a + b·H alrededor de H = 0; Mr de la rama = a. Mr = (Mr_desc − Mr_asc)/2 = "
        f"{n(p['mr'])} {u}. Corrimiento vertical (Mr_desc + Mr_asc)/2 = {n(p['mr_corrimiento'])} {u}.\n\n"
        f"Hci: recta H = a + b·M alrededor de M = 0; Hci de la rama = a. Hci = (|H_desc| + |H_asc|)/2 = "
        f"{n(p['hci'], 1)} Oe. Corrimiento horizontal (H_desc + H_asc)/2 = {n(p['hc_corrimiento'], 1)} Oe.\n\n"
        f"En la pastilla, Hci no cambia con la corrección: en M = 0 el campo interno es igual al aplicado.",
        [vc.interseccion, vc.parametros], lambda fig: vc.dibujar_intersecciones(fig, c, aj)))

    pasos.append((
        "M a campo máximo y Mr/M(Hmáx)",
        f"M(Hmáx) = (M en el punto de campo más alto − M en el más bajo)/2 = {n(p['m_max'])} {u}, con "
        f"Hmáx = {n(p['h_max'], 0)} Oe. Es lo que hasta ahora se usa como Ms: no está extrapolada.\n\n"
        f"Mr/M(Hmáx) = {n(p['mr_mmax'])}.\n\n"
        f"Nota: valores de referencia de Stoner–Wohlfarth (partículas "
        f"monodominio, sin interacción, ejes al azar): 0,5 si la anisotropía es uniaxial; ≈ 0,83 cúbica con "
        f"K₁ > 0; ≈ 0,87 cúbica con K₁ < 0. Más: acoplamiento entre granos o textura. Menos: interacciones, "
        f"partículas multidominio o superparamagnéticas. Si el ciclo no satura, M(Hmáx) < Ms y el "
        f"cociente sale más alto.",
        [vc.m_hmax], None))

    pasos.append((
        "Campo de irreversibilidad",
        metodo_pestana("irr", c, p, aj),
        [vc.irreversibilidad, vc.campo_apartamiento], lambda fig: vc.dibujar_irreversibilidad(fig, c, p, aj)))

    pasos.append((
        "Qué tan abrupta es la inversión en Hc (S*)",
        f"S* = 1 − Mr / (Hci · pendiente en Hci). La pendiente dM/dH en Hci sale de la misma recta local "
        f"que Hci (dM/dH = 1/b): {n(p['pendiente_hc'])} {u}/Oe (promedio de las dos ramas). "
        f"S* = {n(p['s_estrella'])}.\n\nLectura en el gráfico: la tangente en −Hci llega a M = Mr en "
        f"H = −S*·Hci. Inversión abrupta (tangente casi vertical): S* ≈ 1. Ciclo inclinado, casi recto "
        f"entre (0, Mr) y (−Hci, 0): S* ≈ 0.\n\nEs muy sensible a la pendiente: el equipo da valores "
        f"distintos (su pendiente difiere 3–20 % y no se sabe cómo la calcula).",
        [vc.parametros, vc.interseccion], lambda fig: vc.dibujar_s_estrella(fig, c, p)))

    pasos.append((
        "Campo para invertir de +Mr/2 a −Mr/2 (dH3, SFD3)",
        f"En la rama descendente: H donde M = +Mr/2 y H donde M = −Mr/2 (recta local). dH3 = diferencia "
        f"= {n(p['dh3'], 1)} Oe. SFD3 = 1 − dH3/Hci = {n(p['sfd3'])}. Si el tramo fuera recto de (0, Mr) a "
        f"(−Hci, 0), dH3 = Hci y SFD3 = 0; si todo se invierte de golpe, SFD3 → 1. Es la definición del "
        f"equipo, hallada comparando con sus resultados (no hay manual del software IDEAS).",
        [vc.parametros, vc.interseccion], lambda fig: vc.dibujar_sfd3(fig, c, p)))

    d = vc.derivada(c, "descendente", aj)
    suav = (f"suavizado Savitzky–Golay de {aj.ventana_sg} puntos y grado {aj.orden_sg} (en cada punto, "
            f"un polinomio ajustado a los puntos vecinos; equivale a un promedio ponderado de esos vecinos)" if aj.ventana_sg > aj.orden_sg + 1
            else "sin suavizar")
    pasos.append((
        "Distribución de campos de inversión (dM/dH)",
        f"Cada rama se ordena por H y se deriva con diferencias centradas (np.gradient). En gris, la "
        f"derivada de los datos crudos; en color, {suav}. Se descartan los puntos con |H| > "
        f"{n(aj.extremos_dmdh, 0)} % de Hmáx, donde el campo da la vuelta.\n\nRama descendente: pico en "
        f"H = {n(d.pico, 0)} Oe. Ancho a media altura desde dM/dH = 0: {n(d.fwhm, 0)} Oe (ancho/Hci = "
        f"{n(p['dh_hci'])}); desde la base del pico: {n(d.fwhm_base, 0)} Oe (ancho/Hci = "
        f"{n(p['dh_base_hci'])}). Máximos con prominencia ≥ {n(aj.prominencia_picos, 0)} % del mayor: "
        f"{', '.join(n(h, 0) for h in d.picos)} Oe. Detalle en la pestaña «dM/dH».\n\nNota: uno = una "
        f"fase (o varias bien acopladas); dos o un hombro = fases que se invierten por separado.",
        [vc.derivada], lambda fig: vc.dibujar_derivada(fig, c, aj)))

    ue = vc.unidad_de("area", u)
    pasos.append((
        "Área del ciclo",
        f"Área encerrada ∮ H dM (fórmula del polígono sobre el ciclo cerrado) = {n(p['area'])} {ue}. Es la "
        f"energía que se pierde por ciclo como calor, solo por histéresis y casi en estático (sin "
        f"corrientes de Foucault): un piso de la pérdida a la frecuencia de trabajo.\n\nPor cuadrante "
        f"(∫ (M_desc − M_asc) dH, separando M > 0 y M < 0, trapecio en una grilla común): Q1 = "
        f"{n(p['area_q1'])}, Q2 = {n(p['area_q2'])}, Q3 = {n(p['area_q3'])}, Q4 = {n(p['area_q4'])} {ue}.",
        [vc.areas], lambda fig: vc.dibujar_area(fig, c, p)))

    pasos.append((
        "Susceptibilidad inicial",
        f"Recta por los {aj.puntos_chi} primeros puntos del tramo inicial: χᵢ = {n(p['chi_i'])} {u}/Oe.\n\n"
        f"Solo es la susceptibilidad inicial si la muestra estaba desmagnetizada. Para juzgarlo: primer "
        f"punto H₀ = {n(p['h0'], 1)} Oe, M₀ = {n(p['m0'])} {u}, M₀/Mr = {n(p['m0_mr'])} (≈ 0: había curva "
        f"virgen; ≈ ±1: la muestra ya venía imanada).",
        [vc.susceptibilidad_inicial], lambda fig: vc.dibujar_chi(fig, c, aj)))

    filas = []
    for modelo in "AB":
        try:
            r = vc.ley_aproximacion(c, aj.las_hmin, modelo)
            vals = "; ".join(f"{k} = {n(v)} ± {n(r.errores[k], 2)}" for k, v in r.valores.items())
            filas.append(f"{vc.MODELOS_LEY[modelo][0]}: {vals}. Residuo rms = {n(r.rms)} {u}. HA = {n(r.ha_uniaxial, 0)} Oe "
                         f"(uniaxial) o {n(r.ha_cubica, 0)} Oe (cúbica).")
        except (ValueError, RuntimeError) as e:
            filas.append(f"{vc.MODELOS_LEY[modelo][0]}: no se pudo ajustar ({e}).")
    pasos.append((
        "Ley de aproximación a la saturación (secundaria)",
        f"Con los puntos |H| ≥ {n(aj.las_hmin, 0)} Oe de las dos ramas (los de H < 0 se dan vuelta) se ajusta "
        f"(curve_fit):\nModelo A: M = Ms (1 − b/H²) + χ H.\nModelo B: M = Ms (1 − a/H − b/H²) + χ H.\n\n"
        + "\n".join(filas) +
        "\n\nDe b sale el campo de anisotropía de un policristal con ejes al azar: HA = √(15 b) uniaxial, "
        "√(52,5 b) cúbico.\n\n"
        "Nota: es una anisotropía efectiva (incluye tensiones, forma, "
        "interacciones): sirve para comparar muestras, no como K absoluta. Con b < 0 o errores grandes, el "
        "ajuste no es confiable.",
        [vc.ley_aproximacion], lambda fig: vc.dibujar_ley(fig, c, aj)))

    if c.B is not None:
        pasos.append((
            "Coercitividad Hc y producto de energía (BH)máx",
            f"Con el campo aplicado (el medido): B = H + 4π M. Hc es el campo donde B = 0 (interpolación entre los dos "
            f"puntos vecinos; promedio de las dos ramas): {n(p['hc_b'], 1)} Oe. (BH)máx = máximo de −B·H en el "
            f"2.º cuadrante de la rama descendente, con B interpolado: {n(p['bhmax'])} MGOe (1 MGOe = 10⁶ G·Oe "
            f"≈ 7,96 kJ/m³). El rectángulo pintado es el del máximo.",
            [vc.producto_energia], lambda fig: _dibujar_bh(fig, c)))

    return pasos


# ------------------------------------------------- textos de las pestañas de indicadores
# Qué se calcula y cómo, con los valores de la muestra. Sin interpretación física.


def metodo_pestana(clave: str, c: vc.Curvas, p: dict, aj: vc.Ajustes) -> str:
    """Texto del método para la pestaña de indicador `clave` (ver INDICADORES en vsm_gui.py).

    Con x_[…] y x^[…] para subíndices y superíndices (ver pantalla_como.escribir)."""
    u = c.unidad
    if clave == "mr_hci":
        return (
            f"En cada intersección se ajusta una recta por mínimos cuadrados a los {aj.puntos_interseccion} "
            f"puntos más cercanos al cambio de signo (con 2 puntos es la interpolación lineal).\n\n"
            f"M_[r]: M en H = 0 en cada rama; M_[r] = (M_[r,desc] − M_[r,asc])/2.\n"
            f"H_[ci]: H en M = 0 en cada rama; H_[ci] = (|H_[ci,desc]| + |H_[ci,asc]|)/2.\n"
            f"Corrimientos: semisuma de los dos valores de cada intersección.\n\n"
            f"Pendiente del ciclo en H_[ci], (dM/dH)_[H_ci]: en la intersección con M = 0 la recta local se "
            f"ajusta como H = a + b·M, porque así a es directamente el H donde M = 0 (H_[ci]). Entonces "
            f"b = dH/dM y la pendiente del ciclo es dM/dH = 1/b. Se calcula en cada rama y se promedian los "
            f"valores absolutos: {n(p['pendiente_hc'])} {u}/Oe.\n"
            f"S* (Williams y Comstock, 1971) = 1 − M_[r] / (H_[ci] · (dM/dH)_[H_ci]) = {n(p['s_estrella'])}. "
            f"Definición geométrica: la tangente al ciclo en H = −H_[ci] (rama descendente) llega a M = M_[r] en "
            f"H = −S*·H_[ci] (recta verde del gráfico).\n\n"
            f"ΔH_[3] = H(M = +M_[r]/2) − H(M = −M_[r]/2), rama descendente = {n(p['dh3'], 4)} Oe; "
            f"SFD3 = 1 − ΔH_[3]/H_[ci] = {n(p['sfd3'])}.\n\n"
            f"Funciones: vsm_core.interseccion, vsm_core.intersecciones, vsm_core.parametros.")
    if clave == "alto_campo":
        texto = (
            f"M(H_[máx]): promedio de |M| en el punto de campo más alto y en el más bajo del ciclo = "
            f"{n(p['m_max'], 4)} {u}.\n")
        if c.chi_alto is not None:
            texto += (f"\nContribución lineal restada: recta M = M_[s]·signo(H) + χ·H ajustada en "
                      f"|H| ≥ {n(aj.h_corte, 0)} Oe; χ = {n(c.chi_alto, 4)} {u}/Oe; se resta χ·H a todos "
                      f"los puntos.\n")
        texto += (
            f"\nLey de aproximación a la saturación, ajustada en |H| ≥ {n(aj.las_hmin, 0)} Oe con las dos "
            f"ramas (los puntos de H < 0 se dan vuelta: H → −H, M → −M), por mínimos cuadrados no "
            f"lineales.\n"
            f"  Modelo A: M = M_[s] (1 − b/H^[2]) + χH\n"
            f"  Modelo B: M = M_[s] (1 − a/H − b/H^[2]) + χH\n"
            f"Gráfico: ○ puntos medidos con H > 0; × puntos con H < 0, dados vuelta. Abajo, un panel por "
            f"modelo con el residuo M_[medido] − M_[modelo], punto a punto.\n\n"
            f"Qué es cada término:\n"
            f"  M_[s], magnetización de saturación (el límite de M cuando H → ∞, sin el término χH).\n"
            f"  b (Oe^[2]), coeficiente de anisotropía: término de la anisotropía magnetocristalina. Para un policristal con los ejes fáciles "
            f"orientados al azar, b = H_[A]^[2]/15 (anisotropía uniaxial) o b = 2H_[A]^[2]/105 (cúbica), con "
            f"H_[A] = 2K/M_[s] el campo de anisotropía. De ahí H_[A] = √(15 b) y √(52,5 b).\n"
            f"  a (Oe), coeficiente de inhomogeneidad: término de inhomogeneidades (defectos, inclusiones no magnéticas, tensiones "
            f"locales). El modelo A lo supone nulo.\n"
            f"  χ, susceptibilidad de alto campo: término lineal en H (aumento de la magnetización dentro de los "
            f"dominios ya alineados y cualquier aporte para- o diamagnético).\n\n"
            f"Funciones: vsm_core.m_hmax, vsm_core.recta_alto_campo, vsm_core.ley_aproximacion.")
        return texto
    if clave == "irr":
        ir = vc.irreversibilidad(c, aj, p["m_max"])
        m = abs(p["m_max"])
        z0, z1 = (f"{x * 100:g}" for x in vc.ZONA_APERTURA)
        texto = (
            f"Las dos ramas se interpolan en una misma grilla de campo y se calcula ΔM = M_[desc] − M_[asc].\n\n"
            f"Apertura del ciclo: ΔM medio entre el {z0} y el {z1} % del campo máximo, de cada lado: "
            f"{n(100 * ir.apertura[0] / m)} % de M(H_[máx]) cerca de +H_[máx] y {n(100 * ir.apertura[1] / m)} % "
            f"cerca de −H_[máx]. Un ciclo es simétrico ante (H, M) → (−H, −M): la apertura de los dos lados "
            f"es la misma. Una deriva en el tiempo abre más el lado de +H_[máx], donde están el primer y el "
            f"último punto del ciclo.")
        texto += (f" Se restó una deriva de {n(c.deriva)} {u} (paso «Normalización y correcciones»).\n\n"
                  if c.deriva is not None else " Sin corrección de deriva.\n\n")
        texto += (f"H_[irr]^[+] y H_[irr]^[−]: el |H| más alto, en cada sentido, donde las ramas todavía se separan "
                  f"según el criterio. H_[irr] = (H_[irr]^[+] − H_[irr]^[−])/2 = {n(p['h_irr'], 0)} Oe.\n\n")
        if aj.criterio_irr == "alto":
            texto += (
                f"Criterio: ΔM constante respecto de su valor en campo alto. Valor de campo alto de cada lado = "
                f"mediana de ΔM en los últimos {n(aj.ventana_irr_alto, 0)} Oe (zona sombreada): "
                f"{n(ir.referencia[0])} {u} del lado + y {n(ir.referencia[1])} {u} del lado −. H_[irr]^[±] = el |H| "
                f"más alto donde ΔM se aparta de ese valor más de {n(aj.tol_irr_alto)} % de M(H_[máx]) = "
                f"{n(ir.tolerancia_alto)} {u} (líneas de trazos). No depende de que ΔM llegue a 0 en el campo "
                f"máximo. Si ΔM no se mantiene dentro de la tolerancia al menos en esa zona, no está definido.\n")
        else:
            texto += (
                f"Criterio: pendientes de las dos ramas iguales. dM/dH de cada rama con el suavizado "
                f"Savitzky–Golay (ventana {aj.ventana_sg} puntos, grado {aj.orden_sg}; el mismo de la sección dM/dH), "
                f"sin las puntas del ciclo (|H| > {n(aj.extremos_dmdh, 0)} % del máximo), interpoladas en una "
                f"grilla común. H_[irr]^[±] = el |H| más alto donde (dM/dH)_[desc] − (dM/dH)_[asc] supera, en valor "
                f"absoluto, {n(aj.tol_irr_pendiente)} % del máximo de |dM/dH| = {n(ir.tolerancia_pendiente)} {u}/Oe. "
                f"No depende de que ΔM llegue a 0 en el campo máximo.\n")
        texto += ("\nDependencia del límite: en Resultados, H_[irr] calculado otra vez con el mismo criterio y "
                  "su tolerancia a la mitad y al doble.\n")
        return texto + ("\nFunciones: vsm_core.irreversibilidad, "
                        "vsm_core.campo_apartamiento, vsm_core.derivada, vsm_core.h_irr_con_limite.")
    if clave == "area":
        return (
            "Total: área del polígono cerrado por la rama descendente y la ascendente (fórmula del "
            "polígono, «shoelace»).\n"
            "Por cuadrante: las dos ramas se interpolan en una grilla común de H y se integra "
            "M_[desc] − M_[asc] por la regla del trapecio, separando H > 0 y H < 0, M > 0 y M < 0.\n"
            f"Unidad: {vc.unidad_de('area', u)} (emu·Oe = erg).\n\n"
            "Funciones: vsm_core.areas.")
    if clave == "chi":
        s = c.tramos.inicial
        H = c.H[s]
        rango = (f"de {n(H[0], 4)} a {n(H[min(aj.puntos_chi, len(H)) - 1], 4)} Oe" if len(H) else "sin tramo inicial")
        return (
            f"Recta M = M' + χ_[i]·H ajustada por mínimos cuadrados a los primeros {aj.puntos_chi} puntos del "
            f"tramo inicial ({rango}). χ_[i] es su pendiente.\n"
            f"M_[0] y H_[0]: el primer punto medido. M_[0]/M_[r] compara ese punto con la remanencia.\n\n"
            f"Funciones: vsm_core.susceptibilidad_inicial.")
    if clave == "dbdh":
        return ("dB/dH: lo mismo que en la pestaña dM/dH, con B en lugar de M (B = H + 4πM, en G, contra "
                "el campo aplicado H; ver «B(H) y (BH)_[máx]»). Mismos ajustes de suavizado, campo máximo, "
                "prominencia y ajuste del pico.\n\n" + metodo_pestana("dmdh", c, p, aj))
    if clave == "dmdh":
        suav = (f"Suavizado Savitzky–Golay: en cada punto se ajusta un polinomio de grado {aj.orden_sg} a los "
                f"{aj.ventana_sg + (aj.ventana_sg + 1) % 2} puntos centrados ahí y se toma su valor; equivale a un "
                f"promedio ponderado de esos puntos (con grado 0 o 1, el promedio simple)"
                if aj.ventana_sg > aj.orden_sg + 1 else "Sin suavizar (ventana ≤ grado + 1)")
        return (
            f"Cada rama se ordena de menor a mayor H. Se quitan los puntos con |H| > {n(aj.extremos_dmdh, 0)} % "
            f"de H_[máx] (ahí el campo da la vuelta y dM/dH se dispara) y los que están a menos de un cuarto "
            f"del paso típico del anterior.\n"
            f"dM/dH: diferencias centradas (np.gradient). Gris: de M medida. Azul: de M suavizada. {suav}.\n"
            f"d^[2]M/dH^[2] (ventana d^[2]M/dH^[2] y archivo dMdH_*.csv): diferencias centradas de la "
            f"dM/dH suavizada.\n\n"
            f"Pico: máximo de la suavizada.\n"
            f"Ancho desde 0 (rojo): a la altura (pico)/2. Desde el pico se avanza a cada lado hasta el primer "
            f"punto que queda por debajo y se interpola linealmente.\n"
            f"Ancho desde la base (verde): a la altura base + (pico − base)/2. Base: desde el pico se recorre "
            f"la curva a cada lado hasta el borde (o hasta un punto más alto que el pico); en cada lado se toma "
            f"el mínimo; la base es el mayor de los dos. Interpolación lineal en los bordes. Si dM/dH no baja a "
            f"0 lejos del pico (parte reversible), los dos anchos difieren.\n"
            f"Otros picos: máximos locales cuya prominencia (altura sobre su base, misma definición) es ≥ "
            f"{n(aj.prominencia_picos, 0)} % del pico mayor.\n\n"
            f"Ajuste del pico (optativo): se ajusta la función elegida a la dM/dH sin suavizar de cada rama "
            f"(todos los puntos usados), por mínimos cuadrados no lineales (scipy.optimize.curve_fit); el "
            f"± es el error estándar de la covarianza del ajuste. A: altura sobre el fondo; H_[0]: centro; w: "
            f"ancho a media altura; c: fondo constante.\n"
            f"  Gaussiana: A·exp(−4 ln2 (H − H_[0])^[2]/w^[2]) + c\n"
            f"  Lorentziana: A / (1 + 4 (H − H_[0])^[2]/w^[2]) + c\n"
            f"  Pseudo-Voigt: η·Lorentziana + (1 − η)·Gaussiana, con la misma A, H_[0] y w (0 ≤ η ≤ 1)\n"
            f"  Log-normal: A·exp(−(ln x − μ)^[2]/(2σ^[2])) + c, con x = |H| y solo los puntos del lado del "
            f"pico; H_[0] = e^[μ], w = e^[μ](e^[σ√(2 ln 2)] − e^[−σ√(2 ln 2)]).\n"
            f"Valores iniciales: el pico, su ancho desde 0 y la base de la suavizada. El ajuste describe la "
            f"forma con una función elegida: no reemplaza a los valores medidos de arriba.\n\n"
            f"Funciones: vsm_core.derivada, vsm_core.ajuste_pico, scipy.signal.savgol_filter, "
            f"scipy.signal.find_peaks, scipy.signal.peak_prominences, scipy.signal.peak_widths.")
    if clave == "bh":
        if c.B is None:
            return "Faltan el diámetro y el espesor de la pastilla (Datos de la muestra elegida)."
        return (
            f"Inducción: B = H + 4πM (G), con M en emu/cm³ y H el campo aplicado, que es el que mide el "
            f"equipo (el campo interno no se midió; el campo desmagnetizante queda por estimar). B se grafica "
            f"contra H aplicado.\n"
            f"H_[c]: H donde B = 0 (interpolación entre los dos puntos vecinos), promedio de las dos ramas.\n"
            f"(BH)_[máx]: máximo de −B·H en el 2.º cuadrante de la rama descendente, con B interpolado en 2001 "
            f"puntos; ×10^[−6] da MGOe.\n\n"
            f"Funciones: vsm_core.preparar, vsm_core.producto_energia.")
    return ""
