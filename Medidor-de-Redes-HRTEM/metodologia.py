"""Qué se hizo y cómo: los textos que explican cada cálculo, con los valores de este análisis.

Son los que muestra la pantalla «¿Cómo se hizo?» y los que se guardan en …_metodologia.txt.
Cada paso es (qué se hizo, cómo se hizo, funciones del programa que lo hacen). Funciones puras: reciben los resultados y
devuelven texto. Los valores salen de las mismas funciones y constantes que usa el programa
(fft_core.py y fft_indexado.py): si ahí cambia un criterio, hay que revisar la explicación.
"""

from __future__ import annotations

import math

import numpy as np

import fft_core as fc
import fft_indexado as fi
from pantalla_como import documento, guardar  # noqa: F401  (se usan como mt.documento, mt.guardar)

Pasos = list[tuple[str, str, tuple]]


def _n(x: float, cifras: int = 4) -> str:
    """Número con coma decimal y `cifras` significativas."""
    x = float(x)
    if not math.isfinite(x):
        return "—"
    if x == 0:
        return "0"
    dec = max(0, cifras - 1 - math.floor(math.log10(abs(x))))
    return f"{x:.{dec}f}".replace(".", ",")


# ---------------------------------------------------------- mediciones


def _fft(estado: dict) -> str:
    """Cómo se calculó la FFT."""
    img, roi = estado["img"], estado["roi"]
    u, ur = img.unidad, fc.unidad_reciproca(img.unidad)
    filas, cols = roi.fila1 - roi.fila0, roi.col1 - roi.col0
    if u == "nm":
        escala = (f"1 píxel = {_n(img.pixel)} nm (de los datos del archivo, o la que se indicó "
                  "con «Escala…»). Un error en la escala pasa igual, en %, a todas las d.")
    else:
        escala = "la imagen no tiene; todo queda en píxeles."
    if roi.poligono is not None:
        borde = ("ROI libre: lo de afuera del contorno vale cero y el borde baja de a poco, para "
                 "que el corte no agregue rayas falsas a la FFT.")
    elif estado["hann"]:
        borde = ("Ventana de Hann: la ROI se atenúa hasta cero en los bordes. Sin eso, el corte "
                 "brusco dibuja una cruz en la FFT.")
    else:
        borde = "Sin ventana de Hann: el corte de los bordes puede dibujar una cruz en la FFT."
    px, py = 1 / (cols * img.pixel), 1 / (filas * img.pixel)
    paso = (f"{_n(px, 3)} {ur}" if cols == filas
            else f"{_n(px, 3)} {ur} (horizontal) y {_n(py, 3)} {ur} (vertical)")
    return "\n".join([
        "Fundamento: planos separados una distancia d son un patrón que se repite. La transformada de "
        "Fourier (FFT) convierte cada patrón en un par de spots, a una distancia 1/d del centro "
        "y en la dirección perpendicular a los planos.",
        "",
        f"Escala: {escala}",
        f"ROI: {cols} × {filas} píxeles = {_n(cols * img.pixel)} × {_n(filas * img.pixel)} {u}.",
        borde,
        "",
        "Cálculo:",
        "  1. A la ROI se le resta su valor medio (si no, el centro taparía todo).",
        "  2. FFT en dos dimensiones. Da, para cada frecuencia, una amplitud |F|: cuánto pesa ese "
        "patrón en la imagen. Se muestra log(1 + |F|), para ver también los spots débiles.",
        "  3. Cada píxel de la FFT vale 1 / (N · tamaño de píxel), con N el lado de la ROI:",
        f"     {paso}",
        "     Cuanto más grande es la ROI, más fino es ese paso.",
    ])


def _deteccion(estado: dict, senal: fc.Senal | None, umbral: float, minimo_clic: float) -> str:
    """Cómo se encontraron los spots."""
    roi = estado["roi"]
    n = min(roi.fila1 - roi.fila0, roi.col1 - roi.col0)
    lineas = [
        "Fundamento: un spot es un máximo que se destaca del ruido de la FFT.",
        "",
        "Cálculo:",
        f"  1. La FFT se suaviza apenas ({_n(max(1.0, n / 1400), 2)} píxeles) y se le resta una "
        f"copia muy suavizada ({_n(max(4.0, n / 130), 2)} píxeles): así se elimina el halo del centro.",
        "     El resultado es s.",
        "  2. Se mide el ruido, σ (sigma): la desviación estándar de s, o sea, cuánto sube y baja "
        "por azar donde no hay spots." + (f" Acá, σ = {_n(senal.sigma, 3)}." if senal else ""),
        "     σ = 1,4826 · mediana(|s − mediana(s)|)",
        "     Se calcula con medianas para que los spots no lo agranden; 1,4826 es el factor que lo "
        "hace equivalente a la desviación estándar.",
        f"  3. Se buscan máximos locales en una ventana de {max(5, int(n / 136) | 1)} píxeles, "
        "sin contar el centro ni el borde (5 % del radio en cada caso).",
        "  4. Señal = altura del máximo sobre el fondo / σ: cuántas veces sobresale del ruido.",
        "     «Detectar picos» pide que la señal supere el umbral puesto en la ventana: "
        f"{_n(umbral, 2)} veces el ruido.",
        f"     Con un clic se toma el máximo más alto cerca de ahí, si supera {_n(minimo_clic, 2)} "
        "veces el ruido.",
        "  5. La mancha pintada es la zona por encima de la mitad de la altura. Si es más de 3 "
        "veces más larga que ancha, se descarta: no es un spot.",
        "  6. Posición: se ajusta una parábola al máximo y sus vecinos, con precisión mejor que "
        "un píxel. No depende de la forma de la mancha.",
        "",
        "La FFT de una imagen es simétrica: cada spot tiene su opuesto exacto. Por eso «Detectar "
        "picos» busca en una mitad e informa un resultado por par.",
        "",
        "Señal de cada spot (veces que sobresale del ruido σ):",
    ]
    lineas += [f"  línea {i}: {_n(ln.mancha.senal, 3)}"
               for i, ln in enumerate(estado["lineas"], 1) if ln.mancha is not None]
    return "\n".join(lineas)


def _linea(estado: dict, i: int) -> str:
    """Cómo se midió una línea."""
    ln, img = estado["lineas"][i], estado["img"]
    u, ur, m = img.unidad, fc.unidad_reciproca(img.unidad), fc.medir(ln)
    med = fi.medidas_de_lineas([ln], fi.paso_fft(estado["fft"]))[0]
    if ln.mancha is not None:
        origen = (f"Spot encontrado por el programa: sobresale {_n(ln.mancha.senal, 3)} veces del ruido "
                  "de la FFT (σ).")
        ancho = f"el radio de la mancha ({_n(med.dr, 2)} {ur}). Es un margen amplio: el centro del spot se ubica mejor que eso"
    else:
        origen = "Línea trazada a mano, de un spot a su opuesto."
        ancho = f"un paso de la FFT ({_n(med.dr, 2)} {ur})"
    dx, dy = ln.x1 - ln.x0, -(ln.y1 - ln.y0)  # y hacia arriba, como en pantalla
    return "\n".join([
        origen,
        "",
        "Se mide el diámetro D, de un spot a su opuesto: así no importa dónde está exactamente "
        "el centro.",
        "Δx y Δy son lo que separa a los dos spots en horizontal y en vertical; r es la distancia "
        "de un spot al centro:",
        f"  Δx = {_n(dx)} {ur}     Δy = {_n(dy)} {ur}",
        f"  D = √(Δx² + Δy²) = {_n(m['diametro'])} {ur}",
        f"  r = D / 2 = {_n(m['radio'])} {ur}",
        "",
        "Distancia interplanar:",
        f"  d = 1 / r = 1 / {_n(m['radio'])} = {_n(m['d'])} {u}"
        + (f" = {_n(10 * m['d'])} Å" if u == "nm" else ""),
        "",
        "Ángulo, desde la horizontal y en sentido antihorario (de 0 a 180°):",
        f"  arctan(Δy / Δx) = {_n(m['angulo'])}°",
        "Es la dirección perpendicular a los planos.",
        "",
        "Margen de error de d (Δd), según el margen al ubicar el spot (Δr):",
        f"  Δd/d = Δr/r = {_n(100 * med.dr / med.r, 2)} %",
        f"Como Δr se toma {ancho}. Falta sumarle el error de escala del microscopio.",
    ])


def pasos_mediciones(estado: dict, senal: fc.Senal | None = None,
                     umbral: float = fc.UMBRAL_SIGMAS, minimo_clic: float = 3.5) -> Pasos:
    """Los pasos de las mediciones, en orden. Vacío si no hay imagen."""
    img, roi = estado["img"], estado["roi"]
    if img is None or roi is None:
        return []
    zona = "la imagen completa" if roi == fc.roi_completa(img.datos.shape) else (
        "una ROI libre" if roi.poligono is not None else "una ROI")
    pasos = [(f"Se calculó la FFT de {zona}", _fft(estado), (fc.calcular_fft,))]
    autom = sum(ln.mancha is not None for ln in estado["lineas"])
    if autom:
        pasos.append((f"Se {'encontró 1 spot' if autom == 1 else f'encontraron {autom} spots'}",
                      _deteccion(estado, senal, umbral, minimo_clic),
                      (fc.analizar_senal, fc.detectar_picos, fc.pico_en_punto)))
    pasos += [(f"Se midió la línea {i + 1}: d = {_n(fc.medir(ln)['d'])} {img.unidad}",
               _linea(estado, i), (fc.medir, fi.medidas_de_lineas)) for i, ln in enumerate(estado["lineas"])]
    return pasos


# ------------------------------------------------------------ indexado


def _N(refl: fi.Reflexiones, a: fi.Asignacion) -> float:
    """h² + k² + l² del plano asignado (también para las fracciones)."""
    return float(np.sum((refl.h3[a.indice] / 3) ** 2))


def _ficha(fase: fi.Fase, refl: fi.Reflexiones, prohibidas: bool, fracciones: bool) -> str:
    """Cómo se calcularon los planos de la ficha."""
    lineas = [
        "Fundamento: con la celda y los átomos del .cif se calcula qué planos existen, a qué "
        "distancia están y cuáles pueden dar un spot.",
        "",
        f"Ficha: {fase.ruta.name} ({fase.nombre}, {fase.formula}, {fase.grupo})",
        f"Celda: {fi.texto_celda(fase)}",
        "",
        "Cálculo:",
        "  1. Vector de cada plano (hkl):  g = h·a* + k·b* + l·c*     d = 1 / |g|",
        "     a*, b*, c* son los ejes de la red recíproca: se calculan de la celda. g apunta "
        "perpendicular al plano, y ahí aparece su spot.",
        "     En una red cúbica queda  d = a / √(h² + k² + l²),  con a el lado de la celda.",
        "  2. Factor de estructura, sumando todos los átomos de la celda:",
        "     F = Σ f · exp[2πi (h·x + k·y + l·z)]",
        "     F dice cuánto difracta ese plano; f, cuánto dispersa cada átomo; x, y, z, su posición "
        "en la celda.",
        "     Se aproxima f ≈ número atómico × ocupación: sirve para saber qué planos se anulan, "
        "no para comparar intensidades.",
        "  3. La intensidad es |F|². Si es menor que una milésima del máximo, el plano es «prohibido».",
        "",
        f"Quedaron {refl.tipo.count('permitida')} reflexiones permitidas (contando las "
        f"equivalentes), hasta d = {_n(refl.d.min(), 3)} Å.",
        f"Prohibidas: {'incluidas' if prohibidas else 'no incluidas'}. "
        f"Fracciones 1/3 y 2/3: {'incluidas' if fracciones else 'no incluidas'}.",
    ]
    if fase.aviso:
        lineas += ["", f"Aviso sobre la ficha: {fase.aviso}"]
    return "\n".join(lineas)


def _busqueda(medidas: list[fi.Medida], soluciones: list[fi.Solucion], sol: fi.Solucion,
              cal: float, ang: float) -> str:
    """Cómo se buscó el eje de zona."""
    iguales = [s for s in soluciones if s is not sol and s.explicadas == sol.explicadas]
    mejores = [s for s in soluciones if s.explicadas > sol.explicadas]
    lineas = [
        "Fundamento: todos los spots de una FFT vienen de planos que contienen la dirección en la que "
        "se mira, el eje de zona [uvw]. Se busca el eje que explique a la vez las distancias y "
        "los ángulos medidos.",
        "",
        "Cálculo:",
        "  1. Para cada línea se buscan los (hkl) de la ficha cuyo d coincide con el medido:",
        "     |d medido − d teórico| / d teórico ≤ Δr/r + error de calibración",
        f"     Error de calibración: {_n(cal, 2)} %. Δr es el margen al ubicar el spot: el radio de la mancha (o un paso "
        "de la FFT, si la línea se trazó a mano).",
        "  2. Se toman dos líneas no paralelas (primero las de más señal) y los pares de "
        f"candidatos que forman el mismo ángulo que ellas, con ± {_n(ang, 2)}°:",
        "     cos φ = g₁ · g₂ / (|g₁| |g₂|)",
        "     φ es el ángulo entre los dos planos; g₁ y g₂, sus vectores en la red recíproca.",
        "  3. Cada par propone un eje:  [uvw] = (h₁k₁l₁) × (h₂k₂l₂)",
        f"     Se descartan los que tienen índices mayores que {fi.MAX_INDICE_ZONA}.",
        "  4. Con ese eje se prueban las demás líneas. Se acepta un plano si cumple",
        "     h·u + k·v + l·w = 0   y además coinciden d y ángulo.",
        "  5. Primero va el eje que indexa más líneas; si empatan, cuentan el error y qué tan "
        "simple es el eje.",
        "",
        f"Eje elegido: {fi.texto_uvw(sol.uvw)}, con {sol.explicadas} de {len(medidas)} líneas. "
        f"Error medio: {_n(sol.err_d, 2)} % en d y {_n(sol.err_ang, 2)}° en ángulo.",
    ]
    if mejores:
        lineas.append("Nota: hay ejes que indexan más líneas: "
                      + ", ".join(fi.texto_uvw(s.uvw) for s in mejores[:5]) + ".")
    if iguales:
        mas = f" y {len(iguales) - 5} más" if len(iguales) > 5 else ""
        lineas.append("Otros ejes indexan la misma cantidad de líneas: " + ", ".join(
            f"{fi.texto_uvw(s.uvw)} ({_n(s.err_d, 2)} %; {_n(s.err_ang, 2)}°)"
            for s in iguales[:5]) + mas + ".")
    lineas += ["", "Que una ficha indexe la FFT no prueba que sea esa fase: otra con la misma "
                   "estructura y un parámetro de red parecido da los mismos planos."]
    return "\n".join(lineas)


def _asignacion(fase: fi.Fase, refl: fi.Reflexiones, m: fi.Medida, a: fi.Asignacion | None,
                sol: fi.Solucion, cubica: bool, cal: float, ang: float) -> str:
    """Por qué esta línea recibió ese plano, o ninguno."""
    d, tol = 10 / m.r, fi.tolerancia_relativa(m, cal)
    lineas = [
        f"Medido: d = {_n(d)} Å, ángulo {_n(m.angulo)}°.",
        f"Tolerancia en d: margen del spot (Δr/r) + calibración = {_n(100 * m.dr / m.r, 2)} + {_n(cal, 2)} = "
        f"{_n(100 * tol, 2)} %.   En ángulo: {_n(ang, 2)}°.", ""]
    if a is None:
        c = fi.candidatos(refl, m, cal)
        en_zona = c[np.abs(refl.g[c] @ sol.n) < 1e-6]
        if not len(c):
            j = int(np.argmin(np.abs(refl.d - d)))
            lineas.append("Ningún plano de la ficha tiene esa distancia. El más cercano es "
                          f"{refl.etiqueta[j]}, con d = {_n(refl.d[j])} Å "
                          f"({_n(100 * (d - refl.d[j]) / refl.d[j], 2)} %).")
        elif not len(en_zona):
            lineas.append("Hay planos con esa distancia, pero ninguno contiene el eje "
                          f"{fi.texto_uvw(sol.uvw)}.")
        else:
            err = fi.dif_angular(
                fi.angulo_en_pantalla(refl.g[en_zona], sol.e1, sol.e2, sol.theta1), m.angulo)
            lineas.append(f"Hay planos con esa distancia que contienen el eje "
                          f"{fi.texto_uvw(sol.uvw)}, pero en otra dirección: el más cercano está a "
                          f"{_n(err.min(), 2)}°.")
        return "\n".join(lineas + [
            "", "Puede ser de otro grano o de otra fase, o una reflexión prohibida o fraccionaria "
                "(se incluyen con las casillas de la ventana de indexado)."])
    if cubica:
        lineas.append(f"  d teórico = a / √(h² + k² + l²) = {_n(fase.celda[0])} / √"
                      f"{_n(_N(refl, a))} = {_n(a.d_teo)} Å")
    else:
        lineas.append(f"  d teórico = 1 / |h·a* + k·b* + l·c*| = {_n(a.d_teo)} Å   (a*, b*, c*: ejes de la "
                      "red recíproca de la ficha)")
    lineas += [
        f"  Diferencia = (d medido − d teórico) / d teórico = {_n(a.dif_pct, 2)} %",
        f"  Ángulo teórico = {_n(a.ang_teo)}°, a {_n(a.err_ang, 2)}° del medido",
        "",
        "El patrón teórico se orienta con una de las líneas medidas: en esa, la diferencia de "
        "ángulo es 0.",
        "Si varios planos cumplen, se elige el de menor suma de las dos diferencias, cada una "
        "dividida por su tolerancia.",
    ]
    if a.tipo == "fraccion":
        lineas += ["", "Las fraccionarias (1/3, 2/3) no existen en un cristal perfecto e infinito: "
                       "aparecen en placas delgadas o con defectos de apilamiento."]
    elif a.tipo == "prohibida":
        lineas += ["", "Es una reflexión prohibida por la simetría: puede aparecer por doble "
                       "difracción."]
    return "\n".join(lineas)


def _parametro(refl: fi.Reflexiones, medidas: list[fi.Medida], sol: fi.Solucion,
               parametros: list[fi.Parametro]) -> str:
    """Cómo se calculó el parámetro de red."""
    usados = [(i, 10 / m.r, a) for i, (m, a) in enumerate(zip(medidas, sol.asignaciones), 1)
              if a is not None]
    lineas = ["Fundamento: cada d medida, con su (hkl), dice cuánto mide la celda. De la ficha se usan "
              "solo los (hkl) y la simetría, no su parámetro de red.", ""]
    if len(parametros) == 1:  # cúbica
        lineas += ["Red cúbica:  a = d · √N,  con N = h² + k² + l²", ""]
        lineas += [f"  línea {i}  {a.etiqueta}:  a = {_n(d)} · √{_n(_N(refl, a))} = "
                   f"{_n(d * math.sqrt(_N(refl, a)))} Å" for i, d, a in usados]
        Ns = np.array([_N(refl, a) for _, _, a in usados])
        ds = np.array([d for _, d, _ in usados])
        lineas += ["", "Se combinan por cuadrados mínimos. Los spots lejanos (N grande) pesan "
                       "más, porque el mismo error en la FFT es una fracción menor de su distancia:",
                   "(Σ es la suma sobre todas las líneas)",
                   f"  a = √( Σ N·a² / Σ N ) = {_n(math.sqrt(np.sum(Ns**2 * ds**2) / Ns.sum()))} Å"]
    else:
        lineas += ["La red no es cúbica. Para cualquier red vale:",
                   "  1/d² = h²a*² + k²b*² + l²c*² + 2kl·b*c*·cos α* + 2hl·a*c*·cos β* "
                   "+ 2hk·a*b*·cos γ*",
                   "a*, b*, c*, α*, β*, γ* son los lados y ángulos de la red recíproca. La simetría dice cuáles de esos valores son independientes. Se ajustan por "
                   "cuadrados mínimos a las d medidas, y de ahí salen a, b, c y los ángulos. Los "
                   "spots lejanos pesan más.", ""]
        lineas += [f"  línea {i}  {a.etiqueta}:  d = {_n(d)} Å" for i, d, a in usados]
    lineas += ["", fi.texto_parametros(parametros)]
    if any(p.valor is None for p in parametros):
        lineas.append("Para lo que falta se necesitan spots que dependan de ese parámetro, por "
                      "ejemplo mirando el cristal en otra dirección.")
    if any(p.error is not None for p in parametros):
        lineas.append("El ± es el error estándar del ajuste: mide cuánto discrepan los spots "
                      "entre sí.")
    else:
        lineas.append("No lleva ± porque no sobra ningún spot para comparar.")
    lineas.append("No incluye el error de escala del microscopio (1–2 % es habitual), que corre "
                  "todos los valores juntos.")
    return "\n".join(lineas)


def pasos_indexado(fase: fi.Fase, refl: fi.Reflexiones, medidas: list[fi.Medida],
                   soluciones: list[fi.Solucion], sol: fi.Solucion, cal: float, ang: float,
                   prohibidas: bool, fracciones: bool) -> Pasos:
    """Los pasos del indexado, en orden."""
    parametros, _ = fi.parametros_de_red(fase, refl, medidas, sol)
    cubica = len(parametros) == 1
    pasos = [(f"Se calcularon los planos de {fase.ruta.name}",
              _ficha(fase, refl, prohibidas, fracciones), (fi.leer_cif, fi.reflexiones)),
             (f"Se buscó el eje de zona: {fi.texto_uvw(sol.uvw)}",
              _busqueda(medidas, soluciones, sol, cal, ang), (fi.buscar_zonas,))]
    pasos += [(f"Línea {i}: se le asignó {a.etiqueta}" if a else f"Línea {i}: quedó sin indexar",
               _asignacion(fase, refl, m, a, sol, cubica, cal, ang), (fi.candidatos, fi._evaluar))
              for i, (m, a) in enumerate(zip(medidas, sol.asignaciones), 1)]
    if parametros:
        pasos.append(("Se calculó el parámetro de red" if cubica
                      else "Se calcularon los parámetros de red",
                      _parametro(refl, medidas, sol, parametros), (fi.parametros_de_red,)))
    return pasos
