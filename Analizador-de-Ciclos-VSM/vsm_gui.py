"""Ventana del analizador de ciclos VSM.

Uso (con uv):
    uv run vsm_gui.py [archivo.dat ... | análisis.anavsm]

Al empezar se elige qué se analiza: Polvo o Pastilla. Cada elección abre su pestaña, con sus
muestras, sus gráficos (uno o varios paneles) y su tabla. La pestaña «Otras comparaciones» junta los
parámetros de todas y los grafica unos contra otros.

Los cálculos y las figuras están en vsm_core.py (funciones puras); este archivo solo maneja la
ventana, el mouse y el estado. Ver README.md.
"""

from __future__ import annotations

import csv
import math
import sys
import tkinter as tk
from pathlib import Path
from tkinter import colorchooser, filedialog, messagebox, simpledialog, ttk
from typing import NamedTuple

import matplotlib
import numpy as np

matplotlib.use("TkAgg")
matplotlib.rcParams["pdf.fonttype"] = 42  # en el .pdf, letras TrueType: el texto queda como texto
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from PIL.PngImagePlugin import PngInfo

import guardado
import metodologia as mt
import vsm_core as vc
from pantalla_como import PantallaComo

PROGRAMA = "VSM"
EXTENSION = ".anavsm"
FACTOR_ZOOM = 1.25
COLORES = ("#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#e377c2", "#17becf",
           "#7f7f7f", "#bcbd22")
MODOS = {"polvo": "Polvo", "pastilla": "Pastilla"}
ORDEN = "Muestra (en orden)"  # eje horizontal de «Otras comparaciones»: una muestra al lado de la otra
ESCALAS = ("Ajustar al ancho", "Ajustar a la ventana", "Tamaño real (100 %)")
TABLA = ("m_max", "mr", "hci", "mr_mmax", "s_estrella", "sfd3", "pico_dmdh", "area", "chi_i")
DIRECCIONES = {"OP": "Out of plane (OP)", "IP": "In plane (IP)"}
SECCIONES = {"mh": "M(H)", "bh": "B(H)", "derivada": "dM/dH"}
SOLO_PASTILLA_SECCION = {"bh"}  # B necesita el volumen: diámetro y espesor
# Gráficos de todas las muestras de cada sección: (clave, título, vista de vc.dibujar_paneles, sección,
# solo pastilla).
PAGINAS = (("ciclos", "Ciclos", "ciclo", "mh", False),
           ("ciclos_b", "Ciclos", "bh", "bh", True),
           ("derivadas", "Derivadas", "derivada", "derivada", False),
           ("segunda", "d²M/dH²", "segunda", "derivada", False),
           ("derivadas_b", "Derivadas de B", "dbdh", "derivada", True))
# Curva que se puede mostrar sobre las derivadas: ventana → (clave de `extras` de vc.dibujar_paneles, nombre).
EXTRAS = {"derivadas": ("mh", "M(H)"), "derivadas_b": ("bh", "B(H)")}
# Pestañas de indicadores: (clave, título, ajustes del cálculo, solo pastilla). Su sección: SECCION_INDICADOR.
# Cada ajuste: (campo de vc.Ajustes, rótulo, ayuda, tipo). Tipo: bool (casilla), (mín, máx, paso) (número) u
# opciones {valor: (rótulo, ayuda, ajustes de esa opción)}: botones de opción, cada uno con sus ajustes debajo.
INDICADORES = (
    ("mr_hci", "Remanencia y coercitividad", (
        ("puntos_interseccion", "Puntos de cada ajuste local", "Puntos de la recta en cada intersección con los ejes y en "
                                                        "±Mᵣ/2. Con 2 es la interpolación lineal.", (2, 200, 1)),), False),
    ("alto_campo", "Alto campo", (
        ("las_hmin", "Campo mínimo de la ley de aproximación (Oe)", "Se ajustan los puntos con |H| mayor o "
                                                                    "igual a este valor.", (0, 1e6, 500)),
        ("corregir_pendiente", "Restar la contribución lineal de alto campo",
         "Ajusta M = Mₛ·signo(H) + χ·H a los puntos de campo alto y resta χ·H a todos los puntos. Cambia M "
         "en todos los cálculos. Desactivado por defecto.", bool),
        ("h_corte", "Campo mínimo de la recta de alto campo (Oe)", "Se ajusta la recta con los puntos de |H| "
                                                                   "mayor o igual a este valor.", (0, 1e6, 500))),
     False),
    ("irr", "Campo de irreversibilidad", (
        ("corregir_deriva", "Corregir la deriva en el tiempo",
         "Resta a M una deriva que crece en línea recta con el tiempo (el orden de los puntos), para que el "
         "final del ciclo coincida con el principio (los dos en el campo máximo). Cambia M en todos los cálculos. "
         "Desactivado por defecto.", bool),
        ("criterio_irr", "Criterio", "", {
            "alto": ("ΔM constante respecto de su valor en campo alto",
                     "Valor de campo alto = mediana de ΔM en la zona de campo alto de cada lado. Las ramas se toman "
                     "como juntas mientras ΔM no se aparte de ese valor más que la tolerancia.", (
                ("tol_irr_alto", "Tolerancia (% de M a campo máximo)", "", (0, 100, 0.1)),
                ("ventana_irr_alto", "Ancho de la zona de campo alto (Oe)",
                 "Se cuenta desde el campo máximo hacia abajo.", (10, 1e6, 50)))),
            "pendientes": ("Pendientes de las dos ramas iguales",
                           "Las ramas se toman como juntas mientras sus pendientes dM/dH (suavizadas) no difieran "
                           "más que la tolerancia.", (
                ("tol_irr_pendiente", "Tolerancia (% del máximo de |dM/dH|)", "", (0, 100, 0.1)),
                ("ventana_sg", "Suavizado Savitzky–Golay: ventana (puntos)",
                 "El mismo de la sección dM/dH. 0: sin suavizar.", (0, 501, 2)),
                ("orden_sg", "Grado del polinomio", "El mismo de la sección dM/dH.", (0, 10, 1)))),
        }),), False),
    ("area", "Área del ciclo", (), False),
    ("chi", "Susceptibilidad inicial", (
        ("puntos_chi", "Puntos del ajuste", "Primeros puntos del tramo inicial que se usan en la recta.",
         (2, 2000, 1)),), False),
    ("bh", "B(H) y (BH)máx", (), True),
    ("dmdh", "dM/dH", (
        ("ventana_sg", "Suavizado Savitzky–Golay: ventana (puntos)", "El mismo de la barra de Derivadas. "
                                                                     "0: sin suavizar.", (0, 501, 2)),
        ("orden_sg", "Grado del polinomio", "El mismo de la barra de Derivadas.", (0, 10, 1)),
        ("extremos_dmdh", "Campo máximo usado (% del máximo medido)", "Más allá el campo da la vuelta y dM/dH se "
                                                             "dispara: no se deriva.", (50, 100, 1)),
        ("prominencia_picos", "Prominencia mínima de un pico (% del mayor)",
         "Altura de un máximo sobre su base, para contarlo como pico.", (1, 100, 1)),
        ("ajuste_pico", "Ajuste del pico (a la dM/dH sin suavizar)", "", {
            "ninguno": ("Ninguno", "", ()),
            "gauss": ("Gaussiana", "A·exp(−4 ln2 (H − H₀)²/w²) + c", ()),
            "lorentz": ("Lorentziana", "A / (1 + 4 (H − H₀)²/w²) + c", ()),
            "pvoigt": ("Pseudo-Voigt", "η·Lorentziana + (1 − η)·Gaussiana, misma A, H₀ y w; 0 ≤ η ≤ 1", ()),
            "lognormal": ("Log-normal", "A·exp(−(ln|H| − μ)²/(2σ²)) + c, solo del lado del pico", ())})),
     False),
)
INDICADORES = INDICADORES + (("dbdh", "dB/dH", INDICADORES[-1][2], True),)  # mismos ajustes que dM/dH
SECCION_INDICADOR = {"dmdh": "derivada", "dbdh": "derivada", "bh": "bh"}  # las demás: M(H)
DIBUJOS_INDICADOR = {
    "mr_hci": lambda fig, c, p, aj: vc.dibujar_mr_hci(fig, c, p, aj),
    "alto_campo": lambda fig, c, p, aj: vc.dibujar_ley(fig, c, aj),
    "irr": lambda fig, c, p, aj: vc.dibujar_irreversibilidad(fig, c, p, aj),
    "area": lambda fig, c, p, aj: vc.dibujar_area(fig, c, p),
    "chi": lambda fig, c, p, aj: vc.dibujar_chi(fig, c, aj),
    "bh": lambda fig, c, p, aj: vc.dibujar_bh_muestra(fig, c),
    "dmdh": lambda fig, c, p, aj: vc.dibujar_pico_dmdh(fig, c, aj),
    "dbdh": lambda fig, c, p, aj: vc.dibujar_pico_dmdh(fig, c, aj, "B"),
}
TABLA_PASTILLA = ("N", "hc_b", "bhmax")
SETUP = ("Experiment", "MaxField", "FieldIncrement", "Points", "RampRate", "AverageTime",
         "SaturationField", "ExperimentTime", "TimeConstant", "Sensitivity")


def _num(texto: str) -> float | None:
    """Número escrito con coma o punto; None si está vacío o no es número."""
    try:
        return float(texto.replace(",", ".")) if texto.strip() else None
    except ValueError:
        return None


def escribir_csv(ruta: Path, titulos: list[str], columnas: list) -> None:
    """Tabla en columnas: separador «,», punto decimal, números con 10 cifras significativas y
    celda vacía donde no hay valor (para Origin y Python)."""
    def celda(v):
        if isinstance(v, (float, np.floating)):
            return f"{v:.10g}" if math.isfinite(v) else ""
        return str(v)
    with open(ruta, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(titulos)
        w.writerows([celda(v) for v in fila] for fila in zip(*columnas))


def _fmt(v, cifras: int = 5) -> str:
    """Número con `cifras` cifras significativas y coma decimal; «—» si no hay valor."""
    if not isinstance(v, (int, float)):
        return str(v)
    if not math.isfinite(v):
        return "—"
    return f"{v:.{cifras}g}".replace(".", ",")


def unidades_equipo(med: vc.Medicion) -> dict[str, str]:
    """Unidad de cada dato del Setup y de los Results, según las unidades que declara el archivo (Units).

    Solo las conocidas: un dato sin unidad acá es adimensional o de unidad desconocida.
    """
    u = med.secciones.get("Units", {})
    campo, momento = u.get("AppliedFieldUnit", "G"), u.get("MomentUnit", "emu")
    tablas = {
        campo: ("MaxField", "MinField", "FieldIncrement", "SaturationField", "Coercivity", "PositiveCoercivity",
                "NegativeCoercivity", "dH1", "dH2", "dH3", "FieldAtHalfMs", "FieldAtMs"),
        f"{campo}/s": ("RampRate",),
        "s": ("AverageTime", "TimeConstant"),
        momento: ("Retentivity", "PositiveRetentivity", "NegativeRetentivity", "Magnetization",
                  "PositiveMagnetization", "NegativeMagnetization", "MomentMean", "MomentRMS", "Span"),
        f"{momento}·{campo}": ("TotalArea", "AreaFirstQuad", "AreaSecondQuad", "AreaThirdQuad", "AreaFourthQuad"),
        f"{momento}/{campo}": ("SlopeAtHc", "InitialSlope"),
        "%": ("SpanAsPercentOfRange", "RMSAsPercentOfRange", "SpanAsPercentOfMean"),
    }
    return {clave: unidad for unidad, claves in tablas.items() for clave in claves}


class Ayuda:
    """Texto que aparece al dejar el mouse sobre un control."""

    def __init__(self, control, texto: str):
        self.control, self.texto, self.globo = control, texto, None
        control.bind("<Enter>", self.mostrar, add="+")
        control.bind("<Leave>", self.ocultar, add="+")

    def mostrar(self, _=None):
        self.ocultar()
        self.globo = tk.Toplevel(self.control)
        self.globo.wm_overrideredirect(True)
        self.globo.geometry(f"+{self.control.winfo_rootx()}+"
                            f"{self.control.winfo_rooty() + self.control.winfo_height() + 4}")
        tk.Label(self.globo, text=self.texto, justify=tk.LEFT, bg="#ffffe0", relief=tk.SOLID,
                 bd=1, padx=6, pady=4, wraplength=420).pack()

    def ocultar(self, _=None):
        if self.globo is not None:
            self.globo.destroy()
            self.globo = None


# ------------------------------------------------- estado (funciones puras)


def selector_color(padre, var: tk.StringVar, de_la_muestra: bool = False) -> ttk.Frame:
    """Muestra del color y «Elegir…»; con `de_la_muestra`, también «De la muestra» (deja el color vacío)."""
    f = ttk.Frame(padre)
    muestra = tk.Label(f, width=3, relief=tk.SUNKEN)
    muestra.pack(side=tk.LEFT, padx=(0, 4))

    def pintar(*_):
        muestra.configure(bg=var.get() or f.winfo_toplevel().cget("bg"), text="" if var.get() else "—")
    var.trace_add("write", pintar)
    pintar()

    def elegir():
        color = colorchooser.askcolor(color=var.get() or None, parent=f)[1]
        if color:
            var.set(color)
    ttk.Button(f, text="Elegir…", width=7, command=elegir).pack(side=tk.LEFT)
    if de_la_muestra:
        ttk.Button(f, text="De la muestra", command=lambda: var.set("")).pack(side=tk.LEFT, padx=(2, 0))
    return f


INDICACION_ANOTACION = {
    "texto": "clic en el gráfico donde va el texto.",
    "flecha": "arrastrar desde la posición del texto hasta el punto señalado.",
    "rectángulo": "arrastrar de una esquina a la opuesta.",
    "elipse": "arrastrar de una esquina a la opuesta del rectángulo que la contiene.",
    "línea": "arrastrar de un extremo al otro.",
}


def texto_valido(texto: str) -> str | None:
    """None si matplotlib puede dibujar el texto (incluida la notación entre $…$); si no, el error."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    fig = Figure()
    FigureCanvasAgg(fig)
    fig.text(0, 0, texto)
    try:
        fig.canvas.draw()
    except ValueError as e:
        return str(e).splitlines()[0]
    return None


class Item(NamedTuple):
    """Una medición abierta, con lo que dijo el usuario de ella."""
    med: vc.Medicion
    muestra: vc.Muestra
    nombre: str
    color: str
    panel: int = 1
    variable: float | None = None  # valor propio para comparar (p. ej. temperatura del tratamiento)


def color_libre(items) -> str:
    usados = {i.color for i in items}
    return next((c for c in COLORES if c not in usados), COLORES[len(items) % len(COLORES)])


def limites_zoom(lim, centro: float, factor: float, eje=None):
    """Achica (factor > 1) o agranda el intervalo alrededor de `centro`. Con `eje` (xaxis o yaxis), la cuenta
    se hace en la escala de ese eje: en un eje logarítmico, en log(valor), y el límite nunca llega a ≤ 0."""
    t = eje.get_transform() if eje is not None else None
    if t is None:
        a, b = lim
        return centro - (centro - a) / factor, centro + (b - centro) / factor
    a, b, c = (float(t.transform([[v]])[0][0]) for v in (*lim, centro))
    nuevos = c - (c - a) / factor, c + (b - c) / factor
    return tuple(float(t.inverted().transform([[v]])[0][0]) for v in nuevos)


def limites_movidos(lim, desplazamiento: float, eje) -> tuple:
    """Corre el intervalo `desplazamiento` veces su ancho, en la escala del eje (en un eje logarítmico, en
    log(valor): se mueve lo mismo en décadas en cualquier parte)."""
    t = eje.get_transform()
    a, b = (float(t.transform([[v]])[0][0]) for v in lim)
    d = desplazamiento * (b - a)
    return tuple(float(t.inverted().transform([[v]])[0][0]) for v in (a - d, b - d))


# ------------------------------------------------------------------- pestaña


class Pestana(ttk.Frame):
    """Una pestaña de análisis: polvo o pastilla."""

    def __init__(self, app: "App", modo: str):
        super().__init__(app.nb)
        self.app, self.modo = app, modo
        self._indicador_programado = None  # pestaña de indicador a rehacer (`refrescar_indicador`)
        self.items: list[Item] = []
        self.aj = vc.Ajustes()
        self.vista = "ciclo"
        self._cache: dict = {}
        # Divisores que se arrastran con el mouse: lista | gráfico.
        self.division = ttk.PanedWindow(self, orient=tk.HORIZONTAL)
        self.division.pack(fill=tk.BOTH, expand=True)
        self._armar_izquierda()
        self._armar_derecha()
        self._divisores_puestos = False
        self.division.bind("<Configure>", self._poner_divisores, add="+")

    # ------------------------------------------------------------- widgets

    def _armar_izquierda(self):
        f = self.columna_izquierda = ttk.Frame(self.division, padding=6)
        self.division.add(f, weight=0)
        ttk.Button(f, text="Abrir mediciones (.dat / .txt)…", command=self.abrir).pack(fill=tk.X)
        ttk.Label(f, text="Muestras", padding=(0, 8, 0, 2)).pack(anchor=tk.W)
        self.lista = ttk.Treeview(f, columns=("panel",), height=7, selectmode="extended")
        self.lista.heading("#0", text="Archivo")
        self.lista.heading("panel", text="Panel")
        self.lista.column("#0", width=270)
        self.lista.column("panel", width=50, anchor=tk.CENTER)
        self.lista.pack(fill=tk.X)
        self.lista.bind("<<TreeviewSelect>>", lambda e: self.elegir())
        Ayuda(self.lista, "Ctrl + clic o Mayús + clic: elegir varias muestras.\n"
                          "Clic derecho: mover las elegidas a otro panel.")
        self.menu_paneles = tk.Menu(self, tearoff=False, postcommand=self._llenar_menu_paneles)
        self.lista.bind("<Button-3>", self._menu_en_lista)
        fila = ttk.Frame(f)
        fila.pack(fill=tk.X, pady=4)
        for texto, orden in (("▲", lambda: self.mover(-1)), ("▼", lambda: self.mover(1)),
                             ("Quitar", self.quitar)):
            ttk.Button(fila, text=texto, width=3 if len(texto) == 1 else 8,
                       command=orden).pack(side=tk.LEFT, padx=1)
        b = ttk.Menubutton(fila, text="Mover al panel", menu=self.menu_paneles)
        b.pack(side=tk.LEFT, padx=(6, 0))
        Ayuda(b, "Mueve las muestras elegidas a un panel existente o a uno nuevo.")

        g = ttk.LabelFrame(f, text="Datos de la muestra elegida", padding=6)
        g.pack(fill=tk.X, pady=4)
        self.vars = {k: tk.StringVar() for k in ("nombre", "masa", "diametro", "espesor", "direccion",
                                                  "panel", "variable")}
        campos = [("nombre", "Etiqueta en el gráfico", 22), ("masa", "Masa (mg)", 8)]
        if self.modo == "pastilla":
            campos += [("diametro", "Diámetro (mm)", 8), ("espesor", "Espesor (mm)", 8)]
        campos += [("panel", "Panel", 5),
                   ("variable", "Valor para comparar", 8)]
        ayudas = {
            "masa": "Masa de la muestra. Sin masa, M queda en emu.",
            "panel": "En qué panel se dibuja. Mismo número = mismo panel.",
            "variable": "Valor numérico de cada muestra (temperatura del tratamiento, tiempo, "
                        "composición…). En «Otras comparaciones» se pueden graficar los parámetros "
                        "contra este valor.",
            "diametro": "De la pastilla. Con el espesor da el volumen y el factor desmagnetizante.",
        }
        for i, (k, rotulo, ancho) in enumerate(campos):
            r = ttk.Label(g, text=rotulo)
            r.grid(row=i, column=0, sticky=tk.W, pady=1)
            e = ttk.Entry(g, textvariable=self.vars[k], width=ancho)
            e.grid(row=i, column=1, sticky=tk.W)
            e.bind("<Return>", lambda ev: self.aplicar_muestra())
            if k in ayudas:
                Ayuda(r, ayudas[k])
        i = len(campos)
        if self.modo == "pastilla":
            ttk.Label(g, text="Dirección del campo").grid(row=i, column=0, sticky=tk.W)
            cb = ttk.Combobox(g, textvariable=self.vars["direccion"], values=tuple(DIRECCIONES.values()),
                              state="readonly", width=18)
            cb.grid(row=i, column=1, sticky=tk.W)
            cb.bind("<<ComboboxSelected>>", lambda e: self.aplicar_muestra())
            Ayuda(cb, "Out of plane (OP): campo perpendicular a las caras de la pastilla.\n"
                      "In plane (IP): campo paralelo a las caras.")
            i += 1
        fila = ttk.Frame(g)
        fila.grid(row=i, column=0, columnspan=2, sticky=tk.EW, pady=(6, 0))
        ttk.Button(fila, text="Aplicar", command=self.aplicar_muestra).pack(side=tk.LEFT)
        self.boton_color = tk.Button(fila, text="Color", width=8, relief=tk.GROOVE, command=self.elegir_color)
        self.boton_color.pack(side=tk.LEFT, padx=6)
        if self.modo == "pastilla":
            b = ttk.Button(fila, text="Copiar a todas", command=self.copiar_a_todas)
            b.pack(side=tk.LEFT)
            Ayuda(b, "Copia a todas las muestras de la pestaña el diámetro y el espesor de la elegida. "
                     "La masa no.")

        ttk.Label(f, text="Datos de la medición (del archivo)", padding=(0, 8, 0, 2)).pack(anchor=tk.W)
        marco = ttk.Frame(f)
        marco.pack(fill=tk.BOTH, expand=True)
        self.arbol_datos = ttk.Treeview(marco, columns=("valor", "unidad"), show="tree headings")
        self.arbol_datos.heading("#0", text="Dato")
        self.arbol_datos.heading("valor", text="Valor")
        self.arbol_datos.heading("unidad", text="Unidad")
        self.arbol_datos.column("#0", width=170)
        self.arbol_datos.column("valor", width=120)
        self.arbol_datos.column("unidad", width=70)
        barra = ttk.Scrollbar(marco, command=self.arbol_datos.yview)
        self.arbol_datos.configure(yscrollcommand=barra.set)
        barra.pack(side=tk.RIGHT, fill=tk.Y)
        self.arbol_datos.pack(fill=tk.BOTH, expand=True)

    @staticmethod
    def _grupo(padre, titulo: str) -> ttk.LabelFrame:
        g = ttk.LabelFrame(padre, text=titulo, padding=(6, 2, 6, 4))
        g.pack(side=tk.LEFT, padx=(0, 6), fill=tk.Y)
        return g

    def _armar_derecha(self):
        p = ttk.Frame(self.division)
        self.division.add(p, weight=1)
        f1 = ttk.Frame(p, padding=(4, 4, 4, 0))
        f1.pack(side=tk.TOP, fill=tk.X)
        g = self._grupo(f1, "Sección")
        self.var_seccion = tk.StringVar(value=SECCIONES["mh"])
        cb = ttk.Combobox(g, textvariable=self.var_seccion, state="readonly", width=10,
                          values=tuple(v for k, v in SECCIONES.items()
                                       if self.modo == "pastilla" or k not in SOLO_PASTILLA_SECCION))
        cb.pack(side=tk.LEFT)
        cb.bind("<<ComboboxSelected>>", lambda e: self.cambiar_seccion())
        g = self._grupo(f1, "Resultados")
        for texto, orden in (("¿Cómo se hizo?", self.ver_como),
                             ("Figura combinada…", self.figura_combinada)):
            ttk.Button(g, text=texto, command=orden).pack(side=tk.LEFT, padx=(0, 4))

        vertical = self.division_vertical = ttk.PanedWindow(p, orient=tk.VERTICAL)
        vertical.pack(fill=tk.BOTH, expand=True)
        marco = self.marco_tabla = ttk.Frame(vertical)
        claves = TABLA + (TABLA_PASTILLA if self.modo == "pastilla" else ())
        self.tabla = ttk.Treeview(marco, columns=("u",) + claves, show="tree headings", height=6,
                                  selectmode="browse")
        self.tabla.heading("#0", text="Muestra")
        self.tabla.column("#0", width=230)
        self.tabla.heading("u", text="Unidad M")
        self.tabla.column("u", width=70, anchor=tk.CENTER)
        for k in claves:
            nombre = vc.NOMBRES[k]
            self.tabla.heading(k, text=nombre)
            self.tabla.column(k, width=max(95, 7 * len(nombre)), anchor=tk.CENTER)
        barra = ttk.Scrollbar(marco, orient=tk.HORIZONTAL, command=self.tabla.xview)
        self.tabla.configure(xscrollcommand=barra.set)
        barra.pack(side=tk.BOTTOM, fill=tk.X)
        self.tabla.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

        # Pestañas de la sección: la de todas las muestras y las de cada indicador.
        self.nb_sec = ttk.Notebook(vertical)
        vertical.add(self.nb_sec, weight=1)
        vertical.add(marco, weight=0)
        # Cada pestaña de la sección es un Grafico: misma barra y misma lógica, con su propio aspecto,
        # sus anotaciones y su guardado.
        self.paginas: dict[str, Grafico] = {}
        for clave, titulo, vista, seccion, solo_pastilla in PAGINAS:
            if solo_pastilla and self.modo != "pastilla":
                continue
            pg = Grafico(self.nb_sec, self, titulo, "ciclos", ["m_max", "mr", "hci", "mr_mmax"])
            pg.clave = clave
            vista_de = (lambda: self.vista) if clave == "ciclos" else (lambda v=vista: v)
            pg.dibujo = lambda fig, estilo, anot, tabla, v=vista_de: self._dibujo_pagina(v(), fig, estilo, anot, tabla)
            pg.tamano = lambda estilo, tabla, v=vista_de: self._tamano_pagina(v(), estilo, tabla)
            pg.visible = lambda pg=pg: self.nb_sec.select() == str(pg)
            pg.vista, pg.paneles = vista_de, self.paneles_en_orden
            pg.opciones_tabla, pg.tabla = self._opciones_tabla, self._tabla_ciclos
            pg.nombre_archivo = lambda v=vista_de: f"{self.modo}_{v()}"
            pg.metadatos = lambda s=seccion, t=titulo: self.metadatos_figura(f"{SECCIONES[s]} · {t}", self.items)
            self.nb_sec.add(pg, text=titulo)
            if seccion != "mh":
                self.nb_sec.hide(pg)
            self.paginas[clave] = pg
        pg = self.pagina_ciclos = self.paginas["ciclos"]
        abajo = pg.extra_abajo
        self.var_deriva = tk.BooleanVar(value=False)
        c = ttk.Checkbutton(abajo, text="Corregir la deriva en el tiempo", variable=self.var_deriva,
                            command=lambda: self.cambiar_ajuste(corregir_deriva=self.var_deriva.get()))
        c.pack(side=tk.RIGHT, padx=(8, 0))
        Ayuda(c, "Resta a M una deriva que crece en línea recta con el tiempo (el orden de los puntos), para que "
                 "el final del ciclo coincida con el principio (los dos en el campo máximo). Cambia M en todos los "
                 "cálculos. El diagnóstico está en la pestaña «Campo de irreversibilidad».")
        # Suavizado: un solo valor (las mismas variables) en las tres ventanas de derivadas. «Mostrar M(H)» y
        # «Mostrar B(H)»: una casilla propia de cada ventana (EXTRAS).
        self.vars_derivada = {campo: tk.StringVar(value=f"{getattr(self.aj, campo):g}")
                              for campo in ("ventana_sg", "orden_sg")}
        self.vars_extras = {}
        for clave_pagina in ("derivadas", "segunda", "derivadas_b"):
            if clave_pagina not in self.paginas:
                continue
            barra = ttk.Frame(self.paginas[clave_pagina].extra_abajo)
            barra.pack(side=tk.RIGHT)
            for campo, rotulo, ayuda in (
                    ("ventana_sg", "Suavizado Savitzky–Golay: ventana (puntos)", "0: sin suavizar."),
                    ("orden_sg", "Grado del polinomio", "Grado del polinomio del suavizado.")):
                r = ttk.Label(barra, text=rotulo)
                r.pack(side=tk.LEFT, padx=(8, 2))
                Ayuda(r, ayuda)
                e = ttk.Spinbox(barra, textvariable=self.vars_derivada[campo], from_=0, to=501, increment=1,
                                width=5, command=self._aplicar_derivada)
                e.pack(side=tk.LEFT)
                e.bind("<Return>", lambda ev: self._aplicar_derivada())
            if clave_pagina in EXTRAS:
                clave, curva = EXTRAS[clave_pagina]
                var = self.vars_extras[clave] = tk.BooleanVar(value=False)
                cb = ttk.Checkbutton(barra, text=f"Mostrar {curva}", variable=var, command=self.dibujar)
                cb.pack(side=tk.LEFT, padx=(8, 0))
                Ayuda(cb, f"Pone sobre cada panel su {curva}, con el mismo eje H.")
        self.indicadores: dict[str, PestanaIndicador] = {}
        for clave, titulo, campos, solo_pastilla in INDICADORES:
            if solo_pastilla and self.modo != "pastilla":
                continue
            pi = PestanaIndicador(self.nb_sec, self, clave, titulo, campos)
            self.nb_sec.add(pi, text=titulo)
            self.indicadores[clave] = pi
            if SECCION_INDICADOR.get(clave, "mh") != "mh":
                self.nb_sec.hide(pi)
        self.nb_sec.bind("<<NotebookTabChanged>>", lambda e: self._cambio_pestana())

    def _cambio_pestana(self):
        pg = next((g for g in self.paginas.values() if str(g) == self.nb_sec.select()), None)
        if pg is not None:
            pg.dibujar_si_falta()
        else:
            self.refrescar_indicador()

    def _poner_divisores(self, ev=None):
        """Posición inicial de los divisores (después el usuario los mueve con el mouse)."""
        if self._divisores_puestos or self.division.winfo_width() < 200:
            return
        self._divisores_puestos = True
        self.update_idletasks()
        self.division.sashpos(0, self.columna_izquierda.winfo_reqwidth())
        alto = self.division_vertical.winfo_height()
        self.division_vertical.sashpos(0, max(200, alto - self.marco_tabla.winfo_reqheight()))

    def indicador_activo(self) -> PestanaIndicador | None:
        sel = self.nb_sec.select()
        return next((pi for pi in self.indicadores.values() if str(pi) == sel), None)

    def refrescar_indicador(self):
        """Pide rehacer la pestaña de indicador a la vista. Los pedidos seguidos se juntan en uno."""
        if self._indicador_programado is None:
            self._indicador_programado = self.after_idle(self._refrescar_indicador_ahora)

    def _refrescar_indicador_ahora(self):
        self._indicador_programado = None
        pi = self.indicador_activo()
        if pi is not None:
            pi.refrescar()

    def seccion(self) -> str:
        return next(k for k, v in SECCIONES.items() if v == self.var_seccion.get())

    def cambiar_seccion(self):
        """Muestra los gráficos (PAGINAS) y las pestañas de indicadores de la sección elegida."""
        seccion = self.seccion()
        visibles = [k for k, _, _, sec, _ in PAGINAS if sec == seccion and k in self.paginas]
        for clave, pg in self.paginas.items():
            if clave in visibles:
                self.nb_sec.add(pg)
            else:
                self.nb_sec.hide(pg)
        for clave, pi in self.indicadores.items():
            if SECCION_INDICADOR.get(clave, "mh") == seccion:
                self.nb_sec.add(pi)
            else:
                self.nb_sec.hide(pi)
        if visibles:
            self.nb_sec.select(self.paginas[visibles[0]])
        self.dibujar()

    def cambiar_ajuste(self, **cambios):
        """Cambia ajustes del cálculo (valen para todas las muestras de la pestaña) y recalcula."""
        nuevo = self.aj._replace(**cambios)
        if nuevo != self.aj:
            self.aj = nuevo
            self._sincronizar_controles()
            self.refrescar()

    def _sincronizar_controles(self):
        """Los ajustes que tienen control en dos lugares (barra de Ciclos/Derivadas y una pestaña de
        indicador) muestran el mismo valor."""
        self.var_deriva.set(self.aj.corregir_deriva)
        for campo, var in self.vars_derivada.items():
            var.set(f"{getattr(self.aj, campo):g}")

    def _aplicar_derivada(self):
        cambios = {}
        for campo, var in self.vars_derivada.items():
            v = _num(var.get())
            if v is None or v < 0:
                messagebox.showerror("Suavizado", f"Valor no válido: {var.get()!r}", parent=self)
                return
            cambios[campo] = int(v)
        self.cambiar_ajuste(**cambios)

    # ----------------------------------------------------------- ayudas

    @property
    def elegido(self) -> int | None:
        """La primera muestra elegida (la que se muestra en «Datos de la muestra elegida»)."""
        sel = self.lista.selection()
        return int(sel[0]) if sel else None

    @property
    def elegidos(self) -> list[int]:
        return [int(s) for s in self.lista.selection()]

    def _llenar_menu_paneles(self):
        m = self.menu_paneles
        m.delete(0, tk.END)
        for pnum in self.paneles_en_orden() if self.items else []:
            n = sum(it.panel == pnum for it in self.items)
            m.add_command(label=f"Panel {pnum} ({n} muestra{'s' if n != 1 else ''})",
                          command=lambda p=pnum: self.mover_a_panel(p))
        m.add_separator()
        m.add_command(label="Panel nuevo", command=lambda: self.mover_a_panel(None))

    def _menu_en_lista(self, ev):
        fila = self.lista.identify_row(ev.y)
        if fila and fila not in self.lista.selection():
            self.lista.selection_set(fila)
        if self.lista.selection():
            self.menu_paneles.tk_popup(ev.x_root, ev.y_root)

    def mover_a_panel(self, panel: int | None):
        """Pone las muestras elegidas en `panel` (None: en un panel nuevo, después del último)."""
        elegidos = self.elegidos
        if not elegidos:
            return
        if panel is None:
            panel = max(it.panel for it in self.items) + 1
        for i in elegidos:
            self.items[i] = self.items[i]._replace(panel=panel)
        self._numerar_paneles()
        self.refrescar(elegir=elegidos)

    def _numerar_paneles(self):
        """Renumera los paneles en uso como 1, 2, 3… (mismo orden); las anotaciones siguen a su panel."""
        nuevo = {viejo: k + 1 for k, viejo in enumerate(sorted({it.panel for it in self.items}))}
        self.items = [it._replace(panel=nuevo[it.panel]) for it in self.items]
        for g in self.paginas.values():
            g.anotaciones = [a._replace(panel=nuevo[a.panel]) for a in g.anotaciones if a.panel in nuevo]

    def calcular(self, it: Item):
        """(curvas, parámetros) de una muestra; se guardan para no recalcular."""
        clave = (id(it.med), it.muestra, self.aj)
        if clave not in self._cache:
            c = vc.preparar(it.med, it.muestra, self.aj)
            self._cache[clave] = (c, vc.parametros(c, it.muestra, self.aj))
        return self._cache[clave]

    def series(self) -> list[vc.Serie]:
        return [vc.Serie(it.nombre, self.calcular(it)[0], it.color, it.panel, self.aj) for it in self.items]

    # ---------------------------------------------------------- muestras

    def abrir(self, rutas=None):
        rutas = rutas or filedialog.askopenfilenames(
            parent=self, title="Mediciones del VSM",
            filetypes=[("VSM", "*.dat *.txt"), ("Archivo madre", "*.dat"), ("Texto", "*.txt")])
        errores = []
        for ruta in rutas:
            try:
                med = vc.leer(ruta)
            except (OSError, ValueError) as e:
                errores.append(f"{Path(ruta).name}: {e}")
                continue
            self.app.fuentes[str(ruta)] = Path(ruta).read_bytes()
            mu = vc.Muestra(modo=self.modo)
            panel = max((i.panel for i in self.items), default=0) + 1
            self.items.append(Item(med, mu, med.nombre, color_libre(self.items), panel))
        if errores:
            messagebox.showerror("Abrir", "\n".join(errores), parent=self)
        self.refrescar(elegir=len(self.items) - 1)

    def refrescar(self, elegir: int | list[int] | None = None):
        """Lista, gráfico y tabla. `elegir`: muestra o muestras a dejar elegidas (None: las de antes)."""
        actuales = self.elegidos if elegir is None else ([elegir] if isinstance(elegir, int) else elegir)
        self.lista.delete(*self.lista.get_children())
        for i, it in enumerate(self.items):
            self.lista.insert("", tk.END, iid=str(i), text=Path(it.med.ruta).name, values=(it.panel,), tags=(f"c{i}",))
            self.lista.tag_configure(f"c{i}", foreground=it.color)
        if self.items and actuales:
            self.lista.selection_set([str(min(max(i, 0), len(self.items) - 1)) for i in actuales])
        self.dibujar()
        self._llenar_tabla()
        self.refrescar_indicador()
        self.app.parametros_cambiaron()

    def elegir(self):
        i = self.elegido
        if i is None:
            return
        it = self.items[i]
        mu = it.muestra
        valores = {"nombre": it.nombre, "masa": mu.masa_mg, "diametro": mu.diametro_mm,
                   "espesor": mu.espesor_mm, "direccion": DIRECCIONES[mu.direccion],
                   "panel": it.panel, "variable": it.variable}
        for k, v in valores.items():
            self.vars[k].set("" if v is None else (v if isinstance(v, str) else f"{v:g}"))
        self.boton_color.configure(bg=it.color)
        self._llenar_datos(it)
        self.refrescar_indicador()

    def _llenar_datos(self, it: Item):
        a = self.arbol_datos
        a.delete(*a.get_children())
        c, p = self.calcular(it)
        nodo = a.insert("", tk.END, text="Muestra", open=True)
        for texto, valor, u in (("Archivo", Path(it.med.ruta).name, ""), ("Puntos", len(it.med.H), ""),
                                ("Unidad de M", c.unidad, "")) + tuple(("Aviso", t, "") for t in c.avisos):
            a.insert(nodo, tk.END, text=texto, values=(str(valor), u))
        unidades = unidades_equipo(it.med)
        for seccion, claves in (("Units", None), ("Setup", SETUP), ("Results", None), ("Cabecera", None)):
            datos = it.med.secciones.get(seccion)
            if not datos:
                continue
            nodo = a.insert("", tk.END, text=f"{seccion} (equipo)" if seccion == "Results" else seccion,
                            open=seccion != "Results")
            for k in (claves or datos.keys()):
                v = datos.get(k)
                if isinstance(v, list):
                    v = ", ".join(v) if len(v) < 8 else f"lista de {len(v)} valores"
                if v not in (None, "", "0") or seccion == "Units":
                    a.insert(nodo, tk.END, text=k, values=(v, unidades.get(k, "")))

    def aplicar_muestra(self):
        i = self.elegido
        if i is None:
            return
        it = self.items[i]
        v = {k: _num(var.get()) for k, var in self.vars.items() if k not in ("nombre", "direccion")}
        mu = it.muestra._replace(
            masa_mg=v["masa"], diametro_mm=v["diametro"], espesor_mm=v["espesor"],
            direccion=next((k for k, d in DIRECCIONES.items() if d == self.vars["direccion"].get()), "OP"))
        panel = int(v["panel"]) if v["panel"] and v["panel"] >= 1 else it.panel
        self.items[i] = it._replace(muestra=mu, nombre=self.vars["nombre"].get() or it.nombre, panel=panel,
                                    variable=v["variable"])
        self.refrescar()

    def copiar_a_todas(self):
        """Pone en todas las muestras el diámetro y el espesor de la elegida (no la masa)."""
        i = self.elegido
        if i is None:
            return
        self.aplicar_muestra()
        ref = self.items[i].muestra
        self.items = [it._replace(muestra=it.muestra._replace(
            diametro_mm=ref.diametro_mm, espesor_mm=ref.espesor_mm))
            for it in self.items]
        self.refrescar()

    def elegir_color(self):
        i = self.elegido
        if i is None:
            return
        color = colorchooser.askcolor(color=self.items[i].color, parent=self)[1]
        if color:
            self.items[i] = self.items[i]._replace(color=color)
            self.refrescar()

    def mover(self, paso: int):
        i = self.elegido
        if i is None or not 0 <= i + paso < len(self.items):
            return
        self.items[i], self.items[i + paso] = self.items[i + paso], self.items[i]
        self.refrescar(elegir=i + paso)

    def quitar(self):
        elegidos = self.elegidos
        if not elegidos:
            return
        for i in sorted(elegidos, reverse=True):
            del self.items[i]
        self._numerar_paneles()
        self.refrescar(elegir=max(0, min(elegidos) - 1))

    # ------------------------------------------------------------ gráfico

    def dibujar(self):
        """Pide redibujar los gráficos de todas las muestras (cada uno se dibuja cuando está a la vista y
        mantiene su zoom)."""
        for g in self.paginas.values():
            g.dibujar()

    def _dibujo_pagina(self, vista, fig, estilo, anotaciones, tabla, series=None):
        series = self.series() if series is None else series
        if not series:
            fig.clear()
            return []
        return vc.dibujar_paneles(fig, series, vista, estilo, anotaciones, tabla, self.extras())

    def extras(self) -> tuple:
        """Curvas que se muestran sobre las derivadas: "mh" (M(H), en Derivadas) y "bh" (B(H), en Derivadas
        de B)."""
        return tuple(k for k, var in self.vars_extras.items() if var.get())

    def figura_combinada(self):
        if not self.items:
            messagebox.showinfo("Figura combinada", "Primero abrí mediciones.", parent=self)
            return
        VentanaCombinada(self)

    def bloques_metadatos(self, items) -> list[tuple[str, list[str]]]:
        """Datos y parámetros de cada muestra y los ajustes del cálculo (para los metadatos del .png)."""
        bloques = []
        for it in items:
            c, p = self.calcular(it)
            lineas = vc.texto_muestra(Path(it.med.ruta).name, it.muestra, c.unidad, p)
            if it.variable is not None:
                lineas.append(f"{self.app.comparar.var_nombre_variable.get()} = {it.variable:g}")
            bloques.append((f"Muestra: {it.nombre}", lineas))
        return bloques + [(f"Ajustes del cálculo: {MODOS[self.modo]}", vc.texto_ajustes(self.aj))]

    def metadatos_figura(self, grafico: str, items) -> str:
        return vc.texto_figura(f"{MODOS[self.modo]} · {grafico}", self.bloques_metadatos(items))

    def paneles_combinables(self) -> list[tuple[str, object]]:
        """Lo que se puede poner en una figura combinada: cada panel de cada gráfico de todas las muestras
        (con el aspecto, las anotaciones y el zoom de su ventana) y el gráfico de cada pestaña de indicador para
        cada muestra (con el aspecto y las anotaciones de la pestaña; el zoom, solo en la muestra que se ve en
        ella). (rótulo, función que dibuja en una Figure nueva y la devuelve)."""
        def pagina(g, vista_de, sec, titulo):
            for k, pnum in enumerate(self.paneles_en_orden()):
                series = [s._replace(panel=1) for s in self.series() if s.panel == pnum]
                nombres = ", ".join(s.nombre for s in series)

                def fig_panel(g=g, k=k, pnum=pnum, series=series):
                    e = g.estilo._replace(filas=1, columnas=1)
                    vista = vista_de()
                    anot = [a._replace(panel=1) for a in g.anotaciones if a.panel == pnum]
                    fig = Figure(figsize=self._tamano_pagina(vista, e, None, series))
                    ejes = self._dibujo_pagina(vista, fig, e, anot, None, series)
                    lim = g.vista_actual()
                    if k < len(lim) and lim[k] and ejes:
                        ejes[0].set_xlim(lim[k][0])
                        ejes[0].set_ylim(lim[k][1])
                    return fig
                fig_panel.items = [it for it in self.items if it.panel == pnum]  # para los metadatos
                yield f"{SECCIONES[sec]} · {titulo} · panel {pnum} ({nombres})", fig_panel

        def indicador(pi, it):
            def fig_ind():
                gr = pi.grafico
                fig = Figure(figsize=gr.tamano(gr.estilo, None))
                ejes = pi.dibujar_muestra(fig, *self.calcular(it), it, gr.estilo, gr.anotaciones, None)
                a_la_vista = pi.actual is not None and pi.actual[2].med is it.med
                for ax, lim in zip(ejes, gr.vista_actual() if a_la_vista else []):
                    if lim:
                        ax.set_xlim(lim[0])
                        ax.set_ylim(lim[1])
                return fig
            fig_ind.items = [it]
            return fig_ind

        opciones = []
        for clave, titulo, vista, sec, _ in PAGINAS:
            if clave in self.paginas:
                g = self.paginas[clave]
                opciones += list(pagina(g, g.vista, sec, titulo))
        # Dos muestras con la misma etiqueta se distinguen por su número en la lista
        etiquetas = [it.nombre for it in self.items]
        etiquetas = [f"{n}, muestra {i}" if etiquetas.count(n) > 1 else n for i, n in enumerate(etiquetas, 1)]
        for clave, pi in self.indicadores.items():
            sec = SECCION_INDICADOR.get(clave, "mh")
            titulo = next(t for k, t, *_ in INDICADORES if k == clave)
            opciones += [(f"{SECCIONES[sec]} · {titulo} ({nombre})", indicador(pi, it))
                         for nombre, it in zip(etiquetas, self.items)]
        return opciones

    def _tamano_pagina(self, vista, estilo, tabla, series=None):
        series = (self.series() if self.items else []) if series is None else series
        return vc.tamano_figura(series, estilo, tabla, vc.con_curva_arriba(vista, self.extras()))

    def _opciones_tabla(self) -> list[tuple[str, str]]:
        return [(k, n) for k, n, _ in vc.PARAMETROS if self.modo == "pastilla" or k not in vc.SOLO_PASTILLA]

    def _tabla_ciclos(self, claves) -> vc.TablaImagen | None:
        """Tabla de la imagen de «Ciclos»: una fila por muestra con los parámetros elegidos."""
        if not self.items:
            return None
        calc = [self.calcular(it) for it in self.items]
        return vc.tabla_imagen([it.nombre for it in self.items], [p for _, p in calc],
                               [c.unidad for c, _ in calc], [it.color for it in self.items], claves)

    def _llenar_tabla(self):
        t = self.tabla
        t.delete(*t.get_children())
        claves = t["columns"][1:]
        for i, it in enumerate(self.items):
            c, p = self.calcular(it)
            t.insert("", tk.END, iid=str(i), text=it.nombre, tags=(f"c{i}",),
                     values=(c.unidad,) + tuple(_fmt(p.get(k, math.nan)) for k in claves))
            t.tag_configure(f"c{i}", foreground=it.color)

    def paneles_en_orden(self) -> list[int]:
        """Números de panel en el orden de los ejes dibujados."""
        return sorted({it.panel for it in self.items}) or [1]

    # ---------------------------------------------------------- indicadores

    def _con_elegido(self) -> Item | None:
        i = self.elegido
        if i is None:
            messagebox.showinfo("Elegí una muestra", "Elegí una muestra de la lista.", parent=self)
            return None
        return self.items[i]

    def ver_como(self):
        it = self._con_elegido()
        if it is None:
            return
        c, p = self.calcular(it)
        self.app.como.abrir(mt.pasos_vsm(it.nombre, it.med, it.muestra, c, p, self.aj))

    def resultados(self):
        """[(nombre, unidad, parámetros, valor propio)] de todas las muestras."""
        return [(it.nombre, self.calcular(it)[0].unidad, self.calcular(it)[1], it.variable) for it in self.items]

    # --------------------------------------------------------- guardar análisis

    def guardar_muestras(self, carpeta: Path, usados: set[str]) -> None:
        """Una carpeta por muestra dentro de `carpeta`, con el nombre del archivo medido (sin extensión):
        parametros.csv (los de Ciclos y los de cada pestaña de indicador), las curvas calculadas
        (vc.tablas_muestra), metodologia.txt y metadatos.txt (vc.texto_metadatos). Separador «,» y punto decimal. Si dos muestras tienen
        el mismo nombre, la segunda lleva « (polvo)» o « (pastilla)», y después _2, _3…
        Se vuelven a escribir cada vez que se guarda el análisis."""
        for it in self.items:
            nombre = Path(it.med.ruta).stem
            if nombre in usados:
                nombre = f"{nombre} ({self.modo})"
            base, k = nombre, 2
            while nombre in usados:
                nombre, k = f"{base}_{k}", k + 1
            usados.add(nombre)
            destino = carpeta / nombre
            destino.mkdir(exist_ok=True)
            c, p = self.calcular(it)
            filas = [("Ciclos", vc.nombre_archivo(k), p.get(k, math.nan), vc.unidad_de(k, c.unidad))
                     for k, _, _ in vc.PARAMETROS]
            metodos = []
            for clave, titulo, _, solo_pastilla in INDICADORES:
                if solo_pastilla and self.modo != "pastilla":
                    continue
                try:
                    filas += [(titulo, mt.sin_formato(n), v, mt.sin_formato(un))
                              for n, v, un in valores_indicador(clave, c, p, self.aj, it.muestra)]
                    metodos.append(f"{titulo}\n{'=' * len(titulo)}\n\n"
                                   + mt.sin_formato(mt.metodo_pestana(clave, c, p, self.aj)))
                except (ValueError, RuntimeError):
                    pass
            escribir_csv(destino / "parametros.csv", ["pestaña", "parámetro", "valor", "unidad"],
                         [list(f) for f in zip(*filas)])
            tablas = vc.tablas_muestra(c, p, self.aj)
            for archivo in set(vc.TABLAS_OPTATIVAS) - set(tablas):  # de un guardado anterior
                (destino / f"{archivo}.csv").unlink(missing_ok=True)
            for archivo, (cab, cols) in tablas.items():
                escribir_csv(destino / f"{archivo}.csv", cab, cols)
            texto = mt.documento(f"¿Cómo se hizo? — {it.nombre}",
                                 mt.pasos_vsm(it.nombre, it.med, it.muestra, c, p, self.aj))
            mt.guardar("\n\n".join([texto] + metodos), destino / "metodologia.txt")
            mt.guardar(vc.texto_metadatos(it.med), destino / "metadatos.txt")

    def estado_guardable(self) -> dict:
        return {"modo": self.modo, "ajustes": self.aj._asdict(), "vista": self.vista, "seccion": self.seccion(),
                "extras": list(self.extras()),
                "graficos": {**{k: g.estado() for k, g in self.paginas.items()},
                             **{k: pi.grafico.estado() for k, pi in self.indicadores.items()}},
                "items": [{"archivo": Path(it.med.ruta).name, "ruta": it.med.ruta,
                           "muestra": it.muestra._asdict(), "nombre": it.nombre, "color": it.color,
                           "panel": it.panel, "variable": it.variable} for it in self.items]}

    def restaurar(self, d: dict, archivos: dict[str, bytes]):
        ajustes = dict(d["ajustes"])
        if "puntos_cruce" in ajustes:  # análisis guardados con el nombre anterior
            ajustes["puntos_interseccion"] = ajustes.pop("puntos_cruce")
        if ajustes.get("criterio_irr") not in vc.CRITERIOS_IRR:  # criterios que ya no están
            ajustes.pop("criterio_irr", None)
        if ajustes.get("ajuste_pico") not in vc.FUNCIONES_PICO:
            ajustes.pop("ajuste_pico", None)
        self.aj = vc.Ajustes(**{k: v for k, v in ajustes.items() if k in vc.Ajustes._fields})
        self._sincronizar_controles()
        graficos = d.get("graficos")
        if graficos is None:  # análisis guardados antes de que cada pestaña tuviera su propio gráfico
            graficos = {"ciclos": {k: d[k] for k in ("estilo", "anotaciones", "con_tabla", "claves_tabla")
                                   if k in d},
                        **{k: {"colores": col} for k, col in d.get("colores", {}).items()}}
        for k, g in self.paginas.items():
            # análisis anteriores: un solo gráfico («ciclos») para Ciclos y Derivadas
            g.restaurar(graficos.get(k, graficos.get("ciclos", {}) if k == "derivadas" else {}))
            g.claves_tabla = [c for c in g.claves_tabla if c in vc.NOMBRES]
        for k, pi in self.indicadores.items():
            pi.grafico.restaurar(graficos.get(k, {}))
        vista = d.get("vista", "ciclo")
        seccion = d.get("seccion", "derivada" if vista == "derivada" else "mh")
        if seccion in SOLO_PASTILLA_SECCION and self.modo != "pastilla":
            seccion = "mh"
        self.var_seccion.set(SECCIONES[seccion])
        for clave, var in self.vars_extras.items():
            var.set(clave in d.get("extras", []))
        self.items = []
        for k, e in enumerate(d["items"]):
            nombre_zip = f"datos/{k}_{e['archivo']}"
            med = guardado.leer_desde(archivos[nombre_zip], e["archivo"], vc.leer)._replace(ruta=e["ruta"])
            self.app.fuentes[e["ruta"]] = archivos[nombre_zip]
            mu = vc.Muestra(**{k: v for k, v in e["muestra"].items() if k in vc.Muestra._fields})
            self.items.append(Item(med, mu, e["nombre"], e["color"], e["panel"],
                                   e.get("variable")))
        self.cambiar_seccion()
        self.refrescar(elegir=0)


# --------------------------------------------------------------- ventanas


def valores_indicador(clave: str, c: vc.Curvas, p: dict, aj: vc.Ajustes, mu: vc.Muestra) -> list[tuple]:
    """Filas (parámetro, valor, unidad) de la pestaña de indicador `clave`. Con x_[…] y x^[…] para
    subíndices y superíndices (ver pantalla_como.escribir)."""
    u = c.unidad
    if clave == "mr_hci":
        cr = vc.intersecciones(c, aj.puntos_interseccion)
        filas = [("M_[r,desc]", cr.mr_desc.valor, u), ("M_[r,asc]", cr.mr_asc.valor, u),
                 ("M_[r]", p["mr"], u), ("Corrimiento en M", p["mr_corrimiento"], u),
                 ("H_[ci,desc]", cr.hc_desc.valor, "Oe"), ("H_[ci,asc]", cr.hc_asc.valor, "Oe"),
                 ("H_[ci]", p["hci"], "Oe"), ("Corrimiento en H", p["hc_corrimiento"], "Oe"),
                 ("M_[r] / M(H_[máx])", p["mr_mmax"], ""), ("(dM/dH)_[H_ci]", p["pendiente_hc"], f"{u}/Oe"),
                 ("S*", p["s_estrella"], ""), ("H(M = +M_[r]/2)", cr.mitad_mas.valor, "Oe"),
                 ("H(M = −M_[r]/2)", cr.mitad_menos.valor, "Oe"), ("ΔH_[3]", p["dh3"], "Oe"), ("SFD3", p["sfd3"], "")]
        varios = [n for n, k in zip(("M_[r,desc]", "M_[r,asc]", "H_[ci,desc]", "H_[ci,asc]"), cr[:4]) if k.veces > 1]
        if varios:
            filas.append(("Más de un cambio de signo", ", ".join(varios), ""))
        return filas
    if clave == "alto_campo":
        filas = [("H_[máx]", p["h_max"], "Oe"), ("M(H_[máx])", p["m_max"], u)]
        if c.chi_alto is not None:
            filas += [("χ de la recta restada", c.chi_alto, f"{u}/Oe"), ("M_[s] de la recta", c.ms_alto, u)]
        unidades = {"Ms": u, "a": "Oe", "b": "Oe^[2]", "chi": f"{u}/Oe"}
        simbolos = {"Ms": "M_[s] (magnetización de saturación)", "a": "a (coeficiente de inhomogeneidad)",
                    "b": "b (coeficiente de anisotropía)", "chi": "χ (susceptibilidad de alto campo)"}
        for modelo in ("A", "B"):
            nm = vc.MODELOS_LEY[modelo][0]
            try:
                r = vc.ley_aproximacion(c, aj.las_hmin, modelo)
            except (ValueError, RuntimeError) as e:
                filas.append((nm, f"no se pudo ajustar: {e}", ""))
                continue
            for k, v in r.valores.items():
                filas.append((f"{nm}: {simbolos[k]}", f"{_fmt(v)} ± {_fmt(r.errores[k], 2)}", unidades[k]))
            filas += [(f"{nm}: residuo rms", r.rms, u),
                      (f"{nm}: H_[A] uniaxial", r.ha_uniaxial, "Oe"),
                      (f"{nm}: H_[A] cúbica", r.ha_cubica, "Oe")]
        return filas
    if clave == "irr":
        ir = vc.irreversibilidad(c, aj, p["m_max"])
        m = abs(p["m_max"])
        zona = f"{vc.ZONA_APERTURA[0] * 100:g}–{vc.ZONA_APERTURA[1] * 100:g} % de H_[máx]"
        filas = [(f"Apertura cerca de +H_[máx] (ΔM medio, {zona})", 100 * ir.apertura[0] / m, "% de M(H_[máx])"),
                 (f"Apertura cerca de −H_[máx] (ΔM medio, {zona})", 100 * ir.apertura[1] / m, "% de M(H_[máx])")]
        if c.deriva is not None:
            filas.append(("Deriva restada (final − principio del ciclo)", c.deriva, u))
        if aj.criterio_irr == "alto":
            filas += [("Valor de campo alto de ΔM, lado +", ir.referencia[0], u),
                      ("Valor de campo alto de ΔM, lado −", ir.referencia[1], u),
                      (f"Tolerancia ({_fmt(aj.tol_irr_alto)} % de M(H_[máx]))", ir.tolerancia_alto, u)]
        else:
            filas += [(f"Tolerancia ({_fmt(aj.tol_irr_pendiente)} % del máximo de |dM/dH|)",
                       ir.tolerancia_pendiente, f"{u}/Oe")]
        hp, hn = ir.campos[aj.criterio_irr]
        filas += [("H_[irr]^[+]", hp, "Oe"), ("H_[irr]^[−]", hn, "Oe"), ("H_[irr]", p["h_irr"], "Oe")]
        valor = getattr(aj, vc.LIMITE_IRR[aj.criterio_irr])
        for factor, cuanto in ((0.5, "a la mitad"), (2.0, "al doble")):
            filas.append((f"H_[irr] con la tolerancia {cuanto} ({_fmt(valor * factor)} %)",
                          vc.h_irr_con_limite(c, aj, p["m_max"], factor), "Oe"))
        return filas
    if clave == "area":
        ua = vc.unidad_de("area", u)
        return [("Área total", p["area"], ua), ("1.^[er] cuadrante", p["area_q1"], ua),
                ("2.^[o] cuadrante", p["area_q2"], ua), ("3.^[er] cuadrante", p["area_q3"], ua),
                ("4.^[o] cuadrante", p["area_q4"], ua)]
    if clave == "chi":
        H = c.H[c.tramos.inicial]
        ultimo = H[min(aj.puntos_chi, len(H)) - 1] if len(H) else math.nan
        return [("Puntos del ajuste", aj.puntos_chi, ""), ("H_[0] (primer punto)", p["h0"], "Oe"),
                ("H del último punto usado", ultimo, "Oe"), ("χ_[i]", p["chi_i"], f"{u}/Oe"),
                ("M_[0] (primer punto)", p["m0"], u), ("M_[0] / M_[r]", p["m0_mr"], "")]
    if clave in ("dmdh", "dbdh"):
        mag = "B" if clave == "dbdh" else "M"
        if mag == "B" and c.B is None:
            return [("Faltan el diámetro y el espesor de la pastilla", "", "")]
        u = "G" if mag == "B" else u
        filas = []
        for cual in ("descendente", "ascendente"):
            d = vc.derivada(c, cual, aj, mag)
            r = {"descendente": "Desc.", "ascendente": "Asc."}[cual]
            filas += [(f"{r}: H del pico", d.pico, "Oe"), (f"{r}: altura del pico", d.altura, f"{u}/Oe")]
            if mag == "M":
                filas += [(f"{r}: ancho a media altura desde 0", d.fwhm, "Oe"),
                          (f"{r}: ancho desde 0 / H_[ci]", d.fwhm / p["hci"], "")]
            filas += [(f"{r}: base del pico", d.base, f"{u}/Oe"),
                      (f"{r}: ancho a media altura desde la base", d.fwhm_base, "Oe"),
                      (f"{r}: ancho desde la base / H_[ci]", d.fwhm_base / p["hci"], ""),
                      (f"{r}: cantidad de picos", len(d.picos), ""),
                      (f"{r}: H de los picos", ", ".join(_fmt(h) for h in d.picos), "Oe")]
        if aj.ajuste_pico in vc.FUNCIONES_PICO and aj.ajuste_pico != "ninguno":
            nombre = vc.FUNCIONES_PICO[aj.ajuste_pico]
            unidades = {"centro": "Oe", "ancho": "Oe", "altura": f"{u}/Oe", "fondo": f"{u}/Oe", "eta": "",
                        "mu": "", "sigma": ""}
            simbolos = {"centro": "centro H_[0]", "ancho": "ancho a media altura w", "altura": "altura A",
                        "fondo": "fondo c", "eta": "fracción lorentziana η", "mu": "μ (de ln|H|)",
                        "sigma": "σ (de ln|H|)"}
            for cual in ("descendente", "ascendente"):
                r = {"descendente": "Desc.", "ascendente": "Asc."}[cual]
                try:
                    a = vc.ajuste_pico(vc.derivada(c, cual, aj, mag), aj.ajuste_pico)
                except (ValueError, RuntimeError) as e:
                    filas.append((f"{r}: ajuste {nombre.lower()}", f"no se pudo ajustar: {e}", ""))
                    continue
                for k, v in a.valores.items():
                    filas.append((f"{r}: {nombre.lower()}, {simbolos[k]}", f"{_fmt(v)} ± {_fmt(a.errores[k], 2)}",
                                  unidades[k]))
                filas += [(f"{r}: {nombre.lower()}, ancho / H_[ci]", a.valores["ancho"] / p["hci"], ""),
                          (f"{r}: {nombre.lower()}, residuo rms", a.rms, f"{u}/Oe")]
        return filas
    if clave == "bh":
        pe = vc.producto_energia(c)
        filas = [("Dirección del campo", DIRECCIONES[mu.direccion], ""), ("N", p["N"], ""),
                 ("Volumen", c.volumen if c.volumen else math.nan, "cm³"), ("Densidad", p["densidad"], "g/cm³"),
                 ("H_[c] (B = 0)", p["hc_b"], "Oe"), ("(BH)_[máx]", p["bhmax"], "MGOe")]
        if pe:
            filas += [("H en el (BH)_[máx]", pe[2], "Oe"), ("B en el (BH)_[máx]", pe[3], "G")]
        return filas
    return []


class Grafico(ttk.Frame):
    """Gráfico de una pestaña de la sección. Todas las pestañas usan esta misma pieza, con la misma barra y
    la misma lógica: «Aspecto…», «Anotaciones…» y «Guardar gráfico…» editan solo este gráfico; se ve a
    tamaño real (el de la imagen guardada) con la escala elegida; rueda, arrastre y doble clic para el
    zoom; herramientas de anotación con el mouse.

    El dueño (la pestaña) da las funciones:
      dibujo(fig, estilo, anotaciones, tabla) -> ejes     tamano(estilo, tabla) -> (ancho, alto) en pulgadas
      vista() -> clave de las anotaciones                  paneles() -> número de panel de cada eje
      opciones_tabla() -> [(clave, nombre)]                tabla(claves) -> TablaImagen o None
      nombre_archivo() -> nombre sugerido para la imagen
    """

    def __init__(self, padre, pestana: "Pestana", nombre: str, tipo: str, claves_tabla: list[str]):
        super().__init__(padre)
        self.pestana, self.nombre, self.tipo = pestana, nombre, tipo  # tipo: "ciclos" o "indicador"
        self.estilo = vc.Estilo()
        self.anotaciones: list[vc.Anotacion] = []
        self.colores: dict[str, str] = {}  # nombre del elemento → color (indicadores)
        self.con_tabla = False  # última elección al guardar: tabla de parámetros debajo del gráfico
        self.claves_tabla = list(claves_tabla)
        self.ejes: list = []
        self.completos: list = []  # límites completos de cada eje (para el doble clic y el zoom)
        self.arrastre = None
        self.herramienta: str | None = None  # tipo de anotación que se está agregando
        self.trazando = None  # (ejes, x0, y0, línea de vista previa) mientras se arrastra
        self.ventana_aspecto = None
        self.ventana_anotaciones = None
        self.pendiente = False  # hay que dibujar cuando aparezca
        self._programado = None  # dibujo pedido y todavía no hecho (`dibujar`)
        self.dibujo = self.tamano = self.vista = self.paneles = self.visible = None
        self.opciones_tabla = self.tabla = self.nombre_archivo = None

        barra = ttk.Frame(self, padding=(6, 4, 6, 2))
        barra.pack(side=tk.TOP, fill=tk.X)
        for texto, orden, ayuda in (
                ("Aspecto…", self.aspecto, "Letras, marcas, marco, colores, relación alto/ancho y tamaño de la "
                                            "imagen guardada de este gráfico."),
                ("Anotaciones…", self.ver_anotaciones, "Texto, flechas, rectángulos, elipses y líneas sobre "
                                                         "este gráfico."),
                ("Guardar gráfico…", self.guardar, "PNG de este gráfico con lo que se ve (si hay zoom, esa "
                                                    "zona), con tabla de parámetros optativa.")):
            b = ttk.Button(barra, text=texto, command=orden)
            b.pack(side=tk.LEFT, padx=(0, 4))
            Ayuda(b, ayuda)
        self.extra_arriba = ttk.Frame(barra)  # controles propios de la pestaña, a la derecha
        self.extra_arriba.pack(side=tk.RIGHT)
        ttk.Label(self, foreground="#555", padding=(6, 1), text=(
            "Rueda: zoom   ·   Ctrl + rueda: solo vertical   ·   Mayús + rueda: solo horizontal   ·   "
            "Arrastrar: mover   ·   Doble clic: vista completa de ese panel")).pack(side=tk.BOTTOM, fill=tk.X)
        abajo = ttk.Frame(self, padding=(6, 1))
        abajo.pack(side=tk.BOTTOM, fill=tk.X)
        ttk.Label(abajo, text="Escala de visualización").pack(side=tk.LEFT)
        self.var_escala = tk.StringVar(value=ESCALAS[0])
        cb = ttk.Combobox(abajo, textvariable=self.var_escala, values=ESCALAS, state="readonly", width=20)
        cb.pack(side=tk.LEFT, padx=4)
        cb.bind("<<ComboboxSelected>>", lambda e: self.dibujar())
        self.texto_tamano = ttk.Label(abajo, foreground="#555")
        self.texto_tamano.pack(side=tk.LEFT, padx=8)
        self.extra_abajo = ttk.Frame(abajo)  # controles propios de la pestaña
        self.extra_abajo.pack(side=tk.RIGHT)
        marco = ttk.Frame(self)
        marco.pack(fill=tk.BOTH, expand=True)
        self.fondo = tk.Canvas(marco, bg="#b9b9b9", highlightthickness=0)
        bx = ttk.Scrollbar(marco, orient=tk.HORIZONTAL, command=self.fondo.xview)
        by = ttk.Scrollbar(marco, orient=tk.VERTICAL, command=self.fondo.yview)
        self.fondo.configure(xscrollcommand=bx.set, yscrollcommand=by.set)
        self.fondo.grid(row=0, column=0, sticky=tk.NSEW)
        by.grid(row=0, column=1, sticky=tk.NS)
        bx.grid(row=1, column=0, sticky=tk.EW)
        marco.rowconfigure(0, weight=1)
        marco.columnconfigure(0, weight=1)
        self.canvas = FigureCanvasTkAgg(Figure(facecolor="white"), master=self.fondo)
        self.ventana_fig = self.fondo.create_window(0, 0, window=self.canvas.get_tk_widget(), anchor=tk.NW)
        self._tamano_fondo, self._redibujo = None, None
        self.fondo.bind("<Configure>", self._cambio_tamano)
        self.winfo_toplevel().bind("<Escape>", self._cancelar_anotacion, add="+")
        for evento, orden in (("button_press_event", self.apretar), ("motion_notify_event", self.arrastrar),
                              ("button_release_event", self.soltar), ("scroll_event", self.rueda)):
            self.canvas.mpl_connect(evento, orden)

    # ----------------------------------------------------------- dibujo

    def vista_actual(self):
        """Límites de cada panel si el usuario hizo zoom (None en los que no)."""
        if len(self.ejes) != len(self.completos):
            return []
        return [None if (ax.get_xlim(), ax.get_ylim()) == c else (ax.get_xlim(), ax.get_ylim())
                for ax, c in zip(self.ejes, self.completos)]

    def _cambio_tamano(self, ev):
        """Redibuja una sola vez cuando el espacio del gráfico deja de cambiar (200 ms), y solo si cambió."""
        if (ev.width, ev.height) == self._tamano_fondo:
            return
        self._tamano_fondo = (ev.width, ev.height)
        if self._redibujo is not None:
            self.after_cancel(self._redibujo)
        self._redibujo = self.after(200, self._redibujar_por_tamano)

    def _redibujar_por_tamano(self):
        self._redibujo = None
        self.dibujar()

    def ajustar_tamano(self) -> bool:
        """Pone la figura con el tamaño de la imagen guardada (cm del aspecto) y la escala de pantalla
        elegida; si no entra, se recorre con los deslizadores. Al guardar solo cambia la resolución.
        Devuelve False si todavía no hay espacio (ventana sin dibujar): se dibuja al aparecer."""
        fig = self.canvas.figure
        ancho, alto = self.tamano(self.estilo, None)
        libre_x, libre_y = self.fondo.winfo_width(), self.fondo.winfo_height()
        if libre_x < 100 or libre_y < 100:
            return False
        real = self.winfo_fpixels("1i")  # píxeles de esta pantalla en una pulgada
        escala = self.var_escala.get()
        if escala == ESCALAS[2]:
            ppp = real
        elif escala == ESCALAS[1]:
            ppp = min((libre_x - 8) / ancho, (libre_y - 8) / alto)
        else:  # ajustar al ancho
            ppp = (libre_x - 8) / ancho
        ppp = max(ppp, 10)
        w, h = round(ancho * ppp), round(alto * ppp)
        fig.set_dpi(ppp)
        fig.set_size_inches(ancho, alto, forward=False)
        self.canvas.get_tk_widget().configure(width=w, height=h)
        self.fondo.coords(self.ventana_fig, max((libre_x - w) // 2, 0), max((libre_y - h) // 2, 0))
        self.fondo.configure(scrollregion=(0, 0, max(w, libre_x), max(h, libre_y)))
        self.texto_tamano.configure(text=(
            f"Escala: {ppp / real * 100:.0f} %   ·   Imagen guardada: {_fmt(ancho * 2.54)} × "
            f"{_fmt(alto * 2.54)} cm, {self.estilo.ppp} ppp"))
        return True

    def dibujar(self, reiniciar: bool = False):
        """Pide dibujar de nuevo. Mantiene el zoom de cada panel salvo con `reiniciar` (otra muestra en
        un indicador, otro rango de los ejes). Los pedidos seguidos (un cambio suele pedir varios: lista, tabla, pestaña) se juntan en
        uno solo, que se hace cuando la ventana termina lo que estaba haciendo."""
        if reiniciar:
            self.completos = []
        if self._programado is None:
            self._programado = self.after_idle(self._dibujar_ahora)

    def _dibujar_ahora(self):
        """Dibuja. Si el gráfico no está a la vista, se dibuja cuando aparece."""
        self._programado = None
        if not self.visible():
            self.pendiente = True
            return
        self.pendiente = False
        if self.dibujo is None or not self.ajustar_tamano():
            return
        fig = self.canvas.figure
        antes = self.vista_actual()
        try:
            self.ejes = self.dibujo(fig, self.estilo, self.anotaciones, None)
        except ValueError as e:  # p. ej. una fórmula mal escrita en un título
            self.pestana.app.estado(f"No se pudo dibujar: {e}", True)
            return
        self.completos = [(ax.get_xlim(), ax.get_ylim()) for ax in self.ejes]
        if len(antes) == len(self.ejes):
            for ax, lim in zip(self.ejes, antes):
                if lim:
                    ax.set_xlim(lim[0])
                    ax.set_ylim(lim[1])
        self.canvas.draw_idle()

    def dibujar_si_falta(self):
        if self.pendiente:
            self.dibujar()

    # ------------------------------------------------------------- mouse

    def rueda(self, ev):
        ax = ev.inaxes
        if ax is None or ax not in self.ejes:
            return
        factor = FACTOR_ZOOM if ev.button == "up" else 1 / FACTOR_ZOOM
        estado = ev.guiEvent.state if ev.guiEvent is not None else 0
        if not estado & 0x1:  # sin Mayús: también vertical
            ax.set_ylim(limites_zoom(ax.get_ylim(), ev.ydata, factor, ax.yaxis))
        if not estado & 0x4:  # sin Ctrl: también horizontal
            ax.set_xlim(limites_zoom(ax.get_xlim(), ev.xdata, factor, ax.xaxis))
        self.canvas.draw_idle()

    def elegir_herramienta(self, tipo: str | None):
        """Empieza a agregar una anotación del tipo dado (None: cancelar)."""
        self.herramienta = tipo
        self.canvas.get_tk_widget().configure(cursor="crosshair" if tipo else "")
        if tipo:
            self.pestana.app.estado(f"{tipo.capitalize()}: {INDICACION_ANOTACION[tipo]} Esc: cancelar.")
        else:
            self.pestana.app.estado("")

    def _cancelar_anotacion(self, _ev=None):
        if self.trazando:
            self.trazando[3].remove()
            self.trazando = None
            self.canvas.draw_idle()
        if self.herramienta:
            self.elegir_herramienta(None)

    def _agregar_anotacion(self, a: vc.Anotacion):
        error = texto_valido(a.texto)
        if error:
            messagebox.showerror("Anotaciones", f"No se puede dibujar el texto: {error}", parent=self)
            self.elegir_herramienta(None)
            return
        self.anotaciones.append(a)
        self.elegir_herramienta(None)
        self.dibujar()
        if self.ventana_anotaciones is not None:
            self.ventana_anotaciones.llenar(seleccionar=len(self.anotaciones) - 1)

    def apretar(self, ev):
        ax = ev.inaxes
        if ax is None or ax not in self.ejes or ev.button != 1:
            return
        if self.herramienta:
            panel = self.paneles()[self.ejes.index(ax)]
            if self.herramienta == "texto":
                texto = simpledialog.askstring("Texto", "Texto de la anotación:", parent=self)
                if texto:
                    self._agregar_anotacion(vc.Anotacion("texto", self.vista(), panel, ev.xdata, ev.ydata,
                                                         texto=texto))
                else:
                    self.elegir_herramienta(None)
                return
            previa = Line2D([ev.xdata], [ev.ydata], color="#555", lw=1, ls="--")
            ax.add_artist(previa)
            self.trazando = (ax, ev.xdata, ev.ydata, previa)
            return
        if ev.dblclick:
            k = self.ejes.index(ax)
            if k < len(self.completos):
                ax.set_xlim(self.completos[k][0])
                ax.set_ylim(self.completos[k][1])
            self.canvas.draw_idle()
            self.arrastre = None
        else:
            self.arrastre = (ax, ev.x, ev.y, ax.get_xlim(), ax.get_ylim())

    def arrastrar(self, ev):
        if self.trazando and ev.x is not None:
            ax, x0, y0, previa = self.trazando
            x1, y1 = ax.transData.inverted().transform((ev.x, ev.y))
            if self.herramienta in ("rectángulo", "elipse"):
                previa.set_data([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0])
            else:
                previa.set_data([x0, x1], [y0, y1])
            self.canvas.draw_idle()
            return
        if self.arrastre is None or ev.x is None:
            return
        ax, x0, y0, xl, yl = self.arrastre
        caja = ax.bbox
        ax.set_xlim(limites_movidos(xl, (ev.x - x0) / caja.width, ax.xaxis))
        ax.set_ylim(limites_movidos(yl, (ev.y - y0) / caja.height, ax.yaxis))
        self.canvas.draw_idle()

    def soltar(self, ev):
        self.arrastre = None
        if not self.trazando or ev.x is None:
            return
        ax, x0, y0, previa = self.trazando
        self.trazando = None
        previa.remove()
        x1, y1 = ax.transData.inverted().transform((ev.x, ev.y))
        panel = self.paneles()[self.ejes.index(ax)]
        texto = ""
        if self.herramienta == "flecha":
            texto = simpledialog.askstring("Flecha", "Texto de la flecha (puede quedar vacío):", parent=self)
            if texto is None:
                self._cancelar_anotacion()
                return
        self._agregar_anotacion(vc.Anotacion(self.herramienta, self.vista(), panel, x0, y0, float(x1),
                                             float(y1), texto=texto))

    # ---------------------------------------------------- botones de la barra

    def ver_anotaciones(self):
        if self.ventana_anotaciones is None:
            self.ventana_anotaciones = VentanaAnotaciones(self)
        self.ventana_anotaciones.lift()

    def aspecto(self):
        if self.ventana_aspecto is None:
            self.ventana_aspecto = VentanaAspecto(self)
        self.ventana_aspecto.lift()

    def guardar_en(self, ruta, tabla=None, con_pdf=False) -> Path:
        """Guarda este gráfico como imagen: tamaño y resolución del aspecto, con el zoom que tenga. El .png lleva
        adentro los metadatos de la figura (`metadatos`). `con_pdf`: guarda también la misma figura en un .pdf
        vectorial (para LaTeX), con el mismo nombre y tamaño."""
        fig = Figure(figsize=self.tamano(self.estilo, tabla))
        ejes = self.dibujo(fig, self.estilo, self.anotaciones, tabla)
        for ax, lim in zip(ejes, self.vista_actual()):
            if lim:
                ax.set_xlim(lim[0])
                ax.set_ylim(lim[1])
        meta = {vc.CAMPO_PNG: self.metadatos()} if str(ruta).lower().endswith(".png") else None
        fig.savefig(ruta, dpi=self.estilo.ppp, facecolor="white", metadata=meta)
        if con_pdf:
            fig.savefig(Path(ruta).with_suffix(".pdf"), facecolor="white")
        return Path(ruta)

    def tabla_elegida(self):
        """Tabla de la imagen según la última elección (None: sin tabla)."""
        return self.tabla(self.claves_tabla) if self.con_tabla and self.claves_tabla else None

    def guardar(self):
        if not self.pestana.items or not self.ejes:
            return
        if self.opciones_tabla() and not VentanaGuardarGrafico(self).aceptado:  # sin tabla posible, directo
            return
        ruta = guardado.pedir_archivo(self, self.pestana.items[0].med.ruta, self.nombre_archivo(), ".png",
                                      "Guardar gráfico")
        if ruta:
            pdf = Path(ruta).with_suffix(".pdf")
            con_pdf = not pdf.exists() or messagebox.askyesno(
                "Guardar gráfico", f"Ya existe {pdf.name}. ¿Reemplazarlo?", parent=self)
            try:
                self.guardar_en(ruta, self.tabla_elegida(), con_pdf)
            except OSError as e:  # por ejemplo, el .pdf abierto en otro programa
                messagebox.showerror("Guardar gráfico", str(e), parent=self)
                return
            self.pestana.app.estado(f"Gráfico guardado: {ruta}" + (f" y {pdf.name}" if con_pdf else ""))

    # ------------------------------------------------------- guardar análisis

    def estado(self) -> dict:
        return {"estilo": self.estilo._asdict(), "anotaciones": [a._asdict() for a in self.anotaciones],
                "colores": self.colores, "con_tabla": self.con_tabla, "claves_tabla": self.claves_tabla}

    def restaurar(self, d: dict):
        self.estilo = vc.Estilo(**{k: v for k, v in d.get("estilo", {}).items() if k in vc.Estilo._fields})
        self.anotaciones = [vc.Anotacion(**{k: v for k, v in a.items() if k in vc.Anotacion._fields})
                            for a in d.get("anotaciones", [])]
        # análisis anteriores: la vista "aplicado" es hoy "ciclo"
        self.anotaciones = [a._replace(vista="ciclo") if a.vista == "aplicado" else a for a in self.anotaciones]
        self.colores = dict(d.get("colores", {}))
        if "tangente en −Hci" in self.colores:  # nombre de versiones anteriores
            self.colores["Tangente (S*)"] = self.colores.pop("tangente en −Hci")
        # análisis anteriores: el color de estas curvas estaba en «Colores»; hoy, con el resto de su estilo
        for nombre, campo, inicial in (("dM/dH cruda", "dat_color", "#999999"),
                                       ("dM/dH suavizada", "sua_color", "#1f77b4")):
            color = self.colores.pop(nombre, inicial)
            if color.lower() != inicial:
                self.estilo = self.estilo._replace(**{campo: color})
        self.con_tabla = d.get("con_tabla", False)
        self.claves_tabla = list(d.get("claves_tabla", self.claves_tabla))
        self.completos = []


class Desplazable(ttk.Frame):
    """Marco con barra vertical: si lo que tiene adentro (`interior`) no entra, se desplaza (también
    con la rueda del mouse sobre él)."""

    def __init__(self, padre):
        super().__init__(padre)
        self.pack(fill=tk.BOTH, expand=True)
        self.lienzo = tk.Canvas(self, highlightthickness=0, borderwidth=0)
        barra = ttk.Scrollbar(self, orient=tk.VERTICAL, command=self.lienzo.yview)
        self.lienzo.configure(yscrollcommand=barra.set)
        barra.pack(side=tk.RIGHT, fill=tk.Y)
        self.lienzo.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.interior = ttk.Frame(self.lienzo)
        self._ventana = self.lienzo.create_window(0, 0, window=self.interior, anchor=tk.NW)
        self.interior.bind("<Configure>", lambda e: self.lienzo.configure(
            scrollregion=self.lienzo.bbox(tk.ALL), height=min(self.interior.winfo_reqheight(), 10_000)))
        self.lienzo.bind("<Configure>", lambda e: self.lienzo.itemconfigure(self._ventana, width=e.width))
        self.bind_all("<MouseWheel>", self._rueda, add="+")

    def _rueda(self, ev):
        w = ev.widget
        while w is not None and w is not self:
            w = getattr(w, "master", None)
        if w is self and self.interior.winfo_reqheight() > self.lienzo.winfo_height():
            self.lienzo.yview_scroll(-1 if ev.delta > 0 else 1, "units")


class PestanaIndicador(ttk.Frame):
    """Pestaña de un indicador de la sección: gráfico de la muestra elegida (con zoom), ajustes del
    cálculo (se aplican al cambiarlos), resultados y método."""

    def __init__(self, nb: ttk.Notebook, pestana: Pestana, clave: str, titulo: str, campos: tuple):
        super().__init__(nb)
        self.pestana, self.clave = pestana, clave
        self.actual = None  # (curvas, parámetros, muestra) de la muestra dibujada
        # Divisores que se arrastran con el mouse: gráfico | columna derecha; resultados | método.
        division = ttk.PanedWindow(self, orient=tk.HORIZONTAL)
        division.pack(fill=tk.BOTH, expand=True)
        izq = ttk.Frame(division)
        der = ttk.Frame(division, padding=(8, 6))
        division.add(izq, weight=1)
        division.add(der, weight=0)
        self._division, self._der = division, der
        self.rotulo = ttk.Label(der, font=("Segoe UI", 10, "bold"), wraplength=380)
        self.rotulo.pack(anchor=tk.W, pady=(0, 4))
        self.vars: dict[str, tuple] = {}
        # Columna con divisores que se arrastran: cálculo | resultados | método.
        columna = self._columna = ttk.PanedWindow(der, orient=tk.VERTICAL)
        columna.pack(fill=tk.BOTH, expand=True)
        self._calculo = None
        if campos:
            marco = ttk.LabelFrame(columna, text="Cálculo (todas las muestras de la pestaña)", padding=(6, 2))
            columna.add(marco, weight=0)
            g = self._calculo = Desplazable(marco)
            self._fila = 0
            self._armar_campos(g.interior, campos, 0)
        g = ttk.LabelFrame(columna, text="Resultados", padding=4)
        columna.add(g, weight=1)
        # Texto con columnas (y no una tabla de Tk) para poder escribir subíndices y superíndices.
        self.tabla = tk.Text(g, wrap=tk.NONE, height=9, width=50, font=("Segoe UI", 10), relief=tk.FLAT,
                             padx=4, pady=4, tabs=(175, 265), cursor="arrow")
        mt.preparar_indices(self.tabla)
        self.tabla.tag_configure("titulo", font=("Segoe UI", 10, "bold"), underline=True)
        barra_t = ttk.Scrollbar(g, command=self.tabla.yview)
        self.tabla.configure(yscrollcommand=barra_t.set)
        barra_t.pack(side=tk.RIGHT, fill=tk.Y)
        self.tabla.pack(fill=tk.BOTH, expand=True)
        g = ttk.LabelFrame(columna, text="Método", padding=4)
        columna.add(g, weight=1)
        self.texto = tk.Text(g, wrap=tk.WORD, height=6, width=50, font=("Segoe UI", 10), relief=tk.FLAT,
                             padx=4, pady=4)
        mt.preparar_indices(self.texto)
        barra = ttk.Scrollbar(g, command=self.texto.yview)
        self.texto.configure(yscrollcommand=barra.set)
        barra.pack(side=tk.RIGHT, fill=tk.Y)
        self.texto.pack(fill=tk.BOTH, expand=True)
        g = self.grafico = Grafico(izq, pestana, titulo, "indicador", [])
        g.pack(fill=tk.BOTH, expand=True)
        g.dibujo, g.tamano, g.visible = self._dibujo, (lambda e, tb: vc.tamano_indicador(e, tb)), self._visible
        g.vista, g.paneles = (lambda: self.clave), (lambda: list(range(1, len(g.ejes) + 1)))
        g.opciones_tabla, g.tabla = self._opciones_tabla, self._tabla
        g.nombre_archivo = lambda: f"{self.pestana.modo}_{self.clave}_{self.actual[2].nombre}"
        g.metadatos = lambda: pestana.metadatos_figura(
            f"{SECCIONES[SECCION_INDICADOR.get(clave, 'mh')]} · {titulo}", [self.actual[2]])
        self.muestra = None  # id de la medición dibujada
        self._divisores_puestos = False
        division.bind("<Configure>", self._poner_divisores, add="+")

    def _armar_campos(self, g, campos, sangria: int):
        """Ajustes del cálculo: casillas, números y botones de opción con los ajustes de cada opción debajo."""
        for campo, rotulo, ayuda, spec in campos:
            i = self._fila
            self._fila += 1
            if spec is bool:
                var = tk.BooleanVar()
                w = ttk.Checkbutton(g, text=rotulo, variable=var, command=self.aplicar)
                w.grid(row=i, column=0, columnspan=2, sticky=tk.W, pady=1, padx=(sangria, 0))
            elif isinstance(spec, dict):
                var = tk.StringVar()
                ttk.Label(g, text=rotulo).grid(row=i, column=0, columnspan=2, sticky=tk.W, padx=(sangria, 0))
                for valor, (texto, ayuda_op, sub) in spec.items():
                    r = ttk.Radiobutton(g, text=texto, value=valor, variable=var, command=self.aplicar)
                    r.grid(row=self._fila, column=0, columnspan=2, sticky=tk.W, padx=(sangria + 10, 0), pady=(3, 0))
                    self._fila += 1
                    if ayuda_op:
                        Ayuda(r, ayuda_op)
                    self._armar_campos(g, sub, sangria + 32)
                self.vars[campo] = (var, spec)
                continue
            else:
                var = tk.StringVar()
                w = ttk.Label(g, text=rotulo)
                w.grid(row=i, column=0, sticky=tk.W, padx=(sangria, 8), pady=1)
                e = ttk.Spinbox(g, textvariable=var, from_=spec[0], to=spec[1], increment=spec[2], width=8,
                                command=self.aplicar)
                e.grid(row=i, column=1, sticky=tk.E)
                e.bind("<Return>", lambda ev: self.aplicar())
                e.bind("<FocusOut>", lambda ev: self.aplicar())
            if ayuda:
                Ayuda(w, ayuda)
            self.vars[campo] = (var, spec)

    def _poner_divisores(self, ev=None):
        """Posición inicial de los divisores (después el usuario los mueve con el mouse)."""
        if self._divisores_puestos or self._division.winfo_width() < 200:
            return
        self._divisores_puestos = True
        self.update_idletasks()
        self._division.sashpos(0, self._division.winfo_width() - self._der.winfo_reqwidth())
        alto = self._columna.winfo_height()
        if self._calculo is None:
            self._columna.sashpos(0, alto // 2)
            return
        # Cálculo con su alto natural, hasta el 45 % de la columna (si no entra, se desplaza).
        arriba = min(self._calculo.interior.winfo_reqheight() + 30, int(0.45 * alto))
        self._columna.sashpos(0, arriba)
        self._columna.sashpos(1, arriba + (alto - arriba) // 2)

    def aplicar(self):
        cambios = {}
        for campo, (var, spec) in self.vars.items():
            if spec is bool:
                cambios[campo] = bool(var.get())
                continue
            if isinstance(spec, dict):
                cambios[campo] = var.get()
                continue
            v = _num(var.get())
            if v is None or not spec[0] <= v <= spec[1]:
                messagebox.showerror("Cálculo", f"Valor no válido: {var.get()!r}", parent=self)
                return
            cambios[campo] = int(v) if isinstance(getattr(self.pestana.aj, campo), int) else v
        self.pestana.cambiar_ajuste(**cambios)

    def refrescar(self):
        pe = self.pestana
        for campo, (var, spec) in self.vars.items():
            v = getattr(pe.aj, campo)
            var.set(v if spec is bool or isinstance(spec, dict) else f"{v:g}")
        i = pe.elegido if pe.elegido is not None else (0 if pe.items else None)
        self.tabla.configure(state=tk.NORMAL)
        self.tabla.delete("1.0", tk.END)
        self.texto.configure(state=tk.NORMAL)
        self.texto.delete("1.0", tk.END)
        if i is None:
            self.rotulo.configure(text="Sin muestras.")
            self.actual = None
            self.grafico.dibujar(reiniciar=True)
            self.texto.configure(state=tk.DISABLED)
            return
        it = pe.items[i]
        c, p = pe.calcular(it)
        self.rotulo.configure(text=f"Muestra: {it.nombre}")
        misma = self.muestra == id(it.med)
        self.actual = (c, p, it)
        self.muestra = id(it.med)
        self.grafico.dibujar(reiniciar=not misma)  # misma muestra: mantiene el zoom
        self.tabla.insert(tk.END, "Parámetro\tValor\tUnidad\n", "titulo")
        for nombre, valor, unidad in valores_indicador(self.clave, c, p, pe.aj, it.muestra):
            mt.escribir(self.tabla, f"{nombre}\t{_fmt(valor)}\t{unidad}\n")
        self.tabla.configure(state=tk.DISABLED)
        mt.escribir(self.texto, mt.metodo_pestana(self.clave, c, p, pe.aj))
        self.texto.configure(state=tk.DISABLED)

    def _visible(self) -> bool:
        return self.pestana.nb_sec.select() == str(self)

    def _dibujo(self, fig, estilo, anotaciones, tabla):
        if self.actual is None:
            fig.clear()
            return []
        return self.dibujar_muestra(fig, *self.actual, estilo, anotaciones, tabla)

    def dibujar_muestra(self, fig, c, p, it, estilo, anotaciones, tabla):
        """El gráfico de esta pestaña para una muestra (sus curvas, sus parámetros y la muestra)."""
        aj = self.pestana.aj
        return vc.dibujar_indicador(fig, lambda f: DIBUJOS_INDICADOR[self.clave](f, c, p, aj), estilo,
                                    self.grafico.colores, anotaciones, self.clave, tabla, it.nombre)

    def _filas(self) -> list[tuple]:
        if self.actual is None:
            return []
        c, p, it = self.actual
        return valores_indicador(self.clave, c, p, self.pestana.aj, it.muestra)

    def _opciones_tabla(self) -> list[tuple[str, str]]:
        """Los resultados de esta pestaña (el nombre sirve de clave)."""
        return [(nombre, nombre) for nombre, _, _ in self._filas()]

    def _tabla(self, claves) -> vc.TablaImagen | None:
        """Tabla de la imagen: los resultados elegidos de esta pestaña para la muestra dibujada."""
        filas = {nombre: (valor, unidad) for nombre, valor, unidad in self._filas()}
        claves = [k for k in claves if k in filas]
        if not claves:
            return None
        encabezados = ["Muestra"] + [vc.a_mathtext(k) + (f" ({vc.a_mathtext(filas[k][1])})" if filas[k][1] else "")
                                     for k in claves]
        it = self.actual[2]
        return vc.TablaImagen(encabezados, [[it.nombre] + [vc.numero(filas[k][0]) for k in claves]], [it.color])


# (campo de vc.Estilo, rótulo, tipo): None = casilla; str = texto; "color" = selector de color;
# "numero" = número libre (vacío: automático); tupla de textos = lista; (mín, máx, paso) = número; (mín, máx, paso, True) = número optativo
# (vacío: automático).


def _seccion_rama(titulo: str, p: str):
    return (titulo, ((f"{p}_propio", "Usar estilo propio", None),
                     (f"{p}_color", "Color", "color"),
                     (f"{p}_linea", "Tipo de línea", tuple(vc.TIPOS_LINEA)),
                     (f"{p}_ancho", "Grosor de línea (pt)", (0.1, 10, 0.2)),
                     (f"{p}_simbolo", "Símbolo", tuple(vc.SIMBOLOS)),
                     (f"{p}_tam", "Tamaño de símbolo (pt)", (0.5, 20, 0.5))))


ASPECTO = (
    ("Trazo", (("tipo_linea", "Tipo de línea", tuple(vc.TIPOS_LINEA)),
               ("ancho_linea", "Grosor de línea (pt)", (0.1, 10, 0.2)),
               ("simbolo", "Símbolo", tuple(vc.SIMBOLOS)), ("tam_simbolo", "Tamaño de símbolo (pt)", (0.5, 20, 0.5)),
               ("hueco", "Símbolo sin relleno", None),
               ("ver_inicial", "Mostrar la curva inicial (desde H = 0)", None))),
    ("Ejes", (("fuente", "Tamaño de letra (pt)", (5, 40, 1)),
              ("titulo_x", "Título del eje horizontal", str),
              ("titulo_y", "Título del eje vertical", str),
              ("paso_x", "Intervalo entre marcas, eje horizontal", (0, 1e9, 500, True)),
              ("paso_y", "Intervalo entre marcas, eje vertical", (0, 1e9, 5, True)),
              ("largo_tick", "Longitud de las marcas (pt)", (0, 20, 0.5)),
              ("ancho_borde", "Grosor del marco (pt)", (0.2, 5, 0.2)),
              ("ver_leyenda", "Mostrar leyenda", None),
              ("ver_ejes_cero", "Mostrar las rectas H = 0 y M = 0", None))),
    ("Paneles", (("filas", "Filas", (1, 8, 1)), ("columnas", "Columnas", (1, 8, 1)),
                 ("comun_x", "Eje horizontal común en cada columna", None),
                 ("comun_y", "Eje vertical común en cada fila", None),
                 ("aspecto", "Relación alto/ancho del panel", (0, 4, 0.05, True)))),
    ("Imagen guardada", (("ancho_cm", "Ancho de cada panel (cm)", (3, 60, 0.5)),
                         ("alto_cm", "Alto de cada panel (cm)", (3, 60, 0.5)),
                         ("ppp", "Resolución (ppp)", (72, 1200, 50)))),
    _seccion_rama("Curva inicial", "ini"),
    _seccion_rama("Rama descendente", "desc"),
    _seccion_rama("Rama ascendente", "asc"),
    ("Rango de los ejes", (("x_min", "Eje horizontal: mínimo", "numero"), ("x_max", "Eje horizontal: máximo", "numero"),
                           ("y_min", "Eje vertical: mínimo", "numero"), ("y_max", "Eje vertical: máximo", "numero"))),
)
RANGO = ("x_min", "x_max", "y_min", "y_max")


def _seccion_derivada(titulo: str, p: str):
    return (titulo, ((f"{p}_ver", "Mostrar", None),
                     (f"{p}_color", "Color", "color"),
                     (f"{p}_linea", "Tipo de línea", tuple(vc.TIPOS_LINEA)),
                     (f"{p}_ancho", "Grosor de línea (pt)", (0.1, 10, 0.2)),
                     (f"{p}_simbolo", "Símbolo", tuple(vc.SIMBOLOS)),
                     (f"{p}_tam", "Tamaño de símbolo (pt)", (0.5, 20, 0.5))))


# Derivadas y pestaña dM/dH: estilo de la dM/dH de los datos y de la suavizada.
ASPECTO_DERIVADA = (_seccion_derivada("dM/dH de los datos", "dat"),
                    _seccion_derivada("dM/dH suavizada", "sua"))
COLUMNAS_ASPECTO = ((0, 1), (7, 2, 3), (4, 5, 6))  # qué secciones van en cada columna de la ventana
OPTATIVOS = {campo for _, campos in ASPECTO for campo, _, op in campos if isinstance(op, tuple) and op[-1] is True}


# En las pestañas de indicadores no hay ramas ni varios paneles de muestras: se muestran Ejes, el
# rango, la relación alto/ancho, la imagen guardada y los colores de cada elemento del gráfico.
SECCIONES_INDICADOR = ("Ejes", "Rango de los ejes", "Imagen guardada")
ROTULOS_INDICADOR = {"ancho_cm": "Ancho del gráfico (cm)", "alto_cm": "Alto del gráfico (cm)",
                     "aspecto": "Relación alto/ancho del panel (un solo panel)"}


class VentanaAspecto(tk.Toplevel):
    """Edita el aspecto del gráfico de una pestaña (solo esa); los cambios se ven al instante."""

    def __init__(self, grafico: Grafico):
        super().__init__(grafico)
        self.grafico = grafico
        self.title(f"Aspecto — {grafico.nombre} ({MODOS.get(grafico.pestana.modo, "Otras comparaciones")})")
        self.resizable(False, False)
        self.protocol("WM_DELETE_WINDOW", self.cerrar)
        self.vars: dict[str, tk.Variable] = {}
        self.campos: list[tuple] = []
        self.vars_color: dict[str, tk.StringVar] = {}
        self._pendiente = None
        if grafico.tipo == "ciclos":
            columnas = []
            for secciones in COLUMNAS_ASPECTO:
                c = ttk.Frame(self, padding=6)
                c.pack(side=tk.LEFT, fill=tk.Y)
                columnas.append(c)
                if secciones[0] == 4:
                    ttk.Label(c, foreground="#555", wraplength=260, text=(
                        "Sin estilo propio, cada rama usa el estilo de «Trazo». "
                        "Color vacío: color de la muestra.")).pack(anchor=tk.W, pady=(4, 0))
                for k in secciones:
                    self._seccion(c, *ASPECTO[k])
            pie = columnas[1]
            if grafico.vista() in ("derivada", "dbdh"):
                self._columna_derivada()
        else:
            izq, der = ttk.Frame(self, padding=6), ttk.Frame(self, padding=6)
            izq.pack(side=tk.LEFT, fill=tk.Y)
            der.pack(side=tk.LEFT, fill=tk.Y)
            for titulo, campos in ASPECTO:
                if titulo in SECCIONES_INDICADOR:
                    self._seccion(izq, titulo, tuple((c, ROTULOS_INDICADOR.get(c, r), op) for c, r, op in campos))
            panel = (("aspecto", ROTULOS_INDICADOR["aspecto"], (0, 4, 0.05, True)),)
            if grafico.vista() != "comparar":  # «Otras comparaciones» lleva todas las muestras
                panel += (("ver_nombre", "Mostrar el nombre de la muestra", None),)
            self._seccion(izq, "Panel", panel)
            self.marco_colores = ttk.LabelFrame(der, text="Colores", padding=6)
            self.marco_colores.pack(fill=tk.X, pady=4)
            self._colores()
            pie = izq
            if grafico.vista() in ("dmdh", "dbdh"):
                self._columna_derivada()
        ttk.Label(pie, foreground="#555", text="Campo vacío: valor automático.").pack(anchor=tk.W)
        ttk.Button(pie, text="Restablecer valores predeterminados",
                   command=self.original).pack(fill=tk.X, pady=6)

    def _columna_derivada(self):
        c = ttk.Frame(self, padding=6)
        c.pack(side=tk.LEFT, fill=tk.Y)
        ttk.Label(c, foreground="#555", wraplength=260, text=(
            "Tipo de línea «sin línea»: solo los símbolos. Color vacío: " +
            ("color de la muestra." if self.grafico.tipo == "ciclos" else
             "gris para los datos y azul para la suavizada."))).pack(anchor=tk.W, pady=(4, 0))
        for titulo, campos in ASPECTO_DERIVADA:
            if self.grafico.vista() == "dbdh":
                titulo = titulo.replace("dM/dH", "dB/dH")
            self._seccion(c, titulo, campos)

    def _seccion(self, padre, titulo, campos):
        f = ttk.LabelFrame(padre, text=titulo, padding=6)
        f.pack(fill=tk.X, pady=4)
        for i, (campo, rotulo, op) in enumerate(campos):
            self.campos.append((campo, op))
            valor = getattr(self.grafico.estilo, campo)
            if op is None:
                var = tk.BooleanVar(value=valor)
                ttk.Checkbutton(f, text=rotulo, variable=var).grid(row=i, column=0, columnspan=2, sticky=tk.W)
            elif op == "color":
                var = tk.StringVar(value=valor)
                ttk.Label(f, text=rotulo).grid(row=i, column=0, sticky=tk.W, padx=(0, 8), pady=1)
                selector_color(f, var, de_la_muestra=True).grid(row=i, column=1, sticky=tk.E)
            else:
                var = tk.StringVar(value=self._texto(campo, valor))
                ttk.Label(f, text=rotulo).grid(row=i, column=0, sticky=tk.W, padx=(0, 8), pady=1)
                if op == "numero":
                    w = ttk.Entry(f, textvariable=var, width=10)
                elif op is str:
                    w = ttk.Entry(f, textvariable=var, width=18)
                elif isinstance(op[0], str):
                    w = ttk.Combobox(f, textvariable=var, values=op, state="readonly", width=13)
                else:
                    w = ttk.Spinbox(f, textvariable=var, from_=op[0], to=op[1], increment=op[2], width=7)
                w.grid(row=i, column=1, sticky=tk.E)
            var.trace_add("write", lambda *_: self.programar())
            self.vars[campo] = var

    def _colores(self):
        """Un selector por elemento del gráfico (los que están dibujados ahora)."""
        for w in self.marco_colores.winfo_children():
            w.destroy()
        self.vars_color = {}
        elementos = vc.elementos(self.grafico.canvas.figure)
        if not elementos:
            ttk.Label(self.marco_colores, foreground="#555", text="Sin gráfico.").grid(row=0, column=0)
        for i, (nombre, actual) in enumerate(elementos.items()):
            ttk.Label(self.marco_colores, text=nombre).grid(row=i, column=0, sticky=tk.W, padx=(0, 10), pady=1)
            var = tk.StringVar(value=self.grafico.colores.get(nombre, actual))
            selector_color(self.marco_colores, var).grid(row=i, column=1, sticky=tk.E)
            var.trace_add("write", lambda *_: self.programar())
            self.vars_color[nombre] = var

    @staticmethod
    def _texto(campo, valor):
        if valor is None:
            return ""
        return valor if isinstance(valor, str) else "" if campo in OPTATIVOS and not valor else f"{valor:g}"

    def programar(self):
        if self._pendiente is not None:
            self.after_cancel(self._pendiente)
        self._pendiente = self.after(250, self.aplicar)

    def aplicar(self):
        self._pendiente = None
        cambios = {}
        for campo, op in self.campos:
            v = self.vars[campo].get()
            if op == "numero":  # vacío: automático; si no es un número, queda el anterior
                n = _num(v)
                if n is None and v.strip() or n is not None and not math.isfinite(n):
                    continue
                cambios[campo] = n
                continue
            if op is None or op is str or op == "color" or isinstance(op[0], str):
                cambios[campo] = v
                continue
            if campo in OPTATIVOS and not v.strip():
                cambios[campo] = 0.0
                continue
            n = _num(v)
            if n is not None and op[0] <= n <= op[1]:
                cambios[campo] = int(n) if campo in ("ppp", "filas", "columnas") else n
        g = self.grafico
        antes = g.estilo
        g.estilo = g.estilo._replace(**cambios)
        for nombre, var in self.vars_color.items():
            if var.get():
                g.colores[nombre] = var.get()
        # un rango nuevo reemplaza al zoom hecho con el mouse
        g.dibujar(reiniciar=any(getattr(antes, k) != getattr(g.estilo, k) for k in RANGO))

    def original(self):
        g = self.grafico
        if any(getattr(g.estilo, k) is not None for k in RANGO):
            g.completos = []  # vuelve al rango automático
        g.estilo = vc.Estilo()
        g.colores = {}
        for campo, var in self.vars.items():
            var.set(self._texto(campo, getattr(g.estilo, campo)) if not isinstance(var, tk.BooleanVar)
                    else getattr(g.estilo, campo))
        if self.vars_color:
            if self._pendiente is not None:
                self.after_cancel(self._pendiente)
            self.aplicar()
            self._colores()

    def cerrar(self):
        if self._pendiente is not None:
            self.after_cancel(self._pendiente)
            self.aplicar()
        self.grafico.ventana_aspecto = None
        self.destroy()


# ------------------------------------------------------- comparar muestras


class VentanaCombinada(tk.Toplevel):
    """Figura combinada: se eligen paneles de cualquier gráfico o sección (cada uno con el aspecto, las
    anotaciones y el zoom de su ventana), se ordenan y se reparten en filas × columnas."""

    def __init__(self, pestana: Pestana):
        super().__init__(pestana)
        self.pestana = pestana
        self.title(f"Figura combinada — {MODOS.get(pestana.modo, '')}")
        self.opciones = dict(pestana.paneles_combinables())
        cuerpo = ttk.Frame(self, padding=8)
        cuerpo.pack(fill=tk.BOTH, expand=True)
        izq, medio, der = ttk.Frame(cuerpo), ttk.Frame(cuerpo, padding=6), ttk.Frame(cuerpo)
        izq.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        medio.pack(side=tk.LEFT, fill=tk.Y)
        der.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        ttk.Label(izq, text="Disponibles (doble clic: agregar)").pack(anchor=tk.W)
        self.disponibles = self._lista(izq, selectmode=tk.EXTENDED)
        for r in self.opciones:
            self.disponibles.insert(tk.END, r)
        self.disponibles.bind("<Double-Button-1>", lambda e: self.agregar())
        ttk.Label(der, text="En la figura, en orden (por filas, de izquierda a derecha)").pack(anchor=tk.W)
        self.elegidos = self._lista(der)
        self.elegidos.bind("<Double-Button-1>", lambda e: self.quitar())
        for texto, orden in (("Agregar →", self.agregar), ("← Quitar", self.quitar),
                             ("Subir", lambda: self.mover(-1)), ("Bajar", lambda: self.mover(1))):
            ttk.Button(medio, text=texto, command=orden).pack(fill=tk.X, pady=2)
        abajo = ttk.Frame(self, padding=(8, 0, 8, 8))
        abajo.pack(fill=tk.X)
        self.var_filas, self.var_cols, self.var_ppp = tk.StringVar(value="1"), tk.StringVar(value="2"), \
            tk.StringVar(value="300")
        for rotulo, var, a, b in (("Filas", self.var_filas, 1, 20), ("Columnas", self.var_cols, 1, 20),
                                  ("Resolución (ppp)", self.var_ppp, 72, 1200)):
            ttk.Label(abajo, text=rotulo).pack(side=tk.LEFT, padx=(0, 4))
            ttk.Spinbox(abajo, textvariable=var, from_=a, to=b, increment=1 if b < 100 else 50,
                        width=6).pack(side=tk.LEFT, padx=(0, 12))
        self.var_letras = tk.BooleanVar(value=True)
        ttk.Checkbutton(abajo, text="Letras (a), (b)…", variable=self.var_letras).pack(side=tk.LEFT)
        ttk.Button(abajo, text="Guardar…", command=self.guardar).pack(side=tk.RIGHT)
        ttk.Label(self, foreground="#555", padding=(8, 0, 8, 8), wraplength=900, text=(
            "Cada panel conserva el aspecto, las anotaciones y el zoom de su ventana (y su tamaño en cm: no se "
            "estira). En las pestañas de indicadores, el zoom se aplica a la muestra que se ve en la pestaña. Si faltan filas para todos, se agregan. Formatos: .png o .tif.")).pack(anchor=tk.W)

    @staticmethod
    def _lista(padre, **opciones) -> tk.Listbox:
        """Lista con deslizadores vertical y horizontal (los nombres de archivo son largos)."""
        marco = ttk.Frame(padre)
        marco.pack(fill=tk.BOTH, expand=True)
        lista = tk.Listbox(marco, width=60, height=18, exportselection=False, **opciones)
        by = ttk.Scrollbar(marco, orient=tk.VERTICAL, command=lista.yview)
        bx = ttk.Scrollbar(marco, orient=tk.HORIZONTAL, command=lista.xview)
        lista.configure(yscrollcommand=by.set, xscrollcommand=bx.set)
        by.pack(side=tk.RIGHT, fill=tk.Y)
        bx.pack(side=tk.BOTTOM, fill=tk.X)
        lista.pack(fill=tk.BOTH, expand=True)
        return lista

    def agregar(self):
        for i in self.disponibles.curselection():
            self.elegidos.insert(tk.END, self.disponibles.get(i))

    def quitar(self):
        for i in reversed(self.elegidos.curselection()):
            self.elegidos.delete(i)

    def mover(self, paso: int):
        sel = self.elegidos.curselection()
        if not sel:
            return
        i = sel[0]
        j = i + paso
        if 0 <= j < self.elegidos.size():
            texto = self.elegidos.get(i)
            self.elegidos.delete(i)
            self.elegidos.insert(j, texto)
            self.elegidos.selection_set(j)

    def guardar(self, ruta=None) -> Path | None:
        rotulos = list(self.elegidos.get(0, tk.END))
        filas, cols, ppp = _num(self.var_filas.get()), _num(self.var_cols.get()), _num(self.var_ppp.get())
        if not rotulos or not filas or not cols or not ppp or filas < 1 or cols < 1 or not 30 <= ppp <= 2400:
            messagebox.showerror("Figura combinada", "Elegí al menos un panel, y filas, columnas y resolución "
                                                     "válidas.", parent=self)
            return None
        if ruta is None:
            elegida = filedialog.asksaveasfilename(
                parent=self, title="Guardar figura combinada", defaultextension=".png",
                initialdir=str(Path(self.pestana.items[0].med.ruta).parent),
                filetypes=[("PNG", "*.png"), ("TIFF", "*.tif")])
            if not elegida:
                return None
            ruta = Path(elegida)
        if Path(ruta).suffix.lower() not in (".png", ".tif", ".tiff"):
            messagebox.showerror("Figura combinada", "La figura combinada se guarda en .png o .tif.", parent=self)
            return None
        imagenes = [vc.imagen_figura(self.opciones[r](), int(ppp)) for r in rotulos]
        total = vc.combinar_imagenes(imagenes, int(filas), int(cols), self.var_letras.get(), int(ppp))
        extra = {}
        if str(ruta).lower().endswith(".png"):
            items = [it for it in self.pestana.items if any(it is x for r in rotulos for x in self.opciones[r].items)]
            paneles = [(f"Paneles, por filas ({int(filas)} × {int(cols)})", [f"{i} = {r}" for i, r in enumerate(rotulos, 1)])]
            info = PngInfo()
            info.add_itxt(vc.CAMPO_PNG, vc.texto_figura(f"{MODOS[self.pestana.modo]} · Figura combinada",
                                                        paneles + self.pestana.bloques_metadatos(items)))
            extra["pnginfo"] = info
        total.save(ruta, dpi=(int(ppp), int(ppp)), **extra)
        self.pestana.app.estado(f"Figura combinada guardada: {ruta}")
        return Path(ruta)


class VentanaGuardarGrafico(tk.Toplevel):
    """Antes de guardar: tabla debajo del gráfico (sí o no) y qué parámetros lleva. Recuerda la elección
    en el gráfico. Modal: `aceptado` dice si se siguió con «Guardar…»."""

    def __init__(self, grafico: Grafico):
        super().__init__(grafico)
        self.grafico, self.aceptado = grafico, False
        self.title(f"Guardar gráfico — {grafico.nombre}")
        self.resizable(False, True)
        self.transient(grafico.winfo_toplevel())
        f = ttk.Frame(self, padding=10)
        f.pack(fill=tk.BOTH, expand=True)
        self.var_tabla = tk.BooleanVar(value=grafico.con_tabla)
        ttk.Checkbutton(f, text="Agregar una tabla de parámetros debajo del gráfico", variable=self.var_tabla,
                        command=self._habilitar).pack(anchor=tk.W)
        ttk.Label(f, text="Parámetros de la tabla (una columna cada uno, en el orden de la lista):").pack(
            anchor=tk.W, pady=(8, 2))
        marco = ttk.Frame(f)
        marco.pack(fill=tk.BOTH, expand=True)
        # Texto con casillas (y no una lista de Tk) para escribir los nombres con subíndices.
        self.lista = tk.Text(marco, wrap=tk.NONE, height=14, width=52, font=("Segoe UI", 10), relief=tk.FLAT,
                             cursor="arrow", padx=4, pady=2)
        mt.preparar_indices(self.lista)
        opciones = grafico.opciones_tabla()
        ninguna = not any(k in grafico.claves_tabla for k, _ in opciones)
        self.vars: dict[str, tk.BooleanVar] = {}
        self.casillas = []
        for k, nombre in opciones:
            var = tk.BooleanVar(value=k in grafico.claves_tabla or (ninguna and grafico.tipo == "indicador"))
            c = ttk.Checkbutton(self.lista, variable=var)
            self.lista.window_create(tk.END, window=c)
            mt.escribir(self.lista, f" {nombre}\n")
            self.vars[k] = var
            self.casillas.append(c)
        self.lista.configure(state=tk.DISABLED)
        barra = ttk.Scrollbar(marco, orient=tk.VERTICAL, command=self.lista.yview)
        self.lista.configure(yscrollcommand=barra.set)
        self.lista.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        barra.pack(side=tk.LEFT, fill=tk.Y)
        fila = ttk.Frame(f)
        fila.pack(fill=tk.X, pady=(6, 0))
        self.botones_lista = [ttk.Button(fila, text="Seleccionar todos", command=lambda: self._todos(True)),
                              ttk.Button(fila, text="Quitar la selección", command=lambda: self._todos(False))]
        for b in self.botones_lista:
            b.pack(side=tk.LEFT, padx=(0, 4))
        fila = ttk.Frame(f)
        fila.pack(fill=tk.X, pady=(10, 0))
        ttk.Button(fila, text="Cancelar", command=self.destroy).pack(side=tk.RIGHT)
        ttk.Button(fila, text="Guardar…", command=self.aceptar).pack(side=tk.RIGHT, padx=4)
        self._habilitar()
        self.grab_set()
        self.wait_window()

    def _todos(self, valor: bool):
        for var in self.vars.values():
            var.set(valor)

    def _habilitar(self):
        estado = tk.NORMAL if self.var_tabla.get() else tk.DISABLED
        for w in self.casillas + self.botones_lista:
            w.configure(state=estado)

    def aceptar(self):
        elegidos = [k for k, var in self.vars.items() if var.get()]
        if self.var_tabla.get() and not elegidos:
            messagebox.showerror("Guardar gráfico", "Elegí al menos un parámetro para la tabla.", parent=self)
            return
        self.grafico.con_tabla = self.var_tabla.get()
        if elegidos:
            self.grafico.claves_tabla = elegidos
        self.aceptado = True
        self.destroy()


class VentanaAnotaciones(tk.Toplevel):
    """Agrega, edita y elimina las anotaciones del gráfico de una pestaña (solo esa)."""

    CAMPOS = (("texto", "Texto"), ("tam", "Tamaño de letra (pt)"), ("ancho", "Grosor de línea (pt)"),
              ("x0", "Inicio, x"), ("y0", "Inicio, y"), ("x1", "Fin, x"), ("y1", "Fin, y"))

    def __init__(self, grafico: Grafico):
        super().__init__(grafico)
        self.pestana = grafico  # el gráfico de la pestaña: sus anotaciones, su dibujo
        self.title(f"Anotaciones — {grafico.nombre} ({MODOS.get(grafico.pestana.modo, "Otras comparaciones")})")
        self.protocol("WM_DELETE_WINDOW", self.cerrar)
        f = ttk.Frame(self, padding=8)
        f.pack(fill=tk.BOTH, expand=True)
        fila = ttk.Frame(f)
        fila.pack(fill=tk.X)
        ttk.Label(fila, text="Agregar").pack(side=tk.LEFT, padx=(0, 6))
        for tipo in vc.TIPOS_ANOTACION:
            b = ttk.Button(fila, text=tipo.capitalize(), command=lambda t=tipo: grafico.elegir_herramienta(t))
            b.pack(side=tk.LEFT, padx=1)
            Ayuda(b, INDICACION_ANOTACION[tipo].capitalize())
        self.lista = ttk.Treeview(f, columns=("vista", "panel", "texto"), show="tree headings", height=7,
                                  selectmode="browse")
        for col, titulo, ancho in (("#0", "Tipo", 90), ("vista", "Vista", 120), ("panel", "Panel", 50),
                                   ("texto", "Texto", 200)):
            self.lista.heading(col, text=titulo)
            self.lista.column(col, width=ancho, anchor=tk.W)
        self.lista.pack(fill=tk.BOTH, expand=True, pady=6)
        self.lista.bind("<<TreeviewSelect>>", lambda e: self.mostrar())
        g = ttk.LabelFrame(f, text="Anotación elegida", padding=6)
        g.pack(fill=tk.X)
        self.vars = {k: tk.StringVar() for k, _ in self.CAMPOS}
        for i, (k, rotulo) in enumerate(self.CAMPOS):
            ttk.Label(g, text=rotulo).grid(row=i, column=0, sticky=tk.W, padx=(0, 8), pady=1)
            ttk.Entry(g, textvariable=self.vars[k], width=30 if k == "texto" else 12).grid(row=i, column=1,
                                                                                           sticky=tk.W)
        i = len(self.CAMPOS)
        self.var_color = tk.StringVar(value="#000000")
        ttk.Label(g, text="Color").grid(row=i, column=0, sticky=tk.W, padx=(0, 8), pady=1)
        selector_color(g, self.var_color).grid(row=i, column=1, sticky=tk.W)
        self.var_recuadro = tk.BooleanVar()
        ttk.Checkbutton(g, text="Texto con recuadro", variable=self.var_recuadro).grid(
            row=i + 1, column=0, columnspan=2, sticky=tk.W)
        ttk.Label(g, foreground="#555", text="El texto admite notación matemática entre $…$, por ejemplo "
                                             "$M_r$ o $H_{ci}$.").grid(row=i + 2, column=0, columnspan=2,
                                                                      sticky=tk.W, pady=(4, 0))
        botones = ttk.Frame(g)
        botones.grid(row=i + 3, column=0, columnspan=2, sticky=tk.W, pady=(6, 0))
        ttk.Button(botones, text="Aplicar", command=self.aplicar).pack(side=tk.LEFT)
        ttk.Button(botones, text="Eliminar", command=self.eliminar).pack(side=tk.LEFT, padx=4)
        self.llenar()

    @property
    def elegida(self) -> int | None:
        sel = self.lista.selection()
        return int(sel[0]) if sel else None

    def llenar(self, seleccionar: int | None = None):
        self.lista.delete(*self.lista.get_children())
        for i, a in enumerate(self.pestana.anotaciones):
            self.lista.insert("", tk.END, iid=str(i), text=a.tipo.capitalize(),
                              values=(vc.VISTAS.get(a.vista, self.pestana.nombre), a.panel, a.texto))
        if seleccionar is not None and seleccionar < len(self.pestana.anotaciones):
            self.lista.selection_set(str(seleccionar))

    def mostrar(self):
        i = self.elegida
        if i is None:
            return
        a = self.pestana.anotaciones[i]
        for k, var in self.vars.items():
            v = getattr(a, k)
            var.set(v if isinstance(v, str) else f"{v:.6g}")
        self.var_color.set(a.color)
        self.var_recuadro.set(a.recuadro)

    def aplicar(self):
        i = self.elegida
        if i is None:
            return
        cambios = {"texto": self.vars["texto"].get(), "color": self.var_color.get() or "#000000",
                   "recuadro": self.var_recuadro.get()}
        error = texto_valido(cambios["texto"])
        if error:
            messagebox.showerror("Anotaciones", f"No se puede dibujar el texto: {error}", parent=self)
            return
        for k in ("tam", "ancho", "x0", "y0", "x1", "y1"):
            n = _num(self.vars[k].get())
            if n is None:
                messagebox.showerror("Anotaciones", f"Valor no válido: {self.vars[k].get()!r}", parent=self)
                return
            cambios[k] = n
        self.pestana.anotaciones[i] = self.pestana.anotaciones[i]._replace(**cambios)
        self.pestana.dibujar()
        self.llenar(seleccionar=i)

    def eliminar(self):
        i = self.elegida
        if i is None:
            return
        del self.pestana.anotaciones[i]
        self.pestana.dibujar()
        self.llenar()

    def cerrar(self):
        self.pestana.elegir_herramienta(None)
        self.pestana.ventana_anotaciones = None
        self.destroy()


class PestanaComparar(ttk.Frame):
    """«Otras comparaciones»: parámetros de todas las muestras abiertas, en tabla y graficados contra el
    orden, el valor para comparar de cada muestra u otro parámetro. El gráfico se actualiza al elegir;
    tiene la misma barra que las demás pestañas y sus datos se guardan en .csv."""

    modo = "comparar"  # para los títulos de las ventanas del gráfico

    def __init__(self, app: "App"):
        super().__init__(app.nb)
        self.app = app
        cuerpo = ttk.PanedWindow(self, orient=tk.HORIZONTAL)
        cuerpo.pack(fill=tk.BOTH, expand=True)
        izq = ttk.Frame(cuerpo, padding=6)
        cuerpo.add(izq, weight=0)
        ttk.Label(izq, text="Eje horizontal").pack(anchor=tk.W)
        self.var_x = tk.StringVar(value=ORDEN)
        self.combo_x = ttk.Combobox(izq, textvariable=self.var_x, state="readonly", width=40)
        self.combo_x.pack(anchor=tk.W, fill=tk.X)
        self.combo_x.bind("<<ComboboxSelected>>", lambda e: self.graficar())
        r = ttk.Label(izq, text="Nombre del valor para comparar")
        r.pack(anchor=tk.W, pady=(6, 0))
        Ayuda(r, "El «Valor para comparar» es un número que se escribe para cada muestra, en «Datos de la "
                 "muestra elegida» (temperatura del tratamiento, tiempo…). Este nombre es el título del eje "
                 "cuando se grafica contra ese valor.")
        self.var_nombre_variable = tk.StringVar(value="Valor para comparar")
        e = ttk.Entry(izq, textvariable=self.var_nombre_variable, width=30)
        e.pack(anchor=tk.W, fill=tk.X)
        e.bind("<Return>", lambda ev: self.refrescar())
        e.bind("<FocusOut>", lambda ev: self.refrescar())
        ttk.Label(izq, text="Eje vertical (uno o más: Ctrl + clic)").pack(anchor=tk.W, pady=(6, 0))
        self.lista_y = tk.Listbox(izq, selectmode=tk.EXTENDED, width=44, height=16, exportselection=False)
        for k, nombre, _ in vc.PARAMETROS:
            self.lista_y.insert(tk.END, nombre)
        self.lista_y.pack(anchor=tk.W, fill=tk.BOTH, expand=True)
        self.lista_y.bind("<<ListboxSelect>>", lambda e: self.graficar())
        self.var_dos = tk.BooleanVar(value=False)
        c = ttk.Checkbutton(izq, text="Dos parámetros por panel", variable=self.var_dos, command=self.graficar)
        c.pack(anchor=tk.W, pady=(6, 0))
        Ayuda(c, "Los parámetros elegidos van de a dos en cada panel, en el orden de la lista: el primero en el "
                 "eje izquierdo (círculos, línea continua) y el segundo en el derecho (cuadrados, línea "
                 "discontinua).")
        self.var_barras = tk.BooleanVar(value=False)
        c = ttk.Checkbutton(izq, text="Barras de error del campo de irreversibilidad", variable=self.var_barras, command=self.graficar)
        c.pack(anchor=tk.W)
        Ayuda(c, "Barra entre los valores calculados con la tolerancia del criterio al doble y a la mitad. Flecha: de "
                 "ese lado no se pudo calcular.")
        marco = ttk.LabelFrame(izq, text="Segundo eje horizontal (arriba)", padding=4)
        marco.pack(anchor=tk.W, fill=tk.X, pady=(6, 0))
        Ayuda(marco, "Otra escala del mismo eje: x' = a · x + b (por ejemplo, K = °C + 273,15: a = 1, "
                     "b = 273,15). Sin título, no se dibuja.")
        self.vars_arriba = {k: tk.StringVar(value=v) for k, v in (("titulo", ""), ("a", "1"), ("b", "0"))}
        for fila, (k, texto, ancho) in enumerate((("titulo", "Título", 22), ("a", "a", 8), ("b", "b", 8))):
            ttk.Label(marco, text=texto).grid(row=fila, column=0, sticky=tk.W)
            e = ttk.Entry(marco, textvariable=self.vars_arriba[k], width=ancho)
            e.grid(row=fila, column=1, sticky=tk.W)
            e.bind("<Return>", lambda ev: self.graficar())
            e.bind("<FocusOut>", lambda ev: self.graficar())
        b = ttk.Button(izq, text="Guardar datos del gráfico (CSV)…", command=self.guardar_datos)
        b.pack(anchor=tk.W, fill=tk.X, pady=(8, 2))
        Ayuda(b, "Lo que se grafica: serie, muestra, eje horizontal y cada parámetro elegido.")
        b = ttk.Button(izq, text="Guardar tabla completa (CSV)…", command=self.exportar)
        b.pack(anchor=tk.W, fill=tk.X)
        Ayuda(b, "Todos los parámetros de todas las muestras (la tabla de abajo).")
        self.grafico = g = Grafico(cuerpo, self, "Otras comparaciones", "indicador", [])
        g.metadatos = self._metadatos
        cuerpo.add(g, weight=1)
        g.dibujo = self._dibujo
        g.tamano = lambda e, tabla: vc.tamano_indicador(e._replace(
            alto_cm=e.alto_cm * max(1, len(self._grupos())) ** 0.5), tabla)
        g.vista = lambda: "comparar"
        g.paneles = lambda: list(range(1, len(g.ejes) + 1))
        g.visible = lambda: self.app.nb.select() == str(self)
        g.opciones_tabla = lambda: []
        g.tabla = lambda claves: None
        g.nombre_archivo = lambda: "comparacion"
        marco = ttk.Frame(self)
        marco.pack(side=tk.BOTTOM, fill=tk.X)
        self.tabla = ttk.Treeview(marco, columns=("pestana", "u", "var") + tuple(k for k, _, _ in vc.PARAMETROS),
                                  show="tree headings", height=7)
        self.tabla.heading("#0", text="Muestra")
        self.tabla.column("#0", width=230)
        for k, texto in (("pestana", "Pestaña"), ("u", "Unidad M"), ("var", "Valor para comparar")):
            self.tabla.heading(k, text=texto)
            self.tabla.column(k, width=80, anchor=tk.CENTER)
        for k, nombre, _ in vc.PARAMETROS:
            self.tabla.heading(k, text=nombre)
            self.tabla.column(k, width=max(90, 7 * len(nombre)), anchor=tk.CENTER)
        barra = ttk.Scrollbar(marco, orient=tk.HORIZONTAL, command=self.tabla.xview)
        self.tabla.configure(xscrollcommand=barra.set)
        barra.pack(side=tk.BOTTOM, fill=tk.X)
        self.tabla.pack(fill=tk.X)

    @property
    def items(self):
        """Todas las muestras abiertas (para el nombre sugerido al guardar)."""
        return [it for p in self.app.pestanas.values() for it in p.items]

    def filas(self):
        """[(pestaña, nombre, unidad, parámetros, valor para comparar)] de todas las pestañas abiertas."""
        out = []
        for modo, p in self.app.pestanas.items():
            for nombre, u, par, var in p.resultados():
                out.append((MODOS[modo], nombre, u, par, var))
        return out

    def refrescar(self):
        t = self.tabla
        t.delete(*t.get_children())
        for i, (pest, nombre, u, par, var) in enumerate(self.filas()):
            t.insert("", tk.END, iid=str(i), text=nombre, values=(pest, u, _fmt(var) if var is not None else "")
                     + tuple(_fmt(par.get(k, math.nan)) for k, _, _ in vc.PARAMETROS))
        opciones = (ORDEN, self.var_nombre_variable.get()) + tuple(n for _, n, _ in vc.PARAMETROS)
        if self.var_x.get() not in opciones:
            self.var_x.set(ORDEN)
        self.combo_x.configure(values=opciones)
        self.graficar()

    # ---------------------------------------------------------- gráfico

    def _claves_y(self) -> list[str]:
        return [vc.PARAMETROS[i][0] for i in self.lista_y.curselection()]

    def _grupos(self):
        return vc.paneles_comparacion(self._claves_y(), self.var_dos.get())

    def _eje_arriba(self):
        titulo = self.vars_arriba["titulo"].get().strip()
        a, b = _num(self.vars_arriba["a"].get()), _num(self.vars_arriba["b"].get())
        return (titulo, a, b or 0.0) if titulo and a else None

    def _datos(self):
        """(puntos, título del eje horizontal (notación matemática), etiquetas de las muestras si el eje es el
        orden, título en texto plano para el .csv)."""
        filas = self.filas()
        x_nombre = self.var_x.get()
        if x_nombre == ORDEN:
            xs, etiquetas, titulo, plano = list(range(len(filas))), [f[1] for f in filas], ORDEN, "orden"
        elif x_nombre == self.var_nombre_variable.get():
            xs, etiquetas = [f[4] if f[4] is not None else math.nan for f in filas], None
            titulo = plano = x_nombre
        else:
            k = next(k for k, n, _ in vc.PARAMETROS if n == x_nombre)
            unidades = sorted({vc.unidad_de(k, f[2]) for f in filas} - {""})
            xs, etiquetas = [f[3].get(k, math.nan) for f in filas], None
            u = f" ({' / '.join(unidades)})" if unidades else ""
            titulo, plano = vc.SIMBOLOS_PARAMETRO.get(k, x_nombre) + u, vc.nombre_archivo(k) + u
        puntos = [vc.PuntoComparacion(f[0], f[1], f[2], float(x), f[3]) for f, x in zip(filas, xs)]
        return puntos, titulo, etiquetas, plano

    def _metadatos(self) -> str:
        ejes = [f"Eje horizontal = {self._datos()[3]}",
                "Parámetros graficados = " + "; ".join(map(vc.nombre_archivo, self._claves_y()))]
        return vc.texto_figura("Otras comparaciones", [("Ejes", ejes)] + [
            b for p in self.app.pestanas.values() if p.items for b in p.bloques_metadatos(p.items)])

    def _dibujo(self, fig, e, anotaciones, tabla):
        puntos, titulo, etiquetas, _ = self._datos()
        claves = self._claves_y()
        if not puntos or not claves:
            fig.clear()
            ax = fig.add_subplot(111)
            ax.set_axis_off()
            ax.text(0.5, 0.5, "Elegí uno o más parámetros en la lista.", ha="center", va="center",
                    transform=ax.transAxes, color="#555")
            return []
        return vc.dibujar_indicador(
            fig, lambda f: vc.dibujar_comparacion(f, puntos, claves, titulo, etiquetas, self.var_dos.get(),
                                                  self._eje_arriba(), self.var_barras.get()),
            e, self.grafico.colores, anotaciones, "comparar", tabla)

    def graficar(self):
        self.grafico.dibujar(reiniciar=True)

    # ---------------------------------------------------------- guardar

    def _pedir_csv(self, nombre: str):
        items = self.items
        if not items:
            return None
        return guardado.pedir_archivo(self, items[0].med.ruta, nombre, ".csv", "Guardar (CSV)")

    def guardar_datos(self):
        claves = self._claves_y()
        puntos, _, _, plano = self._datos()
        if not claves or not puntos:
            return
        ruta = self._pedir_csv("comparacion_datos")
        if ruta:
            cab, cols = vc.tabla_comparacion(puntos, claves, plano, self.var_barras.get())
            escribir_csv(ruta, cab, cols)
            self.app.estado(f"Datos guardados: {ruta}")

    def exportar(self):
        filas = self.filas()
        if not filas:
            return
        ruta = self._pedir_csv("parametros_muestras")
        if not ruta:
            return
        tabla = vc.filas_parametros([f[1] for f in filas], [f[3] for f in filas], [f[2] for f in filas])
        for fila, f in zip(tabla, filas):
            fila[self.var_nombre_variable.get()] = "" if f[4] is None else f"{f[4]:g}"
            fila["pestaña"] = f[0]
        cab = list(dict.fromkeys(k for fila in tabla for k in fila))  # las unidades de M pueden diferir
        escribir_csv(ruta, cab, [[fila.get(k, "") for fila in tabla] for k in cab])
        self.app.estado(f"Tabla guardada: {ruta}")

    # ------------------------------------------------------- guardar análisis

    def estado(self) -> dict:
        return {"nombre_variable": self.var_nombre_variable.get(), "x": self.var_x.get(),
                "y": self._claves_y(), "dos_por_panel": self.var_dos.get(), "barras_irr": self.var_barras.get(),
                "eje_arriba": {k: v.get() for k, v in self.vars_arriba.items()}, "grafico": self.grafico.estado()}

    def restaurar(self, d: dict):
        self.var_nombre_variable.set(d.get("nombre_variable", "Valor para comparar"))
        x = d.get("x", ORDEN)
        self.var_x.set(vc.NOMBRES[vc.NOMBRES_ANTERIORES[x]] if x in vc.NOMBRES_ANTERIORES else x)
        self.lista_y.selection_clear(0, tk.END)
        claves = [k for k, _, _ in vc.PARAMETROS]
        for k in d.get("y", []):
            if k in claves:
                self.lista_y.selection_set(claves.index(k))
        self.var_dos.set(d.get("dos_por_panel", False))
        self.var_barras.set(d.get("barras_irr", False))
        for k, v in d.get("eje_arriba", {}).items():
            if k in self.vars_arriba:
                self.vars_arriba[k].set(v)
        self.grafico.restaurar(d.get("grafico", {}))
        for nombre in list(self.grafico.colores):  # «serie: parámetro», con el nombre de versiones anteriores
            serie, _, parametro = nombre.partition(": ")
            if parametro in vc.NOMBRES_ANTERIORES:
                clave = vc.NOMBRES_ANTERIORES[parametro]
                self.grafico.colores[f"{serie}: {vc.NOMBRES[clave]}"] = self.grafico.colores.pop(nombre)
        self.refrescar()


# ------------------------------------------------------------------ ventana


class App:
    """La ventana principal: pestañas Inicio, Polvo, Pastilla y Otras comparaciones."""

    def __init__(self, raiz: tk.Tk):
        self.raiz = raiz
        self.pestanas: dict[str, Pestana] = {}
        self.fuentes: dict[str, bytes] = {}  # contenido de los archivos abiertos (para el análisis)
        self.archivo: Path | None = None
        raiz.title("Analizador de ciclos VSM")
        raiz.geometry(f"{min(1600, raiz.winfo_screenwidth() - 40)}x{min(950, raiz.winfo_screenheight() - 90)}+10+10")
        ttk.Style(raiz).theme_use("clam")
        arriba = ttk.Frame(raiz, padding=(6, 4))
        arriba.pack(side=tk.TOP, fill=tk.X)
        for texto, orden in (("Abrir análisis…", self.abrir_analisis), ("Guardar análisis", self.guardar_analisis),
                             ("Guardar como…", lambda: self.guardar_analisis(True))):
            ttk.Button(arriba, text=texto, command=orden).pack(side=tk.LEFT, padx=(0, 4))
        self.var_estado = tk.StringVar(value="Elegí qué vas a analizar: polvo o pastilla.")
        self.etiqueta = ttk.Label(raiz, textvariable=self.var_estado, padding=(8, 4))
        self.etiqueta.pack(side=tk.BOTTOM, fill=tk.X)
        self.nb = ttk.Notebook(raiz)
        self.nb.pack(fill=tk.BOTH, expand=True)
        self._armar_inicio()
        self.comparar = PestanaComparar(self)
        self.nb.add(self.comparar, text="Otras comparaciones")
        self.nb.bind("<<NotebookTabChanged>>", lambda e: self._cambio_pestana())
        self.como = PantallaComo(raiz)
        raiz.bind("<Control-s>", lambda e: self.guardar_analisis())

    def _armar_inicio(self):
        f = ttk.Frame(self.nb, padding=30)
        self.nb.add(f, text="Inicio")
        ttk.Label(f, text="¿Qué vas a analizar?", font=("Segoe UI", 16, "bold")).pack(anchor=tk.W, pady=(0, 12))
        for modo, texto in MODOS.items():
            tk.Button(f, text=texto, width=20, font=("Segoe UI", 13), pady=10, relief=tk.GROOVE,
                      command=lambda m=modo: self.abrir_modo(m)).pack(anchor=tk.W, pady=6)

    def abrir_modo(self, modo: str) -> Pestana:
        if modo not in self.pestanas:
            p = Pestana(self, modo)
            self.pestanas[modo] = p
            self.nb.insert(self.nb.index("end") - 1, p, text=MODOS[modo])
        self.nb.select(self.pestanas[modo])
        self.estado(f"{MODOS[modo]}: abrí una o varias mediciones (.dat).")
        return self.pestanas[modo]

    def _cambio_pestana(self):
        if self.nb.select() == str(self.comparar):
            self.comparar.refrescar()
            self.comparar.grafico.dibujar_si_falta()

    def parametros_cambiaron(self):
        if self.nb.select() == str(self.comparar):
            self.comparar.refrescar()

    def estado(self, texto: str, aviso: bool = False):
        self.var_estado.set(texto)
        self.etiqueta.configure(foreground="#a00000" if aviso else "black")

    # ------------------------------------------------------------- análisis

    def guardar_analisis(self, como: bool = False):
        items = [it for p in self.pestanas.values() for it in p.items]
        if not items:
            return
        # El análisis va en su propia carpeta: carpeta/carpeta.anavsm y una carpeta por muestra. Un
        # análisis que no está así (guardado antes) pide una carpeta nueva, para no escribir al lado
        # de otros archivos.
        ruta = self.archivo
        if ruta is None or como or ruta.parent.name != ruta.stem:
            carpeta = guardado.pedir_carpeta(self.raiz, Path(items[0].med.ruta).with_name("analisis_VSM"), "")
            if carpeta is None:
                return
            carpeta.mkdir(parents=True)
            ruta = carpeta / f"{carpeta.name}{EXTENSION}"
        datos = {"pestanas": [p.estado_guardable() for p in self.pestanas.values()],
                 "comparar": self.comparar.estado()}
        # cada pestaña numera sus archivos desde 0: se guardan en subcarpetas por modo
        archivos = {}
        for p in self.pestanas.values():
            for k, it in enumerate(p.items):
                archivos[f"{p.modo}/datos/{k}_{Path(it.med.ruta).name}"] = (
                    self.fuentes.get(it.med.ruta) or Path(it.med.ruta).read_bytes())
        guardado.escribir_analisis(ruta, PROGRAMA, datos, archivos)
        self.archivo = Path(ruta)
        usados: set[str] = set()
        try:
            for p in self.pestanas.values():
                p.guardar_muestras(ruta.parent, usados)
        except OSError as e:  # por ejemplo, un .csv abierto en otro programa
            messagebox.showerror("Guardar análisis", f"Se guardó el análisis, pero no las carpetas de las "
                                 f"muestras:\n{e}", parent=self.raiz)
            return
        self.estado(f"Análisis guardado: {ruta}")

    def abrir_analisis(self, ruta=None):
        ruta = ruta or filedialog.askopenfilename(parent=self.raiz, title="Abrir análisis",
                                                  filetypes=[("Análisis VSM", f"*{EXTENSION}")])
        if not ruta:
            return
        try:
            datos, archivos = guardado.leer_analisis(ruta, PROGRAMA)
            for d in datos["pestanas"]:
                p = self.abrir_modo(d["modo"])
                propios = {n[len(d["modo"]) + 1:]: b for n, b in archivos.items() if n.startswith(d["modo"] + "/")}
                p.restaurar(d, propios)
            self.comparar.restaurar(datos.get("comparar", {"nombre_variable": datos.get("nombre_variable",
                                                                                        "Valor para comparar")}))
        except (ValueError, KeyError, OSError) as e:
            messagebox.showerror("Abrir análisis", str(e), parent=self.raiz)
            return
        self.archivo = Path(ruta)
        self.estado(f"Análisis abierto: {ruta}")


def main():
    raiz = tk.Tk()
    app = App(raiz)
    args = sys.argv[1:]
    if args:
        if args[0].lower().endswith(EXTENSION):
            raiz.after(100, lambda: app.abrir_analisis(args[0]))
        else:
            raiz.after(100, lambda: app.abrir_modo("polvo").abrir(args))
    raiz.mainloop()


if __name__ == "__main__":
    main()
