"""Ventana del analizador de ciclos VSM.

Uso (con uv):
    uv run vsm_gui.py [archivo.dat ... | análisis.anavsm]

Al empezar se elige qué se analiza: Polvo o Pastilla. Cada elección abre su pestaña, con sus
muestras, sus gráficos (uno o varios paneles) y su tabla. La pestaña «Comparar muestras» junta los
parámetros de todas y los grafica unos contra otros.

Los cálculos y las figuras están en vsm_core.py (funciones puras); este archivo solo maneja la
ventana, el mouse y el estado. Ver README.md.
"""

from __future__ import annotations

import csv
import math
import sys
import tkinter as tk
import warnings
from pathlib import Path
from tkinter import colorchooser, filedialog, messagebox, simpledialog, ttk
from typing import NamedTuple

import matplotlib

matplotlib.use("TkAgg")
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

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
ESCALAS = ("Ajustar al ancho", "Ajustar a la ventana", "Tamaño real (100 %)")
TABLA = ("m_max", "mr", "hci", "mr_mmax", "s_estrella", "sfd3", "pico_dmdh", "area", "chi_i")
DIRECCIONES = {"OP": "Out of plane (OP)", "IP": "In plane (IP)"}
SECCIONES = {"mh": "M(H)", "derivada": "dM/dH"}
# Pestañas de indicadores de la sección M(H): (clave, título, ajustes del cálculo, solo pastilla).
# Cada ajuste: (campo de vc.Ajustes, rótulo, ayuda, tipo). Tipo: bool (casilla), (mín, máx, paso) (número) u
# opciones {valor: (rótulo, ayuda, ajustes de esa opción)}: botones de opción, cada uno con sus ajustes debajo.
INDICADORES = (
    ("mr_hci", "Mr y Hci", (
        ("puntos_interseccion", "Puntos de cada ajuste local", "Puntos de la recta en cada intersección con los ejes y en "
                                                        "±Mr/2. Con 2 es la interpolación lineal.", (2, 200, 1)),), False),
    ("alto_campo", "Alto campo", (
        ("las_hmin", "Campo mínimo de la ley de aproximación (Oe)", "Se ajustan los puntos con |H| mayor o "
                                                                    "igual a este valor.", (0, 1e6, 500)),
        ("corregir_pendiente", "Restar la contribución lineal de alto campo",
         "Ajusta M = Ms·signo(H) + χ·H a los puntos de campo alto y resta χ·H a todos los puntos. Cambia M "
         "en todos los cálculos. Desactivado por defecto.", bool),
        ("h_corte", "Campo mínimo de la recta de alto campo (Oe)", "Se ajusta la recta con los puntos de |H| "
                                                                   "mayor o igual a este valor.", (0, 1e6, 500))),
     False),
    ("irr", "Campo de irreversibilidad", (
        ("criterio_irr", "Umbral de ΔM", "", {
            "relativo": ("Proporcional a M(Hmáx)", "Umbral = porcentaje de M(Hmáx).", (
                ("umbral_irr", "Porcentaje de M(Hmáx) (%)", "", (0, 100, 0.1)),)),
            "ruido": ("Proporcional al ruido de ΔM", "Umbral = factor × ruido de ΔM. El ruido es la raíz del valor "
                                                     "cuadrático medio de ΔM en la zona de campo alto.", (
                ("k_irr", "Factor", "", (0, 1000, 0.5)),
                ("h_cerrado_irr", "Campo mínimo para el cálculo del ruido (Oe)",
                 "El ruido se calcula con los puntos de |H| mayor o igual a este campo. 0: 80 % del campo máximo.",
                 (0, 1e6, 500)))),
        }),), False),
    ("area", "Área del ciclo", (), False),
    ("chi", "Susceptibilidad inicial", (
        ("puntos_chi", "Puntos del ajuste", "Primeros puntos del tramo inicial que se usan en la recta.",
         (2, 2000, 1)),), False),
    ("bh", "B(H) y (BH)máx", (), True),
)
DIBUJOS_INDICADOR = {
    "mr_hci": lambda fig, c, p, aj: vc.dibujar_mr_hci(fig, c, p, aj),
    "alto_campo": lambda fig, c, p, aj: vc.dibujar_ley(fig, c, aj),
    "irr": lambda fig, c, p, aj: vc.dibujar_irreversibilidad(fig, c, p, aj),
    "area": lambda fig, c, p, aj: vc.dibujar_area(fig, c, p),
    "chi": lambda fig, c, p, aj: vc.dibujar_chi(fig, c, aj),
    "bh": lambda fig, c, p, aj: vc.dibujar_bh_muestra(fig, c),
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


def limites_zoom(lim, centro: float, factor: float):
    """Achica (factor > 1) o agranda el intervalo alrededor de `centro`."""
    a, b = lim
    return centro - (centro - a) / factor, centro + (b - centro) / factor


# ------------------------------------------------------------------- pestaña


class Pestana(ttk.Frame):
    """Una pestaña de análisis: polvo o pastilla."""

    def __init__(self, app: "App", modo: str):
        super().__init__(app.nb)
        self.app, self.modo = app, modo
        self.items: list[Item] = []
        self.aj = vc.Ajustes()
        self.estilo = vc.Estilo()
        self.vista = "ciclo"
        self.ejes: list = []
        self.completos: list = []
        self.arrastre = None
        self.ventana_aspecto = None
        self.anotaciones: list[vc.Anotacion] = []
        self.herramienta: str | None = None  # tipo de anotación que se está agregando
        self.trazando = None  # (ejes, x0, y0, línea de vista previa) mientras se arrastra
        self.ventana_anotaciones = None
        self.con_tabla = False  # última elección al guardar: tabla de parámetros debajo del gráfico
        self.claves_tabla = ["m_max", "mr", "hci", "mr_mmax"]
        self.colores: dict[str, dict[str, str]] = {}  # colores elegidos en cada pestaña de indicador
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
                                                  "ms", "panel", "variable")}
        campos = [("nombre", "Etiqueta en el gráfico", 22), ("masa", "Masa (mg)", 8)]
        if self.modo == "pastilla":
            campos += [("diametro", "Diámetro (mm)", 8), ("espesor", "Espesor (mm)", 8)]
        campos += [("ms", "Ms teórica (emu/g)", 8), ("panel", "Panel", 5),
                   ("variable", "Valor para comparar", 8)]
        ayudas = {
            "masa": "Masa de la muestra. Sin masa, M queda en emu.",
            "ms": "Para comparar con M(Hmáx), que es lo que hoy se usa como Ms. Vacío = no se compara.",
            "panel": "En qué panel se dibuja. Mismo número = mismo panel.",
            "variable": "Un número tuyo para cada muestra (temperatura del tratamiento, tiempo, "
                        "composición…). En «Comparar muestras» se pueden graficar los parámetros "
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
        b = ttk.Button(fila, text="Copiar a todas", command=self.copiar_a_todas)
        b.pack(side=tk.LEFT)
        Ayuda(b, "Copia a todas las muestras de la pestaña el diámetro, el espesor y la Ms teórica de la "
                 "elegida. La masa no.")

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
        cb = ttk.Combobox(g, textvariable=self.var_seccion, values=tuple(SECCIONES.values()), state="readonly",
                          width=10)
        cb.pack(side=tk.LEFT)
        cb.bind("<<ComboboxSelected>>", lambda e: self.cambiar_seccion())
        g = self._grupo(f1, "Gráfico")
        for texto, orden, ayuda in (
                ("Aspecto…", self.aspecto, "Letras, líneas, símbolos, filas y columnas de paneles, relación de "
                                            "aspecto y tamaño de la imagen guardada."),
                ("Anotaciones…", self.ver_anotaciones, "Texto, flechas, rectángulos, elipses y líneas sobre "
                                                         "el gráfico."),
                ("Guardar gráfico…", self.guardar_grafico, "PNG con lo que se ve (si hay zoom, esa zona), con "
                                                             "tabla de parámetros optativa.")):
            b = ttk.Button(g, text=texto, command=orden)
            b.pack(side=tk.LEFT, padx=(4, 0))
            Ayuda(b, ayuda)
        g = self._grupo(f1, "Resultados")
        for texto, orden in (("¿Cómo se hizo?", self.ver_como), ("Exportar (carpeta)…", self.exportar)):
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
            nombre = vc.NOMBRES[k].split(",")[-1].strip() if "," in vc.NOMBRES[k] else vc.NOMBRES[k]
            self.tabla.heading(k, text=nombre)
            self.tabla.column(k, width=95, anchor=tk.CENTER)
        barra = ttk.Scrollbar(marco, orient=tk.HORIZONTAL, command=self.tabla.xview)
        self.tabla.configure(xscrollcommand=barra.set)
        barra.pack(side=tk.BOTTOM, fill=tk.X)
        self.tabla.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

        # Pestañas de la sección: la de todas las muestras y las de cada indicador.
        self.nb_sec = ttk.Notebook(vertical)
        vertical.add(self.nb_sec, weight=1)
        vertical.add(marco, weight=0)
        pg = self.pagina_ciclos = ttk.Frame(self.nb_sec)
        self.nb_sec.add(pg, text="Ciclos")
        ttk.Label(pg, foreground="#555", padding=(6, 1), text=(
            "Rueda: zoom   ·   Ctrl + rueda: solo vertical   ·   Mayús + rueda: solo horizontal   ·   "
            "Arrastrar: mover   ·   Doble clic: vista completa de ese panel")).pack(side=tk.BOTTOM, fill=tk.X)
        abajo = ttk.Frame(pg, padding=(6, 1))
        abajo.pack(side=tk.BOTTOM, fill=tk.X)
        ttk.Label(abajo, text="Escala de visualización").pack(side=tk.LEFT)
        self.var_escala = tk.StringVar(value=ESCALAS[0])
        cb = ttk.Combobox(abajo, textvariable=self.var_escala, values=ESCALAS, state="readonly", width=20)
        cb.pack(side=tk.LEFT, padx=4)
        cb.bind("<<ComboboxSelected>>", lambda e: self.dibujar())
        self.texto_tamano = ttk.Label(abajo, foreground="#555")
        self.texto_tamano.pack(side=tk.LEFT, padx=8)
        self.var_aplicado = tk.BooleanVar(value=False)
        self.casilla_aplicado = ttk.Checkbutton(abajo, text="Graficar contra el campo aplicado (sin corregir)",
                                                variable=self.var_aplicado, command=self.cambiar_seccion)
        if self.modo == "pastilla":
            self.casilla_aplicado.pack(side=tk.RIGHT)
        self.barra_derivada = ttk.Frame(abajo)  # solo en la sección dM/dH
        self.vars_derivada = {}
        for campo, rotulo, ayuda in (
                ("ventana_sg", "Suavizado Savitzky–Golay: ventana (puntos)", "0: sin suavizar."),
                ("orden_sg", "Grado del polinomio", "Grado del polinomio del suavizado.")):
            r = ttk.Label(self.barra_derivada, text=rotulo)
            r.pack(side=tk.LEFT, padx=(8, 2))
            Ayuda(r, ayuda)
            var = tk.StringVar(value=f"{getattr(self.aj, campo):g}")
            e = ttk.Spinbox(self.barra_derivada, textvariable=var, from_=0, to=501, increment=1, width=5,
                            command=self._aplicar_derivada)
            e.pack(side=tk.LEFT)
            e.bind("<Return>", lambda ev: self._aplicar_derivada())
            self.vars_derivada[campo] = var
        # El gráfico se ve como se guarda (mismo tamaño en cm), con la escala de pantalla elegida.
        marco = ttk.Frame(pg)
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
        self.winfo_toplevel().bind("<Escape>", self._cancelar_anotacion, add="+")
        self.ventana_fig = self.fondo.create_window(0, 0, window=self.canvas.get_tk_widget(), anchor=tk.NW)
        self._tamano_fondo, self._redibujo = None, None
        self.fondo.bind("<Configure>", self._cambio_tamano)
        for evento, orden in (("button_press_event", self.apretar), ("motion_notify_event", self.arrastrar),
                              ("button_release_event", self.soltar), ("scroll_event", self.rueda)):
            self.canvas.mpl_connect(evento, orden)

        self.indicadores: dict[str, PestanaIndicador] = {}
        for clave, titulo, campos, solo_pastilla in INDICADORES:
            if solo_pastilla and self.modo != "pastilla":
                continue
            pi = PestanaIndicador(self.nb_sec, self, clave, campos)
            self.nb_sec.add(pi, text=titulo)
            self.indicadores[clave] = pi
        self._dibujo_pendiente = False
        self.nb_sec.bind("<<NotebookTabChanged>>", lambda e: self._cambio_pestana())

    def _cambio_pestana(self):
        if self.nb_sec.select() == str(self.pagina_ciclos):
            if self._dibujo_pendiente:
                self.dibujar()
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
        pi = self.indicador_activo()
        if pi is not None:
            pi.refrescar()

    def cambiar_seccion(self):
        """Sección M(H): ciclos (campo interno o aplicado) y pestañas de indicadores. Sección dM/dH:
        derivadas, con los ajustes del suavizado."""
        seccion = next(k for k, v in SECCIONES.items() if v == self.var_seccion.get())
        if seccion == "derivada":
            self.vista = "derivada"
            for pi in self.indicadores.values():
                self.nb_sec.hide(pi)
            self.nb_sec.tab(self.pagina_ciclos, text="Derivadas")
            self.casilla_aplicado.pack_forget()
            self.barra_derivada.pack(side=tk.RIGHT)
        else:
            self.vista = "aplicado" if self.var_aplicado.get() else "ciclo"
            for pi in self.indicadores.values():
                self.nb_sec.add(pi)
            self.nb_sec.tab(self.pagina_ciclos, text="Ciclos")
            self.barra_derivada.pack_forget()
            if self.modo == "pastilla":
                self.casilla_aplicado.pack(side=tk.RIGHT)
        self.nb_sec.select(self.pagina_ciclos)
        self.completos = []
        self.dibujar()

    def cambiar_ajuste(self, **cambios):
        """Cambia ajustes del cálculo (valen para todas las muestras de la pestaña) y recalcula."""
        nuevo = self.aj._replace(**cambios)
        if nuevo != self.aj:
            self.aj = nuevo
            self.refrescar()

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
        self.anotaciones = [a._replace(panel=nuevo[a.panel]) for a in self.anotaciones if a.panel in nuevo]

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
                   "espesor": mu.espesor_mm, "direccion": DIRECCIONES[mu.direccion], "ms": mu.ms_teorica,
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
            direccion=next((k for k, d in DIRECCIONES.items() if d == self.vars["direccion"].get()), "OP"),
            ms_teorica=v["ms"])
        panel = int(v["panel"]) if v["panel"] and v["panel"] >= 1 else it.panel
        self.items[i] = it._replace(muestra=mu, nombre=self.vars["nombre"].get() or it.nombre, panel=panel,
                                    variable=v["variable"])
        self.refrescar()

    def copiar_a_todas(self):
        """Pone en todas las muestras el diámetro, el espesor y la Ms teórica de la elegida (no la masa)."""
        i = self.elegido
        if i is None:
            return
        self.aplicar_muestra()
        ref = self.items[i].muestra
        self.items = [it._replace(muestra=it.muestra._replace(
            diametro_mm=ref.diametro_mm, espesor_mm=ref.espesor_mm, ms_teorica=ref.ms_teorica))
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

    def _vista_actual(self):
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
        ancho, alto = vc.tamano_figura(self.series() if self.items else [], self.estilo)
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

    def dibujar(self):
        fig = self.canvas.figure
        if self.nb_sec.select() != str(self.pagina_ciclos):  # se dibuja al volver a esa pestaña
            self._dibujo_pendiente = True
            return
        self._dibujo_pendiente = False
        if not self.ajustar_tamano():
            return
        if not self.items:
            fig.clear()
            self.ejes, self.completos = [], []
            self.canvas.draw_idle()
            return
        antes = self._vista_actual()
        try:
            self.ejes = vc.dibujar_paneles(fig, self.series(), self.vista, self.estilo, self.anotaciones)
        except ValueError as e:  # p. ej. una fórmula mal escrita en un título
            self.app.estado(f"No se pudo dibujar: {e}", True)
            return
        self.completos = [(ax.get_xlim(), ax.get_ylim()) for ax in self.ejes]
        if len(antes) == len(self.ejes):
            for ax, lim in zip(self.ejes, antes):
                if lim:
                    ax.set_xlim(lim[0])
                    ax.set_ylim(lim[1])
        self.canvas.draw_idle()

    def _llenar_tabla(self):
        t = self.tabla
        t.delete(*t.get_children())
        claves = t["columns"][1:]
        for i, it in enumerate(self.items):
            c, p = self.calcular(it)
            t.insert("", tk.END, iid=str(i), text=it.nombre, tags=(f"c{i}",),
                     values=(c.unidad,) + tuple(_fmt(p.get(k, math.nan)) for k in claves))
            t.tag_configure(f"c{i}", foreground=it.color)

    def rueda(self, ev):
        ax = ev.inaxes
        if ax is None or ax not in self.ejes:
            return
        factor = FACTOR_ZOOM if ev.button == "up" else 1 / FACTOR_ZOOM
        estado = ev.guiEvent.state if ev.guiEvent is not None else 0
        if not estado & 0x1:  # sin Mayús: también vertical
            ax.set_ylim(limites_zoom(ax.get_ylim(), ev.ydata, factor))
        if not estado & 0x4:  # sin Ctrl: también horizontal
            ax.set_xlim(limites_zoom(ax.get_xlim(), ev.xdata, factor))
        self.canvas.draw_idle()

    def paneles_en_orden(self) -> list[int]:
        """Números de panel en el orden de los ejes dibujados."""
        return sorted({it.panel for it in self.items}) or [1]

    def elegir_herramienta(self, tipo: str | None):
        """Empieza a agregar una anotación del tipo dado (None: cancelar)."""
        self.herramienta = tipo
        self.canvas.get_tk_widget().configure(cursor="crosshair" if tipo else "")
        if tipo:
            self.app.estado(f"{tipo.capitalize()}: {INDICACION_ANOTACION[tipo]} Esc: cancelar.")
        else:
            self.app.estado("")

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
            panel = self.paneles_en_orden()[self.ejes.index(ax)]
            if self.herramienta == "texto":
                texto = simpledialog.askstring("Texto", "Texto de la anotación:", parent=self)
                if texto:
                    self._agregar_anotacion(vc.Anotacion("texto", self.vista, panel, ev.xdata, ev.ydata,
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
        mx = (ev.x - x0) / caja.width * (xl[1] - xl[0])
        my = (ev.y - y0) / caja.height * (yl[1] - yl[0])
        ax.set_xlim(xl[0] - mx, xl[1] - mx)
        ax.set_ylim(yl[0] - my, yl[1] - my)
        self.canvas.draw_idle()

    def soltar(self, ev):
        self.arrastre = None
        if not self.trazando or ev.x is None:
            return
        ax, x0, y0, previa = self.trazando
        self.trazando = None
        previa.remove()
        x1, y1 = ax.transData.inverted().transform((ev.x, ev.y))
        panel = self.paneles_en_orden()[self.ejes.index(ax)]
        texto = ""
        if self.herramienta == "flecha":
            texto = simpledialog.askstring("Flecha", "Texto de la flecha (puede quedar vacío):", parent=self)
            if texto is None:
                self._cancelar_anotacion()
                return
        self._agregar_anotacion(vc.Anotacion(self.herramienta, self.vista, panel, x0, y0, float(x1), float(y1),
                                             texto=texto))

    def ver_anotaciones(self):
        if self.ventana_anotaciones is None:
            self.ventana_anotaciones = VentanaAnotaciones(self)
        self.ventana_anotaciones.lift()

    def aspecto(self):
        if self.ventana_aspecto is None:
            self.ventana_aspecto = VentanaAspecto(self)
        self.ventana_aspecto.lift()

    def tabla_imagen(self) -> vc.TablaImagen | None:
        """Tabla de parámetros para la imagen, según la última elección (None: sin tabla)."""
        if not self.con_tabla or not self.claves_tabla or not self.items:
            return None
        calc = [self.calcular(it) for it in self.items]
        return vc.tabla_imagen([it.nombre for it in self.items], [p for _, p in calc],
                               [c.unidad for c, _ in calc], [it.color for it in self.items], self.claves_tabla)

    def guardar_grafico(self):
        if not self.items:
            return
        if not VentanaGuardarGrafico(self).aceptado:
            return
        ruta = guardado.pedir_archivo(self, self.items[0].med.ruta, f"{self.modo}_{self.vista}", ".png",
                                      "Guardar gráfico")
        if ruta:
            vc.guardar_figura(ruta, self.series(), self.vista, self.estilo, self._vista_actual(),
                              self.anotaciones, self.tabla_imagen())
            self.app.estado(f"Gráfico guardado: {ruta}")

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

    # -------------------------------------------------------------- exportar

    def resultados(self):
        """[(nombre, unidad, parámetros, valor propio)] de todas las muestras."""
        return [(it.nombre, self.calcular(it)[0].unidad, self.calcular(it)[1], it.variable) for it in self.items]

    def exportar(self):
        if not self.items:
            return
        carpeta = guardado.pedir_carpeta(self, self.items[0].med.ruta, "_VSM")
        if carpeta is None:
            return
        carpeta.mkdir(parents=True)
        res = self.resultados()
        filas = vc.filas_parametros([r[0] for r in res], [r[2] for r in res], [r[1] for r in res])
        with open(carpeta / "parametros.csv", "w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=list(filas[0]), delimiter=";")
            w.writeheader()
            w.writerows(filas)
        textos = []
        for it in self.items:
            c, p = self.calcular(it)
            (carpeta / f"{it.nombre}_corregido.txt").write_text(vc.texto_curvas(c), encoding="utf-8")
            textos.append(mt.documento(f"¿Cómo se hizo? — {it.nombre}",
                                       mt.pasos_vsm(it.nombre, it.med, it.muestra, c, p, self.aj)))
        mt.guardar("\n\n".join(textos), carpeta / "metodologia.txt")
        vc.guardar_figura(carpeta / f"grafico_{self.vista}.png", self.series(), self.vista, self.estilo,
                          self._vista_actual(), self.anotaciones, self.tabla_imagen())
        self.app.estado(f"Exportado en {carpeta}")

    # --------------------------------------------------------- guardar análisis

    def estado_guardable(self) -> dict:
        return {"modo": self.modo, "ajustes": self.aj._asdict(), "estilo": self.estilo._asdict(),
                "vista": self.vista, "anotaciones": [a._asdict() for a in self.anotaciones],
                "con_tabla": self.con_tabla, "claves_tabla": self.claves_tabla, "colores": self.colores,
                "items": [{"archivo": Path(it.med.ruta).name, "ruta": it.med.ruta,
                           "muestra": it.muestra._asdict(), "nombre": it.nombre, "color": it.color,
                           "panel": it.panel, "variable": it.variable} for it in self.items]}

    def restaurar(self, d: dict, archivos: dict[str, bytes]):
        ajustes = dict(d["ajustes"])
        if "puntos_cruce" in ajustes:  # análisis guardados con el nombre anterior
            ajustes["puntos_interseccion"] = ajustes.pop("puntos_cruce")
        self.aj = vc.Ajustes(**{k: v for k, v in ajustes.items() if k in vc.Ajustes._fields})
        for campo, var in self.vars_derivada.items():
            var.set(f"{getattr(self.aj, campo):g}")
        self.estilo = vc.Estilo(**{k: v for k, v in d["estilo"].items() if k in vc.Estilo._fields})
        vista = d.get("vista", "ciclo")
        self.var_seccion.set(SECCIONES["derivada" if vista == "derivada" else "mh"])
        self.var_aplicado.set(vista == "aplicado")
        self.con_tabla = d.get("con_tabla", False)
        self.colores = d.get("colores", {})
        self.claves_tabla = [k for k in d.get("claves_tabla", self.claves_tabla) if k in vc.NOMBRES]
        self.anotaciones = [vc.Anotacion(**{k: v for k, v in a.items() if k in vc.Anotacion._fields})
                            for a in d.get("anotaciones", [])]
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
        filas = [("H_[máx]", p["h_max"], "Oe"), ("M(H_[máx])", p["m_max"], u),
                 ("M_[s] teórica", p["ms_teorica"], "emu/g"), ("M(H_[máx]) / M_[s] teórica", p["m_rel"], "")]
        if c.chi_alto is not None:
            filas += [("χ de la recta restada", c.chi_alto, f"{u}/Oe"), ("M_[s] de la recta", c.ms_alto, u)]
        unidades = {"Ms": u, "a": "Oe", "b": "Oe^[2]", "chi": f"{u}/Oe"}
        simbolos = {"Ms": "M_[s]", "a": "a", "b": "b", "chi": "χ"}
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
        if aj.criterio_irr == "ruido":
            filas = [(f"Ruido de ΔM (|H| ≥ {_fmt(ir.h_cerrado)} Oe)", ir.sigma, u),
                     (f"Umbral ({_fmt(aj.k_irr)} × ruido)", ir.umbral_ruido, u)]
            hp, hn = ir.ruido
        else:
            filas = [(f"Umbral ({_fmt(aj.umbral_irr)} % de M(H_[máx]))", ir.umbral_relativo, u)]
            hp, hn = ir.relativo
        return filas + [("H_[irr]^[+]", hp, "Oe"), ("H_[irr]^[−]", hn, "Oe"), ("H_[irr]", p["h_irr"], "Oe")]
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
    if clave == "bh":
        pe = vc.producto_energia(c)
        filas = [("Dirección del campo", DIRECCIONES[mu.direccion], ""), ("N", p["N"], ""),
                 ("Volumen", c.volumen if c.volumen else math.nan, "cm³"), ("Densidad", p["densidad"], "g/cm³"),
                 ("H_[c] (B = 0)", p["hc_b"], "Oe"), ("(BH)_[máx]", p["bhmax"], "MGOe")]
        if pe:
            filas += [("H en el (BH)_[máx]", pe[2], "Oe"), ("B en el (BH)_[máx]", pe[3], "G")]
        return filas
    return []


class PestanaIndicador(ttk.Frame):
    """Pestaña de un indicador de la sección: gráfico de la muestra elegida (con zoom), ajustes del
    cálculo (se aplican al cambiarlos), resultados y método."""

    def __init__(self, nb: ttk.Notebook, pestana: Pestana, clave: str, campos: tuple):
        super().__init__(nb)
        self.pestana, self.clave = pestana, clave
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
        if campos:
            g = ttk.LabelFrame(der, text="Cálculo (todas las muestras de la pestaña)", padding=6)
            g.pack(fill=tk.X, pady=(0, 6))
            self._fila = 0
            self._armar_campos(g, campos, 0)
        columna = self._columna = ttk.PanedWindow(der, orient=tk.VERTICAL)
        columna.pack(fill=tk.BOTH, expand=True)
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
        ttk.Label(izq, foreground="#555", padding=(6, 1), text=(
            "Rueda: zoom   ·   Ctrl + rueda: solo vertical   ·   Mayús + rueda: solo horizontal   ·   "
            "Arrastrar: mover   ·   Doble clic: vista completa")).pack(side=tk.BOTTOM, fill=tk.X)
        b = ttk.Button(izq, text="Colores…", command=self.ventana_colores)
        b.pack(side=tk.BOTTOM, anchor=tk.E, padx=6)
        Ayuda(b, "Color de cada curva de este gráfico (vale para todas las muestras de la pestaña).")
        self.fig = Figure(facecolor="white")
        self.canvas = FigureCanvasTkAgg(self.fig, master=izq)
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        for evento, orden in (("button_press_event", self.apretar), ("motion_notify_event", self.arrastrar),
                              ("button_release_event", lambda ev: setattr(self, "arrastre", None)),
                              ("scroll_event", self.rueda)):
            self.canvas.mpl_connect(evento, orden)
        self.canvas.get_tk_widget().bind("<Configure>", lambda ev: self.after_idle(self._acomodar), add="+")
        self.completos: list = []
        self.arrastre = None
        self.muestra = None  # id de la medición dibujada
        self._divisores_puestos = False
        division.bind("<Configure>", self._poner_divisores, add="+")
        self.con_zoom = False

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
        self._columna.sashpos(0, self._columna.winfo_height() // 2)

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
            self.fig.clear()
            self.canvas.draw_idle()
            self.texto.configure(state=tk.DISABLED)
            return
        it = pe.items[i]
        c, p = pe.calcular(it)
        self.rotulo.configure(text=f"Muestra: {it.nombre}")
        misma = self.muestra == id(it.med)
        antes = [(ax.get_xlim(), ax.get_ylim()) for ax in self.fig.axes]
        DIBUJOS_INDICADOR[self.clave](self.fig, c, p, pe.aj)
        self._pintar()
        self._acomodar(dibujar=False)
        self.completos = [(ax.get_xlim(), ax.get_ylim()) for ax in self.fig.axes]
        if misma and self.con_zoom and len(antes) == len(self.fig.axes):
            for ax, (xl, yl) in zip(self.fig.axes, antes):
                ax.set_xlim(xl)
                ax.set_ylim(yl)
        else:
            self.con_zoom = False
        self.muestra = id(it.med)
        self.canvas.draw_idle()
        self.tabla.insert(tk.END, "Parámetro\tValor\tUnidad\n", "titulo")
        for nombre, valor, unidad in valores_indicador(self.clave, c, p, pe.aj, it.muestra):
            mt.escribir(self.tabla, f"{nombre}\t{_fmt(valor)}\t{unidad}\n")
        self.tabla.configure(state=tk.DISABLED)
        mt.escribir(self.texto, mt.metodo_pestana(self.clave, c, p, pe.aj))
        self.texto.configure(state=tk.DISABLED)

    def elementos(self) -> dict[str, str]:
        """Elementos del gráfico que se pueden recolorear: nombre (gid o leyenda) → color actual."""
        hallados = {}
        for ax in self.fig.axes:
            for a in ax.get_children():
                nombre = _nombre_elemento(a)
                if not nombre or nombre.startswith("_") or nombre in hallados:
                    continue
                color = _color_de(a)
                if color:
                    hallados[nombre] = color
        return hallados

    def _pintar(self):
        """Aplica los colores elegidos por el usuario y rehace las leyendas con esos colores."""
        colores = self.pestana.colores.get(self.clave, {})
        if not colores:
            return
        for ax in self.fig.axes:
            for a in ax.get_children():
                nombre = _nombre_elemento(a)
                if nombre in colores:
                    _poner_color(a, colores[nombre])
            ley = ax.get_legend()
            if ley is not None:
                ax.legend(frameon=False, fontsize=ley.texts[0].get_fontsize() if ley.texts else 9, loc=ley._loc)

    def ventana_colores(self):
        VentanaColores(self)

    def _acomodar(self, dibujar: bool = True):
        """Márgenes para el tamaño actual de la figura."""
        if not self.fig.axes:
            return
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.fig.tight_layout()
        if dibujar:
            self.canvas.draw_idle()

    def rueda(self, ev):
        ax = ev.inaxes
        if ax is None:
            return
        factor = FACTOR_ZOOM if ev.button == "up" else 1 / FACTOR_ZOOM
        estado = ev.guiEvent.state if ev.guiEvent is not None else 0
        if not estado & 0x1:
            ax.set_ylim(limites_zoom(ax.get_ylim(), ev.ydata, factor))
        if not estado & 0x4:
            ax.set_xlim(limites_zoom(ax.get_xlim(), ev.xdata, factor))
        self.con_zoom = True
        self.canvas.draw_idle()

    def apretar(self, ev):
        ax = ev.inaxes
        if ax is None or ev.button != 1:
            return
        if ev.dblclick:
            k = self.fig.axes.index(ax)
            if k < len(self.completos):
                ax.set_xlim(self.completos[k][0])
                ax.set_ylim(self.completos[k][1])
            self.canvas.draw_idle()
            self.arrastre = None
        else:
            self.arrastre = (ax, ev.x, ev.y, ax.get_xlim(), ax.get_ylim())

    def arrastrar(self, ev):
        if self.arrastre is None or ev.x is None:
            return
        ax, x0, y0, xl, yl = self.arrastre
        caja = ax.bbox
        mx = (ev.x - x0) / caja.width * (xl[1] - xl[0])
        my = (ev.y - y0) / caja.height * (yl[1] - yl[0])
        ax.set_xlim(xl[0] - mx, xl[1] - mx)
        ax.set_ylim(yl[0] - my, yl[1] - my)
        self.con_zoom = True
        self.canvas.draw_idle()


def _nombre_elemento(a) -> str | None:
    """Nombre con que se recolorea un elemento: su gid o, si no tiene, su texto de leyenda."""
    from matplotlib.axis import Axis
    if isinstance(a, Axis):
        return None
    nombre = a.get_gid() or (a.get_label() if hasattr(a, "get_label") else None)
    return nombre if isinstance(nombre, str) else None


def _color_de(a) -> str | None:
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


def _poner_color(a, color: str):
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


class VentanaColores(tk.Toplevel):
    """Color de cada elemento del gráfico de una pestaña de indicador. Se aplica al elegirlo."""

    def __init__(self, pi: PestanaIndicador):
        super().__init__(pi)
        self.pi = pi
        self.title("Colores")
        self.transient(pi.winfo_toplevel())
        self.resizable(False, False)
        f = ttk.Frame(self, padding=10)
        f.pack(fill=tk.BOTH)
        propios = pi.pestana.colores.setdefault(pi.clave, {})
        for i, (nombre, actual) in enumerate(pi.elementos().items()):
            ttk.Label(f, text=nombre).grid(row=i, column=0, sticky=tk.W, padx=(0, 10), pady=2)
            var = tk.StringVar(value=propios.get(nombre, actual))
            selector_color(f, var).grid(row=i, column=1, sticky=tk.W)
            var.trace_add("write", lambda *_, n=nombre, v=var: self.cambiar(n, v.get()))
        fila = ttk.Frame(f)
        fila.grid(row=100, column=0, columnspan=2, sticky=tk.E, pady=(10, 0))
        ttk.Button(fila, text="Restablecer colores predeterminados", command=self.restablecer).pack(side=tk.LEFT)
        ttk.Button(fila, text="Cerrar", command=self.destroy).pack(side=tk.LEFT, padx=(6, 0))

    def cambiar(self, nombre: str, color: str):
        self.pi.pestana.colores.setdefault(self.pi.clave, {})[nombre] = color
        self.pi.refrescar()

    def restablecer(self):
        self.pi.pestana.colores.pop(self.pi.clave, None)
        self.pi.refrescar()
        self.destroy()
        VentanaColores(self.pi)


# (campo de vc.Estilo, rótulo, tipo): None = casilla; str = texto; "color" = selector de color;
# tupla de textos = lista; (mín, máx, paso) = número; (mín, máx, paso, True) = número optativo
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
)
COLUMNAS_ASPECTO = ((0, 1), (2, 3), (4, 5, 6))  # qué secciones van en cada columna de la ventana
OPTATIVOS = {campo for _, campos in ASPECTO for campo, _, op in campos if isinstance(op, tuple) and op[-1] is True}


class VentanaAspecto(tk.Toplevel):
    """Edita el aspecto de los gráficos de una pestaña; los cambios se ven al instante."""

    def __init__(self, pestana: Pestana):
        super().__init__(pestana)
        self.pestana = pestana
        self.title(f"Aspecto del gráfico — {MODOS[pestana.modo]}")
        self.resizable(False, False)
        self.protocol("WM_DELETE_WINDOW", self.cerrar)
        self.vars: dict[str, tk.Variable] = {}
        self._pendiente = None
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
        ttk.Label(columnas[1], foreground="#555", text="Campo vacío: valor automático.").pack(anchor=tk.W)
        ttk.Button(columnas[1], text="Restablecer valores predeterminados",
                   command=self.original).pack(fill=tk.X, pady=6)

    def _seccion(self, padre, titulo, campos):
        f = ttk.LabelFrame(padre, text=titulo, padding=6)
        f.pack(fill=tk.X, pady=4)
        for i, (campo, rotulo, op) in enumerate(campos):
            valor = getattr(self.pestana.estilo, campo)
            if op is None:
                var = tk.BooleanVar(value=valor)
                ttk.Checkbutton(f, text=rotulo, variable=var).grid(row=i, column=0, columnspan=2, sticky=tk.W)
            elif op == "color":
                var = tk.StringVar(value=valor)
                ttk.Label(f, text=rotulo).grid(row=i, column=0, sticky=tk.W, padx=(0, 8), pady=1)
                selector_color(f, var, de_la_muestra=True).grid(row=i, column=1, sticky=tk.E)
            else:
                var = tk.StringVar(value=valor if isinstance(valor, str) else
                                   "" if campo in OPTATIVOS and not valor else f"{valor:g}")
                ttk.Label(f, text=rotulo).grid(row=i, column=0, sticky=tk.W, padx=(0, 8), pady=1)
                if op is str:
                    w = ttk.Entry(f, textvariable=var, width=18)
                elif isinstance(op[0], str):
                    w = ttk.Combobox(f, textvariable=var, values=op, state="readonly", width=13)
                else:
                    w = ttk.Spinbox(f, textvariable=var, from_=op[0], to=op[1], increment=op[2], width=7)
                w.grid(row=i, column=1, sticky=tk.E)
            var.trace_add("write", lambda *_: self.programar())
            self.vars[campo] = var

    def programar(self):
        if self._pendiente is not None:
            self.after_cancel(self._pendiente)
        self._pendiente = self.after(250, self.aplicar)

    def aplicar(self):
        self._pendiente = None
        cambios = {}
        for _, campos in ASPECTO:
            for campo, _, op in campos:
                v = self.vars[campo].get()
                if op is None or op is str or op == "color" or isinstance(op[0], str):
                    cambios[campo] = v
                    continue
                if campo in OPTATIVOS and not v.strip():
                    cambios[campo] = 0.0
                    continue
                n = _num(v)
                if n is not None and op[0] <= n <= op[1]:
                    cambios[campo] = int(n) if campo in ("ppp", "filas", "columnas") else n
        self.pestana.estilo = self.pestana.estilo._replace(**cambios)
        self.pestana.dibujar()

    def original(self):
        self.pestana.estilo = vc.Estilo()
        for campo, var in self.vars.items():
            valor = getattr(self.pestana.estilo, campo)
            var.set(valor if isinstance(valor, (str, bool)) else
                    "" if campo in OPTATIVOS and not valor else f"{valor:g}")

    def cerrar(self):
        if self._pendiente is not None:
            self.after_cancel(self._pendiente)
            self.aplicar()
        self.pestana.ventana_aspecto = None
        self.destroy()


# ------------------------------------------------------- comparar muestras


class VentanaGuardarGrafico(tk.Toplevel):
    """Antes de guardar: tabla de parámetros debajo del gráfico (sí o no) y qué parámetros lleva.
    Recuerda la elección en la pestaña. Modal: `aceptado` dice si se siguió con «Guardar…»."""

    def __init__(self, pestana: Pestana):
        super().__init__(pestana)
        self.pestana, self.aceptado = pestana, False
        self.title("Guardar gráfico")
        self.resizable(False, True)
        self.transient(pestana.winfo_toplevel())
        f = ttk.Frame(self, padding=10)
        f.pack(fill=tk.BOTH, expand=True)
        self.var_tabla = tk.BooleanVar(value=pestana.con_tabla)
        ttk.Checkbutton(f, text="Agregar una tabla de parámetros debajo del gráfico", variable=self.var_tabla,
                        command=self._habilitar).pack(anchor=tk.W)
        ttk.Label(f, text="Parámetros de la tabla (una columna cada uno, en el orden de la lista):").pack(
            anchor=tk.W, pady=(8, 2))
        marco = ttk.Frame(f)
        marco.pack(fill=tk.BOTH, expand=True)
        self.claves = [k for k, _, _ in vc.PARAMETROS
                       if pestana.modo == "pastilla" or k not in vc.SOLO_PASTILLA]
        self.lista = tk.Listbox(marco, selectmode=tk.MULTIPLE, height=14, width=52, exportselection=False)
        for k in self.claves:
            self.lista.insert(tk.END, vc.NOMBRES[k])
            if k in pestana.claves_tabla:
                self.lista.selection_set(self.claves.index(k))
        barra = ttk.Scrollbar(marco, orient=tk.VERTICAL, command=self.lista.yview)
        self.lista.configure(yscrollcommand=barra.set)
        self.lista.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        barra.pack(side=tk.LEFT, fill=tk.Y)
        fila = ttk.Frame(f)
        fila.pack(fill=tk.X, pady=(6, 0))
        self.botones_lista = [ttk.Button(fila, text="Seleccionar todos",
                                         command=lambda: self.lista.selection_set(0, tk.END)),
                              ttk.Button(fila, text="Quitar la selección",
                                         command=lambda: self.lista.selection_clear(0, tk.END))]
        for b in self.botones_lista:
            b.pack(side=tk.LEFT, padx=(0, 4))
        fila = ttk.Frame(f)
        fila.pack(fill=tk.X, pady=(10, 0))
        ttk.Button(fila, text="Cancelar", command=self.destroy).pack(side=tk.RIGHT)
        ttk.Button(fila, text="Guardar…", command=self.aceptar).pack(side=tk.RIGHT, padx=4)
        self._habilitar()
        self.grab_set()
        self.wait_window()

    def _habilitar(self):
        estado = tk.NORMAL if self.var_tabla.get() else tk.DISABLED
        self.lista.configure(state=estado)
        for b in self.botones_lista:
            b.configure(state=estado)

    def aceptar(self):
        self.lista.configure(state=tk.NORMAL)
        elegidos = [self.claves[i] for i in self.lista.curselection()]
        if self.var_tabla.get() and not elegidos:
            messagebox.showerror("Guardar gráfico", "Elegí al menos un parámetro para la tabla.", parent=self)
            return
        self.pestana.con_tabla = self.var_tabla.get()
        if elegidos:
            self.pestana.claves_tabla = elegidos
        self.aceptado = True
        self.destroy()


class VentanaAnotaciones(tk.Toplevel):
    """Agrega, edita y elimina las anotaciones del gráfico de una pestaña."""

    CAMPOS = (("texto", "Texto"), ("tam", "Tamaño de letra (pt)"), ("ancho", "Grosor de línea (pt)"),
              ("x0", "Inicio, x"), ("y0", "Inicio, y"), ("x1", "Fin, x"), ("y1", "Fin, y"))

    def __init__(self, pestana: Pestana):
        super().__init__(pestana)
        self.pestana = pestana
        self.title(f"Anotaciones — {MODOS[pestana.modo]}")
        self.protocol("WM_DELETE_WINDOW", self.cerrar)
        f = ttk.Frame(self, padding=8)
        f.pack(fill=tk.BOTH, expand=True)
        fila = ttk.Frame(f)
        fila.pack(fill=tk.X)
        ttk.Label(fila, text="Agregar").pack(side=tk.LEFT, padx=(0, 6))
        for tipo in vc.TIPOS_ANOTACION:
            b = ttk.Button(fila, text=tipo.capitalize(), command=lambda t=tipo: pestana.elegir_herramienta(t))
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
                              values=(vc.VISTAS.get(a.vista, a.vista), a.panel, a.texto))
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
    """Parámetros de todas las muestras abiertas, en tabla y graficados unos contra otros."""

    def __init__(self, app: "App"):
        super().__init__(app.nb)
        self.app = app
        arriba = ttk.Frame(self, padding=6)
        arriba.pack(side=tk.TOP, fill=tk.X)
        ttk.Label(arriba, text="Eje horizontal").pack(side=tk.LEFT)
        self.var_x = tk.StringVar(value="Muestra (en orden)")
        self.combo_x = ttk.Combobox(arriba, textvariable=self.var_x, state="readonly", width=40)
        self.combo_x.pack(side=tk.LEFT, padx=4)
        ttk.Label(arriba, text="Nombre del valor propio").pack(side=tk.LEFT, padx=(12, 2))
        self.var_nombre_variable = tk.StringVar(value="Valor propio")
        ttk.Entry(arriba, textvariable=self.var_nombre_variable, width=20).pack(side=tk.LEFT)
        ttk.Button(arriba, text="Graficar", command=self.graficar).pack(side=tk.LEFT, padx=8)
        ttk.Button(arriba, text="Exportar tabla (CSV)…", command=self.exportar).pack(side=tk.LEFT)
        ttk.Label(arriba, foreground="#555", text="  Eje vertical: elegí uno o más parámetros en la lista "
                                                    "(Ctrl + clic). Uno por panel.").pack(side=tk.LEFT)
        cuerpo = ttk.Frame(self)
        cuerpo.pack(fill=tk.BOTH, expand=True)
        self.lista_y = tk.Listbox(cuerpo, selectmode=tk.EXTENDED, width=48, exportselection=False)
        for k, nombre, _ in vc.PARAMETROS:
            self.lista_y.insert(tk.END, nombre)
        self.lista_y.pack(side=tk.LEFT, fill=tk.Y, padx=6)
        der = ttk.Frame(cuerpo)
        der.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.canvas = FigureCanvasTkAgg(Figure(), master=der)
        NavigationToolbar2Tk(self.canvas, der).update()
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        marco = ttk.Frame(self)
        marco.pack(side=tk.BOTTOM, fill=tk.X)
        self.tabla = ttk.Treeview(marco, columns=("pestana", "u", "var") + tuple(k for k, _, _ in vc.PARAMETROS),
                                  show="tree headings", height=7)
        self.tabla.heading("#0", text="Muestra")
        self.tabla.column("#0", width=230)
        for k, texto in (("pestana", "Pestaña"), ("u", "Unidad M"), ("var", "Valor propio")):
            self.tabla.heading(k, text=texto)
            self.tabla.column(k, width=80, anchor=tk.CENTER)
        for k, nombre, _ in vc.PARAMETROS:
            self.tabla.heading(k, text=nombre)
            self.tabla.column(k, width=max(90, 7 * len(nombre)), anchor=tk.CENTER)
        barra = ttk.Scrollbar(marco, orient=tk.HORIZONTAL, command=self.tabla.xview)
        self.tabla.configure(xscrollcommand=barra.set)
        barra.pack(side=tk.BOTTOM, fill=tk.X)
        self.tabla.pack(fill=tk.X)

    def filas(self):
        """[(pestaña, nombre, unidad, parámetros, valor propio)] de todas las pestañas abiertas."""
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
        self.combo_x.configure(values=("Muestra (en orden)", self.var_nombre_variable.get())
                               + tuple(n for _, n, _ in vc.PARAMETROS))

    def graficar(self):
        filas = self.filas()
        sel = [vc.PARAMETROS[i] for i in self.lista_y.curselection()]
        fig = self.canvas.figure
        fig.clear()
        if not filas or not sel:
            self.canvas.draw_idle()
            return
        x_nombre = self.var_x.get()
        if x_nombre == "Muestra (en orden)":
            xs, etiquetas = list(range(len(filas))), [f[1] for f in filas]
        elif x_nombre == self.var_nombre_variable.get():
            xs, etiquetas = [f[4] if f[4] is not None else math.nan for f in filas], None
        else:
            k = next(k for k, n, _ in vc.PARAMETROS if n == x_nombre)
            xs, etiquetas = [f[3].get(k, math.nan) for f in filas], None
        ejes = fig.subplots(len(sel), 1, sharex=True, squeeze=False)[:, 0]
        for ax, (k, nombre, _) in zip(ejes, sel):
            ax.tick_params(direction="in", top=True, right=True)
            ys = [f[3].get(k, math.nan) for f in filas]
            unidades = sorted({vc.unidad_de(k, f[2]) for f in filas})
            pares = sorted((x, y) for x, y in zip(xs, ys) if math.isfinite(x) and math.isfinite(y))
            if pares:
                ax.plot(*zip(*pares), "o-", color="#1f77b4", mfc="white")
            u = " / ".join(u for u in unidades if u)
            corto = nombre.split(", ")[-1] if ", " in nombre else nombre
            ax.set_ylabel(corto + (f" ({u})" if u else ""), fontsize=9)
            ax.set_title(nombre, fontsize=8, loc="left", color="#555")
        if etiquetas:
            ejes[-1].set_xticks(xs, etiquetas, rotation=30, ha="right", fontsize=8)
        else:
            ejes[-1].set_xlabel(x_nombre)
        fig.tight_layout()
        self.canvas.draw_idle()

    def exportar(self):
        filas = self.filas()
        if not filas:
            return
        ruta = filedialog.asksaveasfilename(parent=self, defaultextension=".csv",
                                            filetypes=[("CSV", "*.csv")], initialfile="parametros_muestras.csv")
        if not ruta:
            return
        tabla = vc.filas_parametros([f[1] for f in filas], [f[3] for f in filas], [f[2] for f in filas])
        for fila, f in zip(tabla, filas):
            fila[self.var_nombre_variable.get()] = "" if f[4] is None else f"{f[4]:g}"
            fila["pestaña"] = f[0]
        with open(ruta, "w", newline="", encoding="utf-8-sig") as arch:
            w = csv.DictWriter(arch, fieldnames=list(tabla[0]), delimiter=";")
            w.writeheader()
            w.writerows(tabla)
        self.app.estado(f"Tabla guardada: {ruta}")


# ------------------------------------------------------------------ ventana


class App:
    """La ventana principal: pestañas Inicio, Polvo, Pastilla y Comparar muestras."""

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
        self.nb.add(self.comparar, text="Comparar muestras")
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
        ruta = self.archivo
        if ruta is None or como:
            ruta = guardado.pedir_archivo(self.raiz, items[0].med.ruta, "analisis_VSM", EXTENSION,
                                          "Guardar análisis")
            if ruta is None:
                return
        datos = {"pestanas": [p.estado_guardable() for p in self.pestanas.values()],
                 "nombre_variable": self.comparar.var_nombre_variable.get()}
        # cada pestaña numera sus archivos desde 0: se guardan en subcarpetas por modo
        archivos = {}
        for p in self.pestanas.values():
            for k, it in enumerate(p.items):
                archivos[f"{p.modo}/datos/{k}_{Path(it.med.ruta).name}"] = (
                    self.fuentes.get(it.med.ruta) or Path(it.med.ruta).read_bytes())
        guardado.escribir_analisis(ruta, PROGRAMA, datos, archivos)
        self.archivo = Path(ruta)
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
            self.comparar.var_nombre_variable.set(datos.get("nombre_variable", "Valor propio"))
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
