"""Interfaz gráfica para medir distancias sobre la FFT de una ROI de la imagen.

Uso (con uv):
    uv run fft_gui.py [ruta_imagen]

1. "Abrir imagen" (.dm3, .dm4, .tif, .png, .jpg).
2. Arrastrar con el mouse sobre la imagen (izquierda) para elegir la ROI (zona de análisis);
   la FFT de esa ROI aparece a la derecha.
3. Sobre la FFT, trazar el DIÁMETRO: arrastrar de un spot a su opuesto,
   pasando por el centro. Cada línea se agrega a la tabla con su radio,
   distancia interplanar d y ángulo. La rueda del mouse hace zoom.
4. Color y espesor: se eligen antes de trazar; si hay una fila
   seleccionada en la tabla, se le aplican a esa línea.
   "Detectar picos" busca los spots solo: la región de cada par de spots
   opuestos se pinta con el color de su etiqueta y se agrega a la tabla.
5. Clic (sin arrastrar) en un spot: busca el pico ahí, lo segmenta y lo mide.
   Clic derecho sobre una línea o pico: menú para eliminarlo o cambiarle el color.
   También se borra con la ✕ de su fila o Ctrl+Z (la última).
6. "Guardar resultados" crea una carpeta por análisis con la tabla (CSV) y la
   figura (imagen original + FFT + panel de picos y mediciones).

La lógica de cálculo y dibujo está en fft_core.py (funciones puras); este
archivo solo maneja la ventana, el mouse y el estado.
"""

from __future__ import annotations

import sys
import tkinter as tk
from pathlib import Path
from tkinter import colorchooser, filedialog, messagebox, ttk

import matplotlib
import numpy as np

matplotlib.use("TkAgg")
matplotlib.rcParams["pdf.fonttype"] = 42  # en el .pdf, letras TrueType: el texto queda como texto
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure
from matplotlib.widgets import LassoSelector, RectangleSelector

import fft_analisis as fa
import fft_core as fc
import guardado
import metodologia as mt
from pantalla_como import PantallaComo

FACTOR_ZOOM = 1.25  # por cada paso de la rueda del mouse
SENAL_MINIMA_CLIC = 3.5  # un pico elegido con clic debe superar el ruido en esto (σ)
TITULO_FFT = "FFT de la ROI"
INDICACION = ("Sobre la FFT:  clic en un spot = lo busca y lo mide.   Arrastrar = trazar el "
              "DIÁMETRO a mano (de un spot a su opuesto).   Clic derecho = eliminar o cambiar color.")


# ------------------------------------------------- estado (funciones puras)


def estado_inicial() -> dict:
    """Estado vacío de la aplicación."""
    return {"img": None, "roi": None, "fft": None, "lineas": (), "hann": True}


def con(estado: dict, **cambios) -> dict:
    """Copia del estado con algunos campos cambiados."""
    return {**estado, **cambios}


def agregar_linea(lineas: tuple, linea: fc.Linea) -> tuple:
    """Copia del estado con una línea más."""
    return lineas + (linea,)


def quitar_linea(lineas: tuple, indice: int) -> tuple:
    """Copia del estado sin esa línea."""
    return lineas[:indice] + lineas[indice + 1:]


def estado_con_roi(estado: dict, roi: fc.Roi) -> dict:
    """Nuevo estado con otra ROI: recalcula la FFT y borra las líneas."""
    img = estado["img"]
    fft = fc.calcular_fft(fc.recortar(img.datos, roi), img.pixel, img.unidad, estado["hann"],
                          fc.mascara_roi(roi))
    return con(estado, roi=roi, fft=fft, lineas=())


def limites_zoom(lim: tuple[float, float], centro: float, factor: float) -> tuple[float, float]:
    """Nuevos límites de un eje al hacer zoom `factor` alrededor de `centro`."""
    return (centro - (centro - lim[0]) / factor, centro + (lim[1] - centro) / factor)


# ------------------------------------------------------------- aplicación


class App:
    """Ventana principal. Guarda el estado y redibuja cuando cambia."""

    def __init__(self, raiz: tk.Tk):
        self.raiz = raiz
        self.estado = estado_inicial()
        self.arrastre = None  # (x0, y0, artista) mientras se dibuja una línea
        self.artistas_lineas = []
        self.artistas_barra = []
        self.artistas_img = []  # barra de escala y ROI sobre la imagen original
        self.color_fijo = None  # None = colores automáticos
        self.calibrando = False  # True mientras se traza sobre la barra de escala
        self.arrastre_cal = None
        self.guardado = (None, None)  # (líneas, carpeta) del último análisis guardado
        self.archivo = None  # archivo de análisis en uso
        self.lineas_guardadas = ()  # las del último archivo guardado o abierto
        self.indexado = None  # (líneas, datos, archivos) de la última ventana de indexado
        self.ventana_indexado = None  # (líneas, ventana) mientras está abierta
        self._senal = (None, None)  # (fft, fc.Senal) para no recalcular al buscar picos

        raiz.title("Medidor de redes HRTEM")
        raiz.geometry("1400x920")
        # El tema 'clam' respeta el color de fondo de las filas de la tabla
        ttk.Style(raiz).theme_use("clam")
        self._armar_botones()
        self._armar_figura()
        self._armar_tabla()
        self.como = PantallaComo(raiz)
        # Supr borra la línea seleccionada, salvo que se esté escribiendo en un campo
        raiz.bind("<Delete>", lambda e: None if isinstance(e.widget, (tk.Entry, ttk.Entry))
                  else self.borrar_seleccionada())
        raiz.bind("<Escape>", lambda e: self.terminar_calibracion_barra(None)
                  if self.calibrando else None)
        raiz.bind("<Control-s>", lambda e: self.guardar_archivo())
        raiz.bind("<Control-z>", lambda e: self.deshacer())
        raiz.bind("<Control-Z>", lambda e: self.deshacer())

    # ---------------------------------------------------------- widgets

    def _armar_botones(self):
        barra = ttk.Frame(self.raiz, padding=4)
        barra.pack(side=tk.TOP, fill=tk.X)
        ttk.Button(barra, text="Abrir imagen", command=self.abrir).pack(side=tk.LEFT, padx=2)
        ttk.Button(barra, text="Usar imagen completa", command=self.usar_completa).pack(side=tk.LEFT, padx=2)
        self.var_libre = tk.BooleanVar(value=False)
        ttk.Checkbutton(barra, text="ROI libre (lazo)", variable=self.var_libre,
                        command=self.cambiar_modo_roi).pack(side=tk.LEFT, padx=4)
        self.var_hann = tk.BooleanVar(value=True)
        ttk.Checkbutton(barra, text="Ventana de Hann", variable=self.var_hann,
                        command=self.cambiar_hann).pack(side=tk.LEFT, padx=8)
        ttk.Button(barra, text="Ver FFT entera", command=self.reset_zoom_fft).pack(side=tk.LEFT, padx=2)
        ttk.Button(barra, text="Escala…", command=self.pedir_calibracion).pack(side=tk.LEFT, padx=2)
        ttk.Separator(barra, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=8)

        # Color y espesor de las líneas
        ttk.Label(barra, text="Color:").pack(side=tk.LEFT)
        self.muestra = tk.Label(barra, text="auto", width=6, relief=tk.SUNKEN, bg="white")
        self.muestra.pack(side=tk.LEFT, padx=2)
        ttk.Button(barra, text="Elegir…", command=self.elegir_color).pack(side=tk.LEFT, padx=2)
        ttk.Button(barra, text="Auto", width=5, command=self.color_auto).pack(side=tk.LEFT, padx=2)
        ttk.Label(barra, text="Espesor:").pack(side=tk.LEFT, padx=(10, 2))
        self.var_ancho = tk.DoubleVar(value=fc.ANCHO_DEFECTO)
        caja = ttk.Spinbox(barra, from_=0.5, to=10, increment=0.5, width=5,
                           textvariable=self.var_ancho, command=self.cambiar_ancho)
        caja.pack(side=tk.LEFT)
        caja.bind("<Return>", lambda e: self.cambiar_ancho())
        caja.bind("<FocusOut>", lambda e: self.cambiar_ancho())
        ttk.Separator(barra, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=8)

        ttk.Button(barra, text="Deshacer última (Ctrl+Z)", command=self.deshacer).pack(side=tk.LEFT, padx=2)
        ttk.Button(barra, text="Borrar todas", command=self.borrar_todas).pack(side=tk.LEFT, padx=2)
        ttk.Separator(barra, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=8)
        ttk.Button(barra, text="Guardar resultados", command=self.guardar).pack(side=tk.LEFT, padx=2)

        # Segunda fila: detección automática, paleta y opacidad
        fila2 = ttk.Frame(self.raiz, padding=(4, 0, 4, 4))
        fila2.pack(side=tk.TOP, fill=tk.X)
        ttk.Button(fila2, text="Detectar picos", command=self.detectar).pack(side=tk.LEFT, padx=2)
        ttk.Label(fila2, text="máx.").pack(side=tk.LEFT, padx=(6, 0))
        self.var_max_picos = tk.IntVar(value=fc.MAX_PICOS)
        ttk.Spinbox(fila2, from_=1, to=30, increment=1, width=3,
                    textvariable=self.var_max_picos).pack(side=tk.LEFT, padx=4)
        ttk.Label(fila2, text="umbral (veces el ruido, σ)").pack(side=tk.LEFT, padx=(6, 0))
        self.var_umbral = tk.DoubleVar(value=fc.UMBRAL_SIGMAS)
        ttk.Spinbox(fila2, from_=2, to=50, increment=0.5, width=4,
                    textvariable=self.var_umbral).pack(side=tk.LEFT, padx=4)
        ttk.Separator(fila2, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=10)
        ttk.Label(fila2, text="Paleta:").pack(side=tk.LEFT)
        self.var_paleta = tk.StringVar(value=fc.PALETAS[0])
        combo = ttk.Combobox(fila2, textvariable=self.var_paleta, values=fc.PALETAS,
                             state="readonly", width=10)
        combo.pack(side=tk.LEFT, padx=4)
        combo.bind("<<ComboboxSelected>>", lambda e: self.cambiar_paleta())
        ttk.Label(fila2, text="Opacidad de los picos (%)").pack(side=tk.LEFT, padx=(10, 0))
        self.var_opacidad = tk.IntVar(value=int(fc.OPACIDAD_DEFECTO * 100))
        caja = ttk.Spinbox(fila2, from_=0, to=100, increment=10, width=4,
                           textvariable=self.var_opacidad, command=self.dibujar_lineas_si_hay)
        caja.pack(side=tk.LEFT, padx=4)
        caja.bind("<Return>", lambda e: self.dibujar_lineas_si_hay())
        caja.bind("<FocusOut>", lambda e: self.dibujar_lineas_si_hay())
        ttk.Separator(fila2, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=10)
        ttk.Label(fila2, text="Tamaño del texto:  resultados").pack(side=tk.LEFT)
        self.var_tam_res = tk.DoubleVar(value=fc.TAM_RESULTADOS)
        self.var_tam_esc = tk.DoubleVar(value=fc.TAM_ESCALA)
        for var, texto in ((self.var_tam_res, None), (self.var_tam_esc, "barras de escala")):
            if texto:
                ttk.Label(fila2, text=texto).pack(side=tk.LEFT, padx=(10, 0))
            caja = ttk.Spinbox(fila2, from_=6, to=30, increment=1, width=4, textvariable=var,
                               command=self.cambiar_tamanos)
            caja.pack(side=tk.LEFT, padx=4)
            caja.bind("<Return>", lambda e: self.cambiar_tamanos())
            caja.bind("<FocusOut>", lambda e: self.cambiar_tamanos())
        ttk.Separator(fila2, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=10)
        ttk.Button(fila2, text="Indexar con fase…", command=self.indexar).pack(side=tk.LEFT, padx=2)

        # Tercera fila: cómo medir
        ttk.Label(self.raiz, text=INDICACION, foreground="#a00000", padding=(8, 0),
                  font=("TkDefaultFont", 10, "bold")).pack(side=tk.TOP, fill=tk.X)

        self.var_estado = tk.StringVar(value="Abrí una imagen para empezar.")
        fila = ttk.Frame(self.raiz, padding=(0, 0, 4, 2))
        fila.pack(side=tk.TOP, fill=tk.X)
        for texto, orden in (("Guardar como…", lambda: self.guardar_archivo(True)),
                             ("Guardar análisis", self.guardar_archivo),
                             ("Abrir análisis…", self.abrir_archivo),
                             ("¿Cómo se hizo?", self.ver_como)):
            ttk.Button(fila, text=texto, command=orden).pack(side=tk.RIGHT, padx=2)
        ttk.Label(fila, textvariable=self.var_estado, padding=(8, 0)).pack(side=tk.LEFT)

    def _armar_figura(self):
        marco = ttk.Frame(self.raiz)
        marco.pack(side=tk.TOP, fill=tk.BOTH, expand=True)
        self.marco_fig = marco
        self.fig = Figure(figsize=(14, 5), dpi=100)
        self.ax_img, self.ax_fft, self.ax_picos = self.fig.subplots(1, 3)
        # El panel de picos comparte el zoom con la FFT
        self.ax_picos.sharex(self.ax_fft)
        self.ax_picos.sharey(self.ax_fft)
        self.fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.02, wspace=0.04)
        for ax, t in ((self.ax_img, "Imagen: arrastrá para elegir la ROI"),
                      (self.ax_fft, TITULO_FFT), (self.ax_picos, fc.TITULO_PICOS)):
            ax.set_title(t)
            ax.set_axis_off()
        self.canvas = FigureCanvasTkAgg(self.fig, master=marco)
        self.toolbar = NavigationToolbar2Tk(self.canvas, marco)
        self.toolbar.update()
        self.canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.selector = RectangleSelector(
            self.ax_img, self.al_elegir_zona, useblit=True, button=[1],
            minspanx=16, minspany=16, spancoords="pixels", interactive=True,
            props=dict(edgecolor="yellow", fill=False, linewidth=2),
        )
        self.lazo = LassoSelector(self.ax_img, self.al_elegir_libre, useblit=True, button=[1],
                                  props=dict(color="yellow", linewidth=2))
        self.lazo.set_active(False)
        self.canvas.mpl_connect("button_press_event", self.al_presionar)
        self.canvas.mpl_connect("motion_notify_event", self.al_mover)
        self.canvas.mpl_connect("button_release_event", self.al_soltar)
        self.canvas.mpl_connect("scroll_event", self.al_rueda)

    def _armar_tabla(self):
        marco = ttk.Frame(self.raiz, padding=4)
        ttk.Label(marco, foreground="#444",
                  text="Para borrar: clic en la ✕ de su fila, o clic derecho sobre la línea o el "
                       "pico en la FFT.  Ctrl+Z borra la última.  Clic en una fila para "
                       "seleccionarla y cambiarle el color o el espesor.").pack(side=tk.TOP, anchor=tk.W)
        cols = ("diametro", "radio", "d", "angulo", "origen", "borrar")
        titulos = ("Diámetro", "Radio", "d = 1 / radio", "Ángulo (°)", "Origen", "Borrar")
        self.tabla = ttk.Treeview(marco, columns=cols, show="headings", height=7,
                                  selectmode="browse")
        anchos = {"borrar": 70}
        for c, t in zip(cols, titulos):
            self.tabla.heading(c, text=t)
            self.tabla.column(c, width=anchos.get(c, 200), anchor=tk.CENTER,
                              stretch=c not in anchos)
        barra = ttk.Scrollbar(marco, orient=tk.VERTICAL, command=self.tabla.yview)
        self.tabla.configure(yscrollcommand=barra.set)
        self.tabla.pack(side=tk.LEFT, fill=tk.X, expand=True)
        barra.pack(side=tk.LEFT, fill=tk.Y)
        self.tabla.bind("<<TreeviewSelect>>", self.al_seleccionar_fila)
        # Un clic en una zona vacía de la tabla quita la selección
        self.tabla.bind("<Button-1>", self.al_clic_tabla, add="+")
        # La tabla aparece recién con la primera línea
        self.marco_tabla = marco

    # ------------------------------------------------------------ acciones

    def abrir(self, ruta: str | None = None):
        if ruta is None:
            ruta = filedialog.askopenfilename(
                title="Abrir imagen",
                filetypes=[("Imágenes", " ".join(f"*{e}" for e in fc.FORMATOS)),
                           ("Todos", "*.*")])
            if not ruta:
                return
        try:
            img = fc.cargar_imagen(ruta)
        except Exception as e:  # noqa: BLE001 - se informa al usuario
            messagebox.showerror("Error al abrir", str(e))
            return
        self.estado = con(estado_inicial(), img=img, hann=self.var_hann.get())
        self._usar_archivo(None)
        self.dibujar_imagen()
        self.actualizar_roi(fc.roi_completa(img.datos.shape))
        self.mostrar_info()
        if img.unidad == "px":
            # Sin calibración las medidas quedarían en píxeles: se pide la escala
            self.raiz.after(50, self.pedir_calibracion)

    def mostrar_info(self):
        img = self.estado["img"]
        escala = (f"píxel = {img.pixel:.4g} nm" if img.unidad == "nm"
                  else "SIN ESCALA: las medidas están en píxeles (botón Escala…)")
        self.var_estado.set(f"{img.ruta.name}  |  {img.datos.shape[1]} x {img.datos.shape[0]} px  |  "
                            f"{escala}  |  Trazá diámetros: de un spot a su opuesto.")

    # --------------------------------------------------------- calibración

    def pedir_calibracion(self):
        if not self._hay_imagen():
            return
        img = self.estado["img"]
        actual = img.pixel if img.unidad == "nm" else None
        respuesta = DialogoEscala(self.raiz, actual).resultado
        if respuesta is None:
            return
        if respuesta[0] == "barra":
            self.empezar_calibracion_barra()
        else:
            _, valor, unidad = respuesta
            self.aplicar_calibracion(valor, unidad)

    def empezar_calibracion_barra(self):
        self.calibrando = True
        self.selector.set_active(False)
        self.lazo.set_active(False)
        self.selector.set_visible(False)
        self.ax_img.set_title("Trazá una línea sobre la barra de escala (de punta a punta)",
                              color="red")
        self.var_estado.set("Calibración: arrastrá sobre la barra de escala de la imagen "
                            "(usá la lupa para hacer zoom si hace falta). Esc cancela.")
        self.canvas.draw_idle()

    def terminar_calibracion_barra(self, largo_px: float | None):
        self.calibrando = False
        self.cambiar_modo_roi()
        self.canvas.draw_idle()
        if largo_px is None:
            self.mostrar_info()
            return
        respuesta = DialogoLargo(self.raiz, largo_px).resultado
        if respuesta is None:
            self.mostrar_info()
            return
        valor, unidad = respuesta
        self.aplicar_calibracion(valor / largo_px, unidad)

    def aplicar_calibracion(self, pixel: float, unidad: str):
        try:
            img = fc.con_calibracion(self.estado["img"], pixel, unidad)
        except ValueError as e:
            messagebox.showerror("Escala", str(e))
            return
        if not self._confirmar_perder_lineas():
            return
        self.estado = con(self.estado, img=img)
        self.actualizar_roi(self.estado["roi"])
        self.mostrar_info()

    def usar_completa(self):
        if self._hay_imagen() and self._confirmar_perder_lineas():
            self.selector.set_visible(False)
            self.actualizar_roi(fc.roi_completa(self.estado["img"].datos.shape))

    def cambiar_hann(self):
        if self.estado["roi"] is not None and not self._confirmar_perder_lineas():
            self.var_hann.set(self.estado["hann"])  # se cancela el cambio
            return
        self.estado = con(self.estado, hann=self.var_hann.get())
        if self.estado["roi"] is not None:
            self.actualizar_roi(self.estado["roi"])

    def _titulo_imagen(self) -> str:
        return ("Imagen: dibujá el contorno de la ROI (lazo)" if self.var_libre.get()
                else "Imagen: arrastrá para elegir la ROI")

    def cambiar_modo_roi(self):
        """Rectángulo o lazo para elegir la ROI."""
        libre = self.var_libre.get()
        self.selector.set_active(not libre)
        self.lazo.set_active(libre)
        self.ax_img.set_title(self._titulo_imagen(), color="black")
        self.canvas.draw_idle()

    def al_elegir_libre(self, vertices):
        if not self._hay_imagen() or len(vertices) < 3:
            return
        roi = fc.roi_desde_poligono(vertices, self.estado["img"].datos.shape)
        if not fc.roi_valida(roi):
            self.var_estado.set("La ROI es muy chica (mínimo 16 x 16 px).")
            return
        if self._confirmar_perder_lineas():
            self.actualizar_roi(roi)

    def al_elegir_zona(self, clic, suelta):
        if not self._hay_imagen():
            return
        roi = fc.roi_desde_esquinas(clic.xdata, clic.ydata, suelta.xdata, suelta.ydata,
                                    self.estado["img"].datos.shape)
        if not fc.roi_valida(roi):
            self.var_estado.set("La ROI es muy chica (mínimo 16 x 16 px).")
            return
        if self._confirmar_perder_lineas():
            self.actualizar_roi(roi)

    def _pasos(self, estado: dict) -> mt.Pasos:
        """Qué se hizo y cómo, para la pantalla «¿Cómo se hizo?» y para el archivo de texto."""
        try:
            umbral = max(1.0, float(self.var_umbral.get()))
        except (tk.TclError, ValueError):
            umbral = fc.UMBRAL_SIGMAS
        fft, senal = self._senal
        return mt.pasos_mediciones(estado, senal if fft is estado["fft"] else None, umbral,
                                   SENAL_MINIMA_CLIC)

    def ver_como(self):
        """Pantalla con los pasos hechos; abre en la línea elegida, o en lo último que se hizo."""
        pasos = self._pasos(self.estado)
        if not pasos:
            messagebox.showinfo("¿Cómo se hizo?", "Primero abrí una imagen.")
            return
        i = self._seleccionada()
        primera = len(pasos) - len(self.estado["lineas"])
        self.como.abrir(pasos, primera + i if i >= 0 else len(pasos) - 1)

    def actualizar_roi(self, roi: fc.Roi):
        self.estado = estado_con_roi(self.estado, roi)
        self.dibujar_marcas_imagen()
        self.dibujar_fft()
        self.actualizar_tabla()
        self.dibujar_lineas()

    # --------------------------------------------------- color y espesor

    def _seleccionada(self) -> int:
        sel = self.tabla.selection()
        return int(sel[0]) if sel else -1

    def _color_nueva(self) -> str:
        return self.color_fijo or fc.color_de(len(self.estado["lineas"]), self.var_paleta.get())

    def cambiar_paleta(self):
        """Aplica la paleta elegida a todas las líneas y a las próximas."""
        self.color_fijo = None
        self._actualizar_muestra()
        if self.estado["lineas"]:
            self.estado = con(self.estado,
                              lineas=fc.recolorear(self.estado["lineas"], self.var_paleta.get()))
            self.actualizar_tabla(seleccion=self._seleccionada())
            self.dibujar_lineas()

    def _opacidad(self) -> float:
        try:
            return min(max(float(self.var_opacidad.get()) / 100, 0.0), 1.0)
        except (tk.TclError, ValueError):
            return fc.OPACIDAD_DEFECTO

    def dibujar_lineas_si_hay(self):
        if self.estado["fft"] is not None:
            self.dibujar_lineas()

    def _actualizar_muestra(self):
        if self.color_fijo:
            self.muestra.configure(text="", bg=self.color_fijo)
        else:
            self.muestra.configure(text="auto", bg="white")

    def elegir_color(self):
        i = self._seleccionada()
        actual = self.estado["lineas"][i].color if i >= 0 else self._color_nueva()
        _, elegido = colorchooser.askcolor(color=actual, title="Color de la línea")
        if not elegido:
            return
        if i >= 0:
            # Hay una fila seleccionada: se cambia el color de esa línea
            self._modificar_linea(i, color=elegido)
        else:
            # Sin selección: es el color de las próximas líneas
            self.color_fijo = elegido
            self._actualizar_muestra()

    def color_auto(self):
        self.color_fijo = None
        self._actualizar_muestra()

    def cambiar_ancho(self):
        i = self._seleccionada()
        if i >= 0 and self.estado["lineas"][i].ancho != self._ancho():
            self._modificar_linea(i, ancho=self._ancho())

    def _tamanos(self) -> tuple[float, float]:
        """(tamaño de las etiquetas de resultados, tamaño de las barras de escala)."""
        valores = []
        for var, defecto in ((self.var_tam_res, fc.TAM_RESULTADOS), (self.var_tam_esc, fc.TAM_ESCALA)):
            try:
                valores.append(min(max(float(var.get()), 4.0), 40.0))
            except (tk.TclError, ValueError):
                valores.append(defecto)
        return valores[0], valores[1]

    def cambiar_tamanos(self):
        if self.estado["fft"] is None:
            return
        self.dibujar_marcas_imagen()
        self.dibujar_barra()
        self.dibujar_lineas()

    def _ancho(self) -> float:
        try:
            return max(0.5, float(self.var_ancho.get()))
        except (tk.TclError, ValueError):
            return fc.ANCHO_DEFECTO

    def _modificar_linea(self, i: int, **campos):
        self.estado = con(self.estado, lineas=fc.cambiar_linea(self.estado["lineas"], i, **campos))
        self.actualizar_tabla(seleccion=i)
        self.dibujar_lineas()

    # ------------------------------------------------------------ tabla

    def al_seleccionar_fila(self, _ev=None):
        i = self._seleccionada()
        if i >= 0:
            self.var_ancho.set(self.estado["lineas"][i].ancho)
        self.dibujar_lineas()

    def al_clic_tabla(self, ev):
        fila = self.tabla.identify_row(ev.y)
        if not fila:
            # Clic en una zona vacía: quita la selección
            self.tabla.selection_remove(self.tabla.selection())
            return None
        if self.tabla.identify_column(ev.x) == f"#{len(self.tabla['columns'])}":
            # Clic en la columna ✕: borra esa línea
            self.borrar(int(fila))
            return "break"
        return None

    def borrar(self, i: int):
        """Borra la línea número i (desde 0)."""
        if not 0 <= i < len(self.estado["lineas"]):
            return
        self.estado = con(self.estado, lineas=quitar_linea(self.estado["lineas"], i))
        self.tabla.selection_remove(self.tabla.selection())
        self.actualizar_tabla()
        self.dibujar_lineas()
        self.var_estado.set("Línea borrada.")

    def borrar_seleccionada(self):
        self.borrar(self._seleccionada())

    def deshacer(self):
        self.borrar(len(self.estado["lineas"]) - 1)

    def borrar_todas(self):
        if self.estado["lineas"] and messagebox.askyesno("Borrar", "¿Borrar todas las líneas?"):
            self.estado = con(self.estado, lineas=())
            self.actualizar_tabla()
            self.dibujar_lineas()

    def detectar(self):
        """Busca los spots de la FFT y agrega un diámetro por cada par.

        Reemplaza las líneas de una detección anterior; las trazadas a mano quedan.
        """
        if self.estado["fft"] is None:
            return
        try:
            maximo = max(1, int(self.var_max_picos.get()))
            umbral = max(1.0, float(self.var_umbral.get()))
        except (tk.TclError, ValueError):
            maximo, umbral = fc.MAX_PICOS, fc.UMBRAL_SIGMAS
        self.var_estado.set("Buscando picos…")
        self.raiz.update_idletasks()
        picos = fc.detectar_picos(self.estado["fft"], maximo, umbral, self._senal_fft())
        manuales = tuple(ln for ln in self.estado["lineas"] if ln.mancha is None)
        nuevas = fc.lineas_de_picos(picos, len(manuales), self._ancho(), self.var_paleta.get())
        self.estado = con(self.estado, lineas=manuales + nuevas)
        self.tabla.selection_remove(self.tabla.selection())
        self.actualizar_tabla()
        self.dibujar_lineas()
        if picos:
            self.var_estado.set(
                f"{len(picos)} pico(s) que sobresalen más de {umbral:g} veces del ruido (σ), del más intenso al más "
                "débil. Clic derecho sobre un pico para eliminarlo o cambiarle el color.")
        else:
            self.var_estado.set(f"No hay picos que sobresalgan más de {umbral:g} veces del ruido (σ): "
                                "probá con un umbral menor o con otra ROI.")

    def _senal_fft(self) -> fc.Senal:
        """Análisis de la FFT actual para buscar picos (se calcula una sola vez por FFT)."""
        fft = self.estado["fft"]
        if self._senal[0] is not fft:
            self.var_estado.set("Analizando la FFT…")
            self.raiz.update_idletasks()
            self._senal = (fft, fc.analizar_senal(fft))
        return self._senal[1]

    def seleccionar_pico(self, x: float, y: float):
        """Clic izquierdo en la FFT: busca el pico más cercano al clic y lo mide."""
        fft = self.estado["fft"]
        sen = self._senal_fft()
        # Radio de búsqueda: unos 15 píxeles de pantalla, y al menos el tamaño de un spot
        x0 = self.ax_fft.transData.transform((x, y))[0]
        paso_pantalla = abs(self.ax_fft.transData.transform((x + sen.dx, y))[0] - x0)
        radio = max(sen.ventana, int(round(15 / max(paso_pantalla, 1e-9))))
        pico = fc.pico_en_punto(fft, x, y, radio, sen)
        if pico is None:
            self.var_estado.set("Ahí no se encontró un spot: hacé clic más cerca del máximo.")
            return
        px, py, mancha = pico
        if mancha.senal < SENAL_MINIMA_CLIC:
            self.var_estado.set(f"Ahí no hay un spot claro (sobresale solo {mancha.senal:.1f} veces del ruido, σ). "
                                "Hacé clic más cerca de un máximo.")
            return
        tolerancia = 2 * max(abs(sen.dx), abs(sen.dy))
        for i, ln in enumerate(self.estado["lineas"]):
            if ln.mancha is not None and fc.mismo_pico(ln, px, py, tolerancia):
                self.actualizar_tabla(seleccion=i)
                self.dibujar_lineas()
                self.var_estado.set("Ese pico ya está en la tabla (quedó seleccionado).")
                return
        (nueva,) = fc.lineas_de_picos([pico], len(self.estado["lineas"]), self._ancho(),
                                      self.var_paleta.get())
        if self.color_fijo:
            nueva = nueva._replace(color=self.color_fijo)
        self.estado = con(self.estado, lineas=agregar_linea(self.estado["lineas"], nueva))
        self.tabla.selection_remove(self.tabla.selection())
        self.actualizar_tabla()
        self.dibujar_lineas()
        aviso = ("  Nota: señal menor que 5 veces el ruido." if mancha.senal < 5 else "")
        self.var_estado.set(f"Pico agregado: sobresale {mancha.senal:.0f} veces del ruido de la FFT (σ).{aviso}")

    def reset_zoom_fft(self):
        if self.estado["fft"] is not None:
            e = self.estado["fft"].extent
            self.ax_fft.set_xlim(e[0], e[1])
            self.ax_fft.set_ylim(e[2], e[3])
            self.canvas.draw_idle()

    def guardar(self):
        if not self.estado["lineas"]:
            messagebox.showinfo("Guardar", "Todavía no hay líneas para guardar.")
            return
        try:
            carpeta = self._guardar_analisis(self.estado, self.raiz)
        except Exception as e:  # noqa: BLE001
            messagebox.showerror("Error al guardar", str(e))
            return
        if carpeta:
            messagebox.showinfo("Guardado", f"Resultados guardados en:\n{carpeta}")

    def _guardar_analisis(self, estado: dict, padre):
        """Guarda las mediciones de `estado` en una carpeta nueva. None si se cancela."""
        carpeta = guardado.pedir_carpeta(padre, estado["img"].ruta, "_FFT")
        if carpeta is None:
            return None
        # El zoom de la ventana vale solo si sigue mostrando esa misma FFT
        lim = ((*self.ax_fft.get_xlim(), *self.ax_fft.get_ylim())
               if estado["fft"] is self.estado["fft"] else None)
        fc.guardar_resultados(estado["img"], estado["roi"], estado["fft"],
                              list(estado["lineas"]), carpeta, lim,
                              *self._tamanos(), self._opacidad(), estado["hann"])
        ruta = estado["img"].ruta
        mt.guardar(mt.documento(f"Cómo se midió {ruta.name}", self._pasos(estado)),
                   carpeta / f"{ruta.stem}_metodologia.txt")
        self.guardado = (estado["lineas"], carpeta)
        self._escribir_archivo(self._archivo_en(carpeta, estado), estado)
        return carpeta

    def _carpeta_de(self, estado: dict, padre):
        """Carpeta donde están guardadas estas mediciones; si no lo están, las guarda."""
        lineas, carpeta = self.guardado
        if lineas is estado["lineas"] and carpeta.is_dir():
            self._escribir_archivo(self._archivo_en(carpeta, estado), estado)  # con el indexado
            return carpeta
        return self._guardar_analisis(estado, padre)

    def indexar(self):
        """Abre la ventana de indexado con una copia de las líneas actuales."""
        fft = self.estado["fft"]
        if fft is None or not self.estado["lineas"]:
            messagebox.showinfo("Indexar", "Primero medí al menos dos líneas sobre la FFT.")
            return
        if fft.unidad != "nm":
            messagebox.showinfo("Indexar", "La imagen no tiene escala en nm: definila con «Escala…».")
            return
        from ventana_indexado import VentanaIndexado
        estado = self.estado  # el de ahora: las mediciones que se indexan
        ventana = VentanaIndexado(self.raiz, list(estado["lineas"]), fft, estado["img"].ruta,
                                  lambda: self._carpeta_de(estado, ventana))
        self.ventana_indexado = (estado["lineas"], ventana)

        def cerrar():
            self._recordar_indexado(ventana)
            ventana.destroy()
        ventana.protocol("WM_DELETE_WINDOW", cerrar)
        return ventana

    # ------------------------------------------------ archivo de análisis

    def _recordar_indexado(self, ventana=None):
        """Anota lo que muestra la ventana de indexado, así no se pierde al cerrarla."""
        if self.ventana_indexado is None:
            return
        lineas, actual = self.ventana_indexado
        if ventana in (None, actual) and actual.winfo_exists():
            datos = actual.datos()
            if datos is not None:
                self.indexado = (lineas, *datos)

    def _ajustes(self) -> dict:
        """Los controles de la ventana."""
        def numero(var, defecto):
            try:
                return var.get()
            except (tk.TclError, ValueError):
                return defecto
        tam_res, tam_esc = self._tamanos()
        return {"color_fijo": self.color_fijo, "ancho": self._ancho(),
                "paleta": self.var_paleta.get(), "opacidad": round(100 * self._opacidad()),
                "tam_res": tam_res, "tam_esc": tam_esc, "libre": self.var_libre.get(),
                "max_picos": numero(self.var_max_picos, fc.MAX_PICOS),
                "umbral": numero(self.var_umbral, fc.UMBRAL_SIGMAS)}

    @staticmethod
    def _archivo_en(carpeta, estado: dict):
        return carpeta / f"{estado['img'].ruta.stem}{fa.EXTENSION}"

    def _escribir_archivo(self, ruta, estado: dict):
        self._recordar_indexado()
        datos, archivos = fa.empaquetar(estado) | {"ajustes": self._ajustes()}, {}
        if estado["fft"] is self.estado["fft"]:
            datos["zoom"] = (*self.ax_fft.get_xlim(), *self.ax_fft.get_ylim())
        if self.indexado and fa.mismas_lineas(self.indexado[0], estado["lineas"]):
            datos["indexado"], archivos = self.indexado[1:]
        guardado.escribir_analisis(ruta, "HRTEM", datos, archivos)

    def _usar_archivo(self, ruta):
        self.archivo, self.lineas_guardadas = ruta, self.estado["lineas"]
        self.raiz.title(f"{ruta.name} — Medidor de redes HRTEM" if ruta else "Medidor de redes HRTEM")

    def guardar_archivo(self, como: bool = False):
        """Actualiza el archivo de análisis en uso; la primera vez pregunta dónde."""
        if not self._hay_imagen():
            messagebox.showinfo("Guardar análisis", "Primero abrí una imagen.")
            return
        ruta = self.archivo
        if como or ruta is None:
            origen = ruta or self.estado["img"].ruta
            ruta = guardado.pedir_archivo(self.raiz, origen, origen.stem, fa.EXTENSION,
                                          "Guardar análisis")
            if ruta is None:
                return
        try:
            self._escribir_archivo(ruta, self.estado)
        except OSError as e:
            messagebox.showerror("Error al guardar", str(e))
            return
        self._usar_archivo(ruta)
        self.var_estado.set(f"Análisis guardado: {ruta}")

    def abrir_archivo(self, ruta=None):
        """Deja la ventana como estaba al guardar el análisis."""
        ruta = ruta or filedialog.askopenfilename(
            title="Abrir análisis", filetypes=[("Análisis HRTEM", f"*{fa.EXTENSION}")])
        if not ruta:
            return
        if (self.estado["lineas"] and self.estado["lineas"] is not self.lineas_guardadas
                and not messagebox.askyesno("Abrir análisis", "Las mediciones actuales tienen "
                                            "cambios sin guardar y se van a cerrar. ¿Seguir?")):
            return
        try:
            datos, archivos = guardado.leer_analisis(ruta, "HRTEM")
            imagen = fa.buscar_imagen(datos["imagen"], ruta) or self._pedir_imagen(datos["imagen"])
            if imagen is None:
                return
            estado = fa.desempaquetar(datos, imagen)
        except Exception as e:  # noqa: BLE001
            messagebox.showerror("No se pudo abrir el análisis", str(e))
            return
        if self.ventana_indexado is not None and self.ventana_indexado[1].winfo_exists():
            self.ventana_indexado[1].destroy()
        self.ventana_indexado = self.indexado = None
        self._restaurar(estado, datos)
        self._usar_archivo(Path(ruta))
        if "indexado" in datos:
            self.indexado = (estado["lineas"], datos["indexado"], archivos)
            self.indexar().restaurar(datos["indexado"], archivos)

    def _pedir_imagen(self, imagen: dict):
        nombre = Path(imagen["ruta"]).name
        messagebox.showinfo("Abrir análisis", f"No se encontró la imagen original ({nombre}). "
                                              "Indicá dónde está.")
        elegida = filedialog.askopenfilename(title=f"¿Dónde está {nombre}?",
                                             filetypes=[("Imagen original", f"*{Path(nombre).suffix}")])
        if elegida and not fa.es_la_imagen(elegida, imagen):
            raise ValueError(f"{Path(elegida).name} no es la imagen que se analizó ({nombre}).")
        return Path(elegida) if elegida else None

    def _restaurar(self, estado: dict, datos: dict):
        a = datos["ajustes"]
        for var, valor in ((self.var_hann, estado["hann"]), (self.var_libre, a["libre"]),
                           (self.var_ancho, a["ancho"]), (self.var_paleta, a["paleta"]),
                           (self.var_opacidad, a["opacidad"]), (self.var_tam_res, a["tam_res"]),
                           (self.var_tam_esc, a["tam_esc"]), (self.var_max_picos, a["max_picos"]),
                           (self.var_umbral, a["umbral"])):
            var.set(valor)
        self.color_fijo = a["color_fijo"]
        self._actualizar_muestra()
        self.tabla.selection_remove(self.tabla.selection())
        self.estado = estado
        self.dibujar_imagen()
        self.cambiar_modo_roi()
        self.dibujar_marcas_imagen()
        self.dibujar_fft()
        self.actualizar_tabla()
        self.dibujar_lineas()
        if datos.get("zoom"):
            self.ax_fft.set_xlim(datos["zoom"][:2])
            self.ax_fft.set_ylim(datos["zoom"][2:])
        self.mostrar_info()

    # ------------------------------------------------------- mouse en FFT

    def _es_fft(self, ax) -> bool:
        """True si `ax` es la FFT o el panel de picos (comparten coordenadas)."""
        return ax is not None and (ax is self.ax_fft or ax is self.ax_picos)

    def _modo_libre(self) -> bool:
        """True si no está activo el zoom/pan de la barra de herramientas."""
        return not self.toolbar.mode

    def linea_en_punto(self, x: float, y: float, ax=None) -> int:
        """Índice de la línea (o pico) bajo el punto de pantalla (x, y) del panel `ax`, o -1."""
        a_pantalla = (ax or self.ax_fft).transData.transform
        segmentos = []
        for ln in self.estado["lineas"]:
            p0, p1 = a_pantalla((ln.x0, ln.y0)), a_pantalla((ln.x1, ln.y1))
            if ln.mancha is not None:
                # Pico detectado: cuenta la distancia al spot más cercano
                p0 = p1 = min((p0, p1), key=lambda q: np.hypot(q[0] - x, q[1] - y))
            segmentos.append((p0, p1))
        # Tolerancia en píxeles de pantalla, así no depende del zoom
        return fc.linea_mas_cercana((x, y), segmentos, tolerancia=15)

    def menu_en_punto(self, ev):
        """Clic derecho sobre la FFT: menú para eliminar o cambiar el color de esa línea o pico."""
        i = self.linea_en_punto(ev.x, ev.y, ev.inaxes if self._es_fft(ev.inaxes) else self.ax_fft)
        if i < 0:
            self.var_estado.set("Clic derecho sobre una línea o un pico para eliminarlo o cambiarle el color.")
            return
        self.actualizar_tabla(seleccion=i)
        self.dibujar_lineas()
        menu = tk.Menu(self.raiz, tearoff=0)
        menu.add_command(label="Cambiar color…", command=lambda: self.cambiar_color(i))
        menu.add_command(label="Eliminar", command=lambda: self.borrar(i))
        self.menu = menu  # (para las pruebas)
        gui = getattr(ev, "guiEvent", None)
        if gui is not None:
            menu.tk_popup(gui.x_root, gui.y_root)

    def cambiar_color(self, i: int):
        if not 0 <= i < len(self.estado["lineas"]):
            return
        _, elegido = colorchooser.askcolor(color=self.estado["lineas"][i].color,
                                           title="Color de la línea o del pico")
        if elegido:
            self._modificar_linea(i, color=elegido)

    def al_presionar(self, ev):
        if self.calibrando:
            if ev.inaxes is self.ax_img and ev.button == 1 and self._modo_libre():
                (art,) = self.ax_img.plot([ev.xdata] * 2, [ev.ydata] * 2, color="red", lw=2)
                self.arrastre_cal = (ev.xdata, ev.ydata, art)
            return
        if not self._es_fft(ev.inaxes) or self.estado["fft"] is None:
            return
        if ev.button == 3 and self._modo_libre():
            self.menu_en_punto(ev)
            return
        if ev.button != 1:
            return
        if not self._modo_libre():
            return
        ancho = self._ancho()
        (art,) = ev.inaxes.plot([ev.xdata, ev.xdata], [ev.ydata, ev.ydata],
                                  color=self._color_nueva(), lw=ancho,
                                  path_effects=fc._contorno(ancho + 1.5))
        self.arrastre = (ev.xdata, ev.ydata, art)

    def al_mover(self, ev):
        if self.arrastre_cal is not None and ev.inaxes is self.ax_img:
            x0, y0, art = self.arrastre_cal
            art.set_data([x0, ev.xdata], [y0, ev.ydata])
            self.var_estado.set(f"Calibración: {np.hypot(ev.xdata - x0, ev.ydata - y0):.1f} px")
            self.canvas.draw_idle()
            return
        if self.arrastre is None or not self._es_fft(ev.inaxes):
            return
        x0, y0, art = self.arrastre
        art.set_data([x0, ev.xdata], [y0, ev.ydata])
        m = fc.medir(fc.Linea(x0, y0, ev.xdata, ev.ydata))
        u = self.estado["img"].unidad
        self.var_estado.set(f"diámetro = {m['diametro']:.4g} {fc.unidad_reciproca(u)}   "
                            f"radio = {m['radio']:.4g} {fc.unidad_reciproca(u)}   "
                            f"d = {m['d']:.4g} {u}   ángulo = {m['angulo']:.1f}°")
        self.canvas.draw_idle()

    def al_soltar(self, ev):
        if self.arrastre_cal is not None:
            x0, y0, art = self.arrastre_cal
            self.arrastre_cal = None
            art.remove()
            if ev.inaxes is self.ax_img and ev.xdata is not None:
                largo = float(np.hypot(ev.xdata - x0, ev.ydata - y0))
                if largo >= 3:
                    self.terminar_calibracion_barra(largo)
                    return
            self.canvas.draw_idle()  # muy corta: se sigue esperando la línea
            return
        if self.arrastre is None:
            return
        x0, y0, art = self.arrastre
        self.arrastre = None
        art.remove()
        if not self._es_fft(ev.inaxes) or ev.xdata is None:
            self.canvas.draw_idle()
            return
        linea = fc.Linea(x0, y0, ev.xdata, ev.ydata, self._color_nueva(), self._ancho())
        # Un clic sin arrastrar no es una línea: debe medir al menos 2 píxeles de la FFT
        e = self.estado["fft"].extent
        paso = abs(e[1] - e[0]) / self.estado["fft"].magnitud.shape[1]
        if fc.diametro(linea) < 2 * paso:
            # Clic sin arrastrar: buscar el pico que está ahí
            self.canvas.draw_idle()
            self.seleccionar_pico(x0, y0)
            return
        self.estado = con(self.estado, lineas=agregar_linea(self.estado["lineas"], linea))
        self.tabla.selection_remove(self.tabla.selection())
        self.actualizar_tabla()
        self.dibujar_lineas()

    def al_rueda(self, ev):
        if not self._es_fft(ev.inaxes) or self.estado["fft"] is None:
            return
        factor = FACTOR_ZOOM if ev.button == "up" else 1 / FACTOR_ZOOM
        self.ax_fft.set_xlim(limites_zoom(self.ax_fft.get_xlim(), ev.xdata, factor))
        self.ax_fft.set_ylim(limites_zoom(self.ax_fft.get_ylim(), ev.ydata, factor))
        self.canvas.draw_idle()

    # ------------------------------------------------------------- dibujo

    def dibujar_imagen(self):
        img = self.estado["img"]
        self.ax_img.clear()
        vmin, vmax = fc.limites_contraste(img.datos, fc.PERCENTILES_IMAGEN)
        self.ax_img.imshow(img.datos, cmap="gray", vmin=vmin, vmax=vmax)
        self.ax_img.set_title(self._titulo_imagen())
        self.ax_img.set_axis_off()
        self.selector.set_visible(False)
        self.artistas_img = []

    def dibujar_marcas_imagen(self):
        """Barra de escala y rectángulo de la ROI sobre la imagen original."""
        for a in self.artistas_img:
            a.remove()
        img, roi = self.estado["img"], self.estado["roi"]
        # El rectángulo del selector se oculta: queda el de la ROI, igual al de la figura guardada
        self.selector.set_visible(False)
        es_completa = roi == fc.roi_completa(img.datos.shape)
        self.artistas_img = (fc.dibujar_barra_escala(self.ax_img, img, self._tamanos()[1])
                             + ([] if es_completa else fc.dibujar_roi(self.ax_img, roi)))
        self.canvas.draw_idle()

    def dibujar_fft(self):
        fft = self.estado["fft"]
        self.ax_fft.clear()
        self.ax_picos.clear()
        self.artistas_lineas, self.artistas_barra = [], []
        vmin, vmax = fc.limites_contraste(fft.magnitud, fc.PERCENTILES_FFT)
        self.ax_fft.imshow(fft.magnitud, cmap="gray", vmin=vmin, vmax=vmax, extent=fft.extent)
        # Sin esto, cada línea nueva vuelve a encuadrar la FFT entera y se pierde el zoom
        self.ax_fft.set_autoscale_on(False)
        self.ax_fft.set_axis_off()
        roi = self.estado["roi"]
        libre = ", libre" if roi.poligono is not None else ""
        self.ax_fft.set_title(f"{TITULO_FFT} ({roi.col1 - roi.col0} x {roi.fila1 - roi.fila0} px{libre})")
        fc.preparar_panel_picos(self.ax_picos, fft)
        # La barra de escala se rehace cada vez que cambia el zoom
        # (clear() borra las conexiones, por eso se conectan acá)
        self.ax_fft.callbacks.connect("xlim_changed", lambda ax: self.dibujar_barra())
        self.ax_fft.callbacks.connect("ylim_changed", lambda ax: self.dibujar_barra())
        self.dibujar_barra()

    def dibujar_barra(self):
        for a in self.artistas_barra:
            a.remove()
        self.artistas_barra = [a for ax in (self.ax_fft, self.ax_picos)
                               for a in fc.dibujar_barra_reciproca(ax, self.estado["img"].unidad,
                                                                   self._tamanos()[1])]
        self.canvas.draw_idle()

    def dibujar_lineas(self):
        for a in self.artistas_lineas:
            a.remove()
        # Las líneas y los picos van en el panel de picos: la FFT queda limpia
        self.artistas_lineas = fc.dibujar_lineas(
            self.ax_picos, self.estado["lineas"], self.estado["img"].unidad, self._seleccionada(),
            tam_texto=self._tamanos()[0], opacidad=self._opacidad())
        self.canvas.draw_idle()

    def actualizar_tabla(self, seleccion: int = -1):
        lineas = self.estado["lineas"]
        if lineas:
            # `before` le da prioridad a la tabla sobre la figura, que se estira
            self.marco_tabla.pack(side=tk.BOTTOM, fill=tk.X, before=self.marco_fig)
        else:
            self.marco_tabla.pack_forget()
        self.tabla.delete(*self.tabla.get_children())
        u = self.estado["img"].unidad if self.estado["img"] else "px"
        ur = fc.unidad_reciproca(u)
        for i, ln in enumerate(lineas):
            m = fc.medir(ln)
            tag = f"c{i}"
            self.tabla.insert("", tk.END, iid=str(i), tags=(tag,), values=(
                f"{m['diametro']:.4g} {ur}", f"{m['radio']:.4g} {ur}",
                f"{m['d']:.4g} {u}", f"{m['angulo']:.1f}",
                f"automático ({ln.mancha.senal:.0f} × ruido)" if ln.mancha else "manual", "✕"))
            self.tabla.tag_configure(tag, background=ln.color, foreground=_texto_sobre(ln.color))
        if 0 <= seleccion < len(lineas):
            self.tabla.selection_set(str(seleccion))

    # ------------------------------------------------------------ ayudas

    def _hay_imagen(self) -> bool:
        return self.estado["img"] is not None

    def _confirmar_perder_lineas(self) -> bool:
        if not self.estado["lineas"]:
            return True
        return messagebox.askyesno(
            "Cambiar ROI", "Al cambiar la ROI, la escala o la ventana se borran las líneas medidas. ¿Seguir?")


UNIDADES = ("nm", "µm", "Å")


class _Dialogo(tk.Toplevel):
    """Ventana modal chica con un valor numérico y una unidad."""

    def __init__(self, raiz, titulo: str, mensaje: str, valor: str, unidad: str = "nm"):
        super().__init__(raiz)
        self.title(titulo)
        self.transient(raiz)
        self.resizable(False, False)
        self.resultado = None
        marco = ttk.Frame(self, padding=12)
        marco.pack(fill=tk.BOTH, expand=True)
        ttk.Label(marco, text=mensaje, wraplength=380, justify=tk.LEFT).pack(anchor=tk.W)
        fila = ttk.Frame(marco, padding=(0, 8))
        fila.pack(anchor=tk.W)
        self.var_valor = tk.StringVar(value=valor)
        self.var_unidad = tk.StringVar(value=unidad)
        self.entrada = ttk.Entry(fila, textvariable=self.var_valor, width=12)
        self.entrada.pack(side=tk.LEFT)
        ttk.Combobox(fila, textvariable=self.var_unidad, values=UNIDADES, width=5,
                     state="readonly").pack(side=tk.LEFT, padx=4)
        self.botones = ttk.Frame(marco)
        self.botones.pack(fill=tk.X, pady=(4, 0))
        self.bind("<Return>", lambda e: self.aceptar())
        self.bind("<Escape>", lambda e: self.destroy())

    def mostrar(self):
        self.entrada.focus_set()
        self.entrada.select_range(0, tk.END)
        self.grab_set()
        self.wait_window()

    def _leer(self) -> tuple[float, str] | None:
        try:
            v = float(self.var_valor.get().replace(",", "."))
        except ValueError:
            v = 0
        if v <= 0:
            messagebox.showerror("Escala", "Ingresá un número mayor que 0.", parent=self)
            return None
        return v, self.var_unidad.get()

    def aceptar(self):
        raise NotImplementedError


class DialogoEscala(_Dialogo):
    """Pide el tamaño de píxel, u ofrece calibrar con la barra de escala.

    resultado: ("valor", tamaño, unidad), ("barra",) o None (cancelado).
    """

    def __init__(self, raiz, actual_nm: float | None):
        msg = ("Tamaño de un píxel de la imagen. Si no lo sabés, usá "
               "«Medir la barra de escala» y trazá una línea sobre la barra de la imagen.")
        if actual_nm is None:
            msg = ("La imagen no trae su escala, así que las medidas quedarían en píxeles.\n\n"
                   + msg)
        super().__init__(raiz, "Escala de la imagen", msg,
                         f"{actual_nm:.6g}" if actual_nm else "")
        ttk.Button(self.botones, text="Aceptar", command=self.aceptar).pack(side=tk.LEFT)
        ttk.Button(self.botones, text="Medir la barra de escala",
                   command=self.usar_barra).pack(side=tk.LEFT, padx=6)
        ttk.Button(self.botones, text="Seguir sin escala" if actual_nm is None else "Cancelar",
                   command=self.destroy).pack(side=tk.RIGHT)
        self.mostrar()

    def aceptar(self):
        leido = self._leer()
        if leido:
            self.resultado = ("valor", *leido)
            self.destroy()

    def usar_barra(self):
        self.resultado = ("barra",)
        self.destroy()


class DialogoLargo(_Dialogo):
    """Pide cuánto mide la barra de escala que se trazó. resultado: (valor, unidad) o None."""

    def __init__(self, raiz, largo_px: float):
        super().__init__(raiz, "Largo de la barra de escala",
                         f"La línea trazada mide {largo_px:.1f} px. ¿Cuánto indica la barra "
                         "de escala?", "")
        ttk.Button(self.botones, text="Aceptar", command=self.aceptar).pack(side=tk.LEFT)
        ttk.Button(self.botones, text="Cancelar", command=self.destroy).pack(side=tk.RIGHT)
        self.mostrar()

    def aceptar(self):
        leido = self._leer()
        if leido:
            self.resultado = leido
            self.destroy()


def _texto_sobre(color: str) -> str:
    """Negro o blanco, lo que se lea mejor sobre `color` (#rrggbb)."""
    r, g, b = (int(color[i:i + 2], 16) for i in (1, 3, 5))
    return "black" if 0.299 * r + 0.587 * g + 0.114 * b > 140 else "white"


def main():
    raiz = tk.Tk()
    app = App(raiz)
    if len(sys.argv) > 1:
        abrir = app.abrir_archivo if sys.argv[1].lower().endswith(fa.EXTENSION) else app.abrir
        raiz.after(100, lambda: abrir(sys.argv[1]))
    raiz.mainloop()


if __name__ == "__main__":
    main()
