"""Ventana del analizador XRD: datos de la medición a la izquierda, análisis a la derecha.

Uso (con uv):
    uv run xrd_gui.py [archivo.raw ...]

Los cálculos y las figuras están en xrd_core.py (funciones puras); este archivo solo
maneja la ventana, el mouse y el estado. Ver README.md.
"""

from __future__ import annotations

import sys
import tkinter as tk
from pathlib import Path
from tkinter import colorchooser, filedialog, messagebox, ttk
from typing import NamedTuple

import matplotlib

matplotlib.use("TkAgg")
matplotlib.rcParams["pdf.fonttype"] = 42  # en el .pdf, letras TrueType: el texto queda como texto
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

import guardado
import xrd_core as dx
import metodologia as mt
from pantalla_como import PantallaComo
from ventana_fases import VentanaCOD, VentanaLocal

EXTENSION = ".anaxrd"  # archivo de análisis
FACTOR_ZOOM = 1.25  # por cada paso de la rueda
COLUMNAS = (("n", "N.º", 40), ("tt", "2θ (°)", 125), ("d", "d (Å)", 65), ("i", "I rel. (%)", 70),
            ("w", "Ancho (°)", 70), ("s", "Señal/ruido", 80), ("fase", "Fase", 130),
            ("hkl", "hkl", 80), ("dif", "Dif. en d (%)", 90), ("oc", "I med./calc.", 85),
            ("nota", "Observaciones", 250))
AYUDA_K = ("Cuántas veces tiene que sobresalir un pico respecto del ruido para contarlo.\n"
           "Más bajo: encuentra picos más débiles, pero también falsos. Más alto: solo los claros.")
AYUDA_FONDO = ("El fondo no sigue nada más angosto que este valor.\n"
               "Más bajo: se pega más a los datos (puede incluir picos anchos en el fondo). "
               "Más alto: más rígido.")
AYUDA_TOL = ("Cuánto puede diferir la distancia d medida de la de la ficha para aceptar ese plano.\n"
             "Ejemplo: con 1 %, una línea de d = 2,50 Å acepta picos entre 2,475 y 2,525 Å.")


# ------------------------------------------------- estado (funciones puras)


class Hoja(NamedTuple):
    """Un difractograma abierto con su análisis."""
    medicion: dx.Medicion
    color: str
    nombre: str  # en la leyenda
    picos: tuple[dx.Pico, ...] = ()
    fases: tuple[dx.FaseXRD, ...] = ()
    k: float = dx.K_DEFECTO  # umbral con que se buscaron los picos
    con_fondo: bool = False


def color_libre(hojas: tuple[Hoja, ...]) -> str:
    """El primer color que no usa otro difractograma."""
    usados = [h.color for h in hojas]
    return next((c for c in dx.COLORES if c not in usados), dx.COLORES[len(hojas) % len(dx.COLORES)])


def reemplazar(tupla: tuple, i: int, valor) -> tuple:
    """Copia de la lista con un elemento cambiado."""
    return tupla[:i] + (valor,) + tupla[i + 1:]


def mover(tupla: tuple, i: int, paso: int) -> tuple:
    """Intercambia con el vecino; si no hay vecino, devuelve la misma tupla."""
    j = i + paso
    if not (tupla and 0 <= j < len(tupla)):
        return tupla
    lista = list(tupla)
    lista[i], lista[j] = lista[j], lista[i]
    return tuple(lista)


def con_medicion(h: Hoja, m: dx.Medicion) -> Hoja:
    """Cambia la medición (longitud de onda, fondo) y recalcula picos y fases."""
    picos = dx.ajustar(m, [p.dos_theta for p in h.picos], [p.origen for p in h.picos])
    fases = h.fases if m.radiacion == h.medicion.radiacion else tuple(
        dx.reflexiones_fase(f.fase, m.radiacion.ka1, float(m.x[0]), float(m.x[-1]))
        for f in h.fases)
    return h._replace(medicion=m, picos=picos, fases=fases)


def traza(h: Hoja, tolerancia: float) -> dx.Traza:
    """El difractograma comparado con sus fases, listo para dibujar."""
    return dx.Traza(h.medicion, h.picos, h.fases, dx.indexar(h.picos, h.fases, tolerancia),
                    h.color, h.nombre, h.con_fondo)


def con_fase_coloreada(colores: dict[str, str], ruta: Path) -> dict[str, str]:
    """Le da a la fase un color que no esté usado."""
    if str(ruta) in colores:
        return colores
    libre = next((c for c in dx.COLORES_FASE if c not in colores.values()),
                 dx.COLORES_FASE[len(colores) % len(dx.COLORES_FASE)])
    return {**colores, str(ruta): libre}


def limites_zoom(lim: tuple[float, float], centro: float, factor: float) -> tuple[float, float]:
    """Límites de un eje después de acercar o alejar alrededor de un punto."""
    return centro - (centro - lim[0]) / factor, centro + (lim[1] - centro) / factor


def _incluir(rutas, carpeta: str) -> dict[str, str]:
    """Nombre de cada archivo adentro del análisis: ruta original -> carpeta/número/nombre."""
    return {r: f"{carpeta}/{i}/{Path(r).name}" for i, r in enumerate(dict.fromkeys(rutas))}


def empaquetar(hojas: tuple[Hoja, ...], colores: dict[str, str], fuentes: dict[str, bytes]
               ) -> tuple[dict, dict[str, bytes]]:
    """(datos, archivos) para guardado.escribir_analisis."""
    mediciones = _incluir((str(h.medicion.ruta) for h in hojas), "mediciones")
    fases = _incluir((str(f.fase.ruta) for h in hojas for f in h.fases), "fases")
    datos = {
        "archivos": {nombre: ruta for ruta, nombre in (mediciones | fases).items()},
        "colores": {fases[r]: c for r, c in colores.items() if r in fases},
        "hojas": [{"medicion": mediciones[str(h.medicion.ruta)],
                   "radiacion": h.medicion.radiacion._asdict(), "suavidad": h.medicion.suavidad,
                   "metodo_fondo": h.medicion.metodo_fondo,
                   "metodo_picos": h.medicion.metodo_picos,
                   "criterios": h.medicion.criterios._asdict(),
                   "color": h.color, "nombre": h.nombre, "k": h.k,
                   "con_fondo": h.con_fondo,
                   "picos": [p._asdict() for p in h.picos],
                   "fases": [fases[str(f.fase.ruta)] for f in h.fases]} for h in hojas]}
    return datos, {n: fuentes[r] for r, n in (mediciones | fases).items()}


def desempaquetar(datos: dict, archivos: dict[str, bytes]
                  ) -> tuple[tuple[Hoja, ...], dict[str, str], dict[str, bytes]]:
    """(hojas, colores, fuentes) de un análisis guardado. Los picos no se vuelven a ajustar."""
    originales = {n: Path(r) for n, r in datos["archivos"].items()}
    leidas = {n: guardado.leer_desde(archivos[n], n, dx.cr.leer_cif)._replace(ruta=r)
              for n, r in originales.items() if n.startswith("fases/")}

    def hoja(d: dict) -> Hoja:
        n = d["medicion"]
        m = guardado.leer_desde(archivos[n], n, dx.leer)._replace(
            ruta=originales[n], radiacion=dx.Radiacion(**d["radiacion"]), suavidad=d["suavidad"],
            metodo_fondo=d.get("metodo_fondo", "arPLS"),
            metodo_picos=d.get("metodo_picos", "pseudo-Voigt"),
            criterios=dx.Criterios(**d.get("criterios", {})))
        fases = tuple(dx.reflexiones_fase(leidas[f], m.radiacion.ka1, float(m.x[0]),
                                          float(m.x[-1])) for f in d["fases"])
        return Hoja(m, d["color"], d["nombre"], tuple(dx.Pico(**p) for p in d["picos"]), fases,
                    d["k"], d.get("con_fondo", bool(d["picos"])))

    return (tuple(hoja(d) for d in datos["hojas"]),
            {str(originales[n]): c for n, c in datos["colores"].items()},
            {str(r): archivos[n] for n, r in originales.items()})


# ------------------------------------------------------------- aplicación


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
                 bd=1, padx=6, pady=4).pack()

    def ocultar(self, _=None):
        if self.globo is not None:
            self.globo.destroy()
            self.globo = None


class App:
    """La ventana principal."""
    def __init__(self, raiz: tk.Tk):
        self.raiz = raiz
        self.hojas: tuple[Hoja, ...] = ()
        self.activa = 0
        self.estilo = dx.Estilo()
        self.colores: dict[str, str] = {}  # de cada fase, según su .cif
        self.traza: dx.Traza | None = None
        self.eje = None
        self.completa = None  # límites de la vista completa
        self.dueno = None  # datos dibujados, para conservar el zoom
        self.pico_elegido: int | None = None
        self.arrastre = None  # ("mover" | "comentario" | "borde", datos del comienzo)
        self.guia = None  # línea que sigue al mouse al cambiar el alto de las fases
        self.ventana_aspecto = None
        self.ventana_criterios = None
        self.fuentes: dict[str, bytes] = {}  # contenido de los .raw y .cif abiertos
        self.archivo: Path | None = None  # archivo de análisis en uso
        self.elementos = ""  # los últimos que se buscaron
        self.ultimo = None  # lo último guardado, para avisar si hay cambios
        raiz.title("Indexador de difractogramas")
        raiz.geometry(f"{min(1500, raiz.winfo_screenwidth() - 40)}x"
                      f"{min(900, raiz.winfo_screenheight() - 90)}+10+10")
        ttk.Style(raiz).theme_use("clam")
        self.var_estado = tk.StringVar(value="Abrí uno o varios .raw para empezar.")
        self._armar_izquierda()
        self.etiqueta_estado = ttk.Label(raiz, textvariable=self.var_estado, padding=(8, 4),
                                         wraplength=1050)
        self.etiqueta_estado.pack(side=tk.BOTTOM, fill=tk.X)
        self._armar_analisis()
        self.como = PantallaComo(raiz)
        raiz.bind("<Control-s>", lambda e: self.guardar_analisis())
        raiz.bind("<Delete>", lambda e: None if isinstance(e.widget, (tk.Entry, ttk.Entry))
                  else self.quitar_pico())

    # ------------------------------------------------------------ widgets

    def _armar_izquierda(self):
        f = ttk.Frame(self.raiz, padding=6)
        f.pack(side=tk.LEFT, fill=tk.Y)
        ttk.Button(f, text="Abrir .raw / .xy…", command=self.abrir).pack(fill=tk.X)
        fila = ttk.Frame(f)
        fila.pack(fill=tk.X, pady=(4, 0))
        for texto, orden in (("Abrir análisis…", self.abrir_analisis),
                             ("Guardar análisis", self.guardar_analisis),
                             ("Guardar como…", lambda: self.guardar_analisis(True))):
            ttk.Button(fila, text=texto, command=orden).pack(side=tk.LEFT, fill=tk.X, expand=True)
        ttk.Label(f, text="Difractogramas", padding=(0, 8, 0, 2)).pack(anchor=tk.W)
        self.lista = tk.Listbox(f, height=7, exportselection=False)
        self.lista.pack(fill=tk.X)
        self.lista.bind("<<ListboxSelect>>", lambda e: self.elegir_hoja())
        fila = ttk.Frame(f)
        fila.pack(fill=tk.X, pady=4)
        for texto, orden in (("▲", lambda: self.mover_hoja(-1)), ("▼", lambda: self.mover_hoja(1)),
                             ("Cerrar", self.cerrar_hoja)):
            ttk.Button(fila, text=texto, width=3 if len(texto) == 1 else 8,
                       command=orden).pack(side=tk.LEFT, padx=1)
        ttk.Label(f, text="Datos de la medición", padding=(0, 8, 0, 2)).pack(anchor=tk.W)
        self.arbol_datos = ttk.Treeview(f, columns=("dato", "valor"), show="headings")
        for c, t, w in (("dato", "Dato", 205), ("valor", "Valor", 165)):
            self.arbol_datos.heading(c, text=t)
            self.arbol_datos.column(c, width=w, anchor=tk.W)
        self.arbol_datos.pack(fill=tk.BOTH, expand=True)

    @staticmethod
    def _grupo(padre, titulo: str) -> ttk.LabelFrame:
        """Recuadro con título para juntar los botones de una misma tarea."""
        g = ttk.LabelFrame(padre, text=titulo, padding=(6, 2, 6, 4))
        g.pack(side=tk.LEFT, padx=(0, 6), fill=tk.Y)
        return g

    def _campo(self, padre, texto, var, lo, hi, paso, ayuda, orden):
        rotulo = ttk.Label(padre, text=texto)
        rotulo.pack(side=tk.LEFT, padx=(10, 2))
        caja = ttk.Spinbox(padre, from_=lo, to=hi, increment=paso, width=5, textvariable=var,
                           command=orden)
        caja.pack(side=tk.LEFT)
        caja.bind("<Return>", lambda e: orden())
        Ayuda(rotulo, ayuda)
        Ayuda(caja, ayuda)

    def _metodo(self, padre, metodos) -> tk.StringVar:
        var = tk.StringVar(value=next(iter(metodos)))
        caja = ttk.Combobox(padre, textvariable=var, values=tuple(metodos), state="readonly",
                            width=11)
        caja.pack(side=tk.LEFT, padx=(4, 0))
        Ayuda(caja, "Método de cálculo.")
        return var

    def _boton_como(self, padre, paso: str):
        b = ttk.Button(padre, text="Ver cómo", width=9, command=lambda: self.ver_como(paso))
        b.pack(side=tk.LEFT, padx=(4, 0))
        Ayuda(b, "Muestra el cálculo paso a paso con estos datos.")

    def ver_como(self, paso: str = ""):
        """Pantalla «¿Cómo se hizo?». `paso`: "fondo", "picos" o "fases"; "" = el pico elegido."""
        if not self._con_hoja() or self._tolerancia() is None:
            return
        h = self.hoja
        falta = ("Primero calculá el fondo." if paso == "fondo" and not h.con_fondo else
                 "Primero buscá los picos." if paso == "picos" and not h.picos else
                 "Primero agregá una fase." if paso == "fases" and not h.fases else "")
        if falta:
            messagebox.showinfo("¿Cómo se hizo?", falta)
            return
        pasos = mt.pasos_xrd(self.traza, self.colores, h.k, self._tolerancia())
        lugar = {"fondo": 1, "picos": 2, "fases": 4 + len(h.picos)}.get(paso, 0)
        if not paso and self.pico_elegido is not None:
            lugar = 4 + self.pico_elegido
        self.como.abrir(pasos, lugar)

    def _armar_analisis(self):
        p = ttk.Frame(self.raiz)
        p.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.var_k = tk.StringVar(value=f"{dx.K_DEFECTO:g}")
        self.var_fondo = tk.StringVar(value=f"{dx.SUAVIDAD_FONDO:g}")
        self.var_tol = tk.StringVar(value=f"{dx.TOLERANCIA_DEFECTO:g}")
        self.var_ka1, self.var_ka2 = tk.StringVar(), tk.StringVar()

        f1 = ttk.Frame(p, padding=(4, 4, 4, 0))
        f1.pack(side=tk.TOP, fill=tk.X)
        g = self._grupo(f1, "Fondo")
        ttk.Button(g, text="Calcular fondo", command=self.cambiar_fondo).pack(side=tk.LEFT)
        self.var_metodo_fondo = self._metodo(g, dx.METODOS_FONDO)
        self._campo(g, "Suavidad (°)", self.var_fondo, 1, 60, 1, AYUDA_FONDO, self.cambiar_fondo)
        self._boton_como(g, "fondo")
        g = self._grupo(f1, "Picos")
        ttk.Button(g, text="Buscar picos", command=self.buscar).pack(side=tk.LEFT)
        self.var_metodo_picos = self._metodo(g, dx.METODOS_PICOS)
        self._campo(g, "Altura mínima (× ruido)", self.var_k, 3, 50, 0.5, AYUDA_K, self.buscar)
        b = ttk.Button(g, text="Criterios del ajuste…", command=self.criterios)
        b.pack(side=tk.LEFT, padx=(6, 0))
        Ayuda(b, "Cuándo se acepta el ajuste de un pico: corrimiento, ancho y altura.")
        self._boton_como(g, "picos")
        ttk.Button(g, text="Quitar pico", command=self.quitar_pico).pack(side=tk.LEFT, padx=(6, 0))

        f2 = ttk.Frame(p, padding=(4, 2, 4, 0))
        f2.pack(side=tk.TOP, fill=tk.X)
        f2 = self._grupo(f2, "Fases")
        ttk.Button(f2, text="Agregar fase (.cif)…", command=self.agregar_fase).pack(side=tk.LEFT)
        ttk.Button(f2, text="Sugerir de mi base…", command=self.sugerir).pack(side=tk.LEFT, padx=4)
        ttk.Button(f2, text="Buscar en COD…", command=lambda: self.sugerir(VentanaCOD)
                   ).pack(side=tk.LEFT)
        self.combo = ttk.Combobox(f2, state="readonly", width=26)
        self.combo.pack(side=tk.LEFT, padx=4)
        ttk.Button(f2, text="Quitar fase", command=self.quitar_fase).pack(side=tk.LEFT)
        self._campo(f2, "Diferencia máx. con la ficha (% en d)", self.var_tol, 0.2, 5, 0.1,
                    AYUDA_TOL, self.dibujar)
        self._boton_como(f2, "fases")

        f3 = ttk.Frame(p, padding=(4, 2, 4, 4))
        f3.pack(side=tk.TOP, fill=tk.X)
        g = self._grupo(f3, "Longitud de onda")
        ttk.Label(g, text="Kα1, Kα2 (Å)").pack(side=tk.LEFT, padx=(0, 2))
        for var in (self.var_ka1, self.var_ka2):
            caja = ttk.Entry(g, width=8, textvariable=var)
            caja.pack(side=tk.LEFT, padx=1)
            caja.bind("<Return>", lambda e: self.cambiar_onda())
        ttk.Button(g, text="Aplicar", width=7, command=self.cambiar_onda).pack(side=tk.LEFT, padx=2)
        g = self._grupo(f3, "Gráfico")
        for texto, orden in (("Aspecto…", self.aspecto), ("Ver todo", self.ver_todo),
                             ("Guardar individual…", lambda: self.guardar_grafico(False)),
                             ("Guardar apilado…", lambda: self.guardar_grafico(True))):
            ttk.Button(g, text=texto, command=orden).pack(side=tk.LEFT, padx=(0, 4))
        g = self._grupo(f3, "Resultados")
        for texto, orden in (("¿Cómo se hizo?", self.ver_como),
                             ("Exportar (carpeta)…", self.guardar),
                             ("Exportar .xy…", self.exportar)):
            ttk.Button(g, text=texto, command=orden).pack(side=tk.LEFT, padx=(0, 4))

        marco = ttk.Frame(p)
        marco.pack(side=tk.BOTTOM, fill=tk.X)
        self.tabla = ttk.Treeview(marco, columns=[c for c, _, _ in COLUMNAS], show="headings",
                                  height=9, selectmode="browse")
        for c, t, w in COLUMNAS:
            self.tabla.heading(c, text=t)
            self.tabla.column(c, width=w, anchor=tk.W if c == "nota" else tk.CENTER,
                              stretch=c == "nota")
        barra = ttk.Scrollbar(marco, command=self.tabla.yview)
        self.tabla.configure(yscrollcommand=barra.set)
        barra.pack(side=tk.RIGHT, fill=tk.Y)
        self.tabla.pack(side=tk.LEFT, fill=tk.X, expand=True)
        self.tabla.bind("<<TreeviewSelect>>", lambda e: self.elegir_pico())
        ttk.Label(p, foreground="#555", padding=(6, 1), text=(
            "Rueda: zoom en 2θ   ·   Ctrl + rueda: zoom vertical   ·   Arrastrar: mover   ·   "
            "Doble clic: ver todo   ·   Clic derecho: agregar o quitar un pico   ·   "
            "Arrastrar el borde de las fases: su alto   ·   Arrastrar el comentario: moverlo")
                  ).pack(side=tk.BOTTOM, fill=tk.X)

        self.canvas = FigureCanvasTkAgg(Figure(), master=p)
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        for evento, orden in (("button_press_event", self.apretar),
                              ("motion_notify_event", self.arrastrar),
                              ("button_release_event", self.soltar),
                              ("scroll_event", self.rueda),
                              ("resize_event", self.redimensionar)):
            self.canvas.mpl_connect(evento, orden)

    # ------------------------------------------------------------- ayudas

    @property
    def hoja(self) -> Hoja | None:
        return self.hojas[self.activa] if self.hojas else None

    def _estado(self, texto: str, aviso: str = ""):
        self.var_estado.set(texto + (f"   ⚠ {aviso}" if aviso else ""))
        self.etiqueta_estado.configure(foreground="#a00000" if aviso else "black")

    def _numero(self, var: tk.StringVar, nombre: str, lo: float, hi: float) -> float | None:
        try:
            v = float(var.get().replace(",", "."))
            if not lo <= v <= hi:
                raise ValueError
            return v
        except ValueError:
            messagebox.showerror("Valor no válido",
                                 f"{nombre} tiene que ser un número entre {lo:g} y {hi:g}.")
            return None

    def _tolerancia(self) -> float | None:
        return self._numero(self.var_tol, "La diferencia máxima", 0.05, 10)

    def _cambiar(self, hoja: Hoja):
        self.hojas = reemplazar(self.hojas, self.activa, hoja)

    def _con_hoja(self) -> bool:
        if not self.hojas:
            messagebox.showinfo("XRD", "Primero abrí un difractograma.")
        return bool(self.hojas)

    # ------------------------------------------------- lista de archivos

    def abrir(self, rutas=None):
        rutas = rutas or filedialog.askopenfilenames(
            title="Abrir difractogramas", filetypes=[
                ("Difractogramas", "*.raw *.xy *.dat *.txt *.asc"), ("Todos", "*.*")])
        errores, avisos = [], []
        for r in rutas:
            try:
                m = dx.leer(r)
                self.fuentes[str(m.ruta)] = m.ruta.read_bytes()
            except Exception as e:  # noqa: BLE001
                errores.append(f"{Path(r).name}: {e}")
                continue
            avisos += m.avisos
            self.hojas += (Hoja(m, color_libre(self.hojas), m.nombre),)
            self.activa = len(self.hojas) - 1
        if errores:
            messagebox.showerror("No se pudo abrir", "\n\n".join(errores))
        if self.hojas and len(errores) < len(rutas):
            self.hoja_cambiada()
            self._estado("Empezá por «Calcular fondo» o andá directo a «Buscar picos».", " ".join(dict.fromkeys(avisos)))

    def hoja_cambiada(self):
        """Refresca la lista y todo lo que depende del difractograma activo."""
        self.lista.delete(0, tk.END)
        for i, h in enumerate(self.hojas):
            self.lista.insert(tk.END, h.nombre)
            self.lista.itemconfig(i, foreground=h.color, selectforeground=h.color,
                                  selectbackground="#dddddd")
        self.pico_elegido = None
        self.arbol_datos.delete(*self.arbol_datos.get_children())
        if self.hojas:
            self.lista.selection_set(self.activa)
            m = self.hoja.medicion
            self.var_ka1.set(f"{m.radiacion.ka1:.5f}")
            self.var_ka2.set(f"{m.radiacion.ka2:.5f}")
            self.var_k.set(f"{self.hoja.k:g}")
            self.var_fondo.set(f"{m.suavidad:g}")
            self.var_metodo_fondo.set(m.metodo_fondo)
            self.var_metodo_picos.set(m.metodo_picos)
            for par in m.datos:
                self.arbol_datos.insert("", tk.END, values=par)
        self.dibujar()
        if self.ventana_aspecto is not None:
            self.ventana_aspecto.refrescar_colores()
        if self.ventana_criterios is not None:
            self.ventana_criterios.refrescar()

    def elegir_hoja(self):
        sel = self.lista.curselection()
        if sel and sel[0] != self.activa:
            self.activa = sel[0]
            self.hoja_cambiada()

    def mover_hoja(self, paso: int):
        nuevas = mover(self.hojas, self.activa, paso)
        if nuevas is not self.hojas:
            self.hojas, self.activa = nuevas, self.activa + paso
            self.hoja_cambiada()

    def cerrar_hoja(self):
        if self.hojas:
            self.hojas = self.hojas[:self.activa] + self.hojas[self.activa + 1:]
            self.activa = max(0, min(self.activa, len(self.hojas) - 1))
            self.hoja_cambiada()

    # ------------------------------------------------------------- dibujo

    def _vista(self):
        """Límites que eligió el usuario con el zoom, o None si ve todo."""
        if self.eje is None or self.hoja is None or self.dueno is not self.hoja.medicion.y:
            return None
        ahora = (self.eje.get_xlim(), self.eje.get_ylim())
        return None if ahora == self.completa else ahora

    def dibujar(self):
        """Redibuja el gráfico y la tabla, conservando el zoom."""
        h, fig = self.hoja, self.canvas.figure
        if h is None:
            fig.clear()
            self.canvas.draw_idle()
            self.tabla.delete(*self.tabla.get_children())
            self.combo.configure(values=())
            self.combo.set("")
            self.traza = self.eje = None
            return
        tol = self._tolerancia()
        if tol is None:
            return
        self.traza = traza(h, tol)
        vista, completa_antes = self._vista(), self.completa
        self.eje = dx.dibujar(fig, (self.traza,), self.colores, self.estilo, self.pico_elegido)[0]
        self.completa = (self.eje.get_xlim(), self.eje.get_ylim())
        self.dueno = h.medicion.y
        if vista:
            self.eje.set_xlim(vista[0])
            if vista[1] != completa_antes[1]:  # solo si hubo zoom vertical
                self.eje.set_ylim(vista[1])
        self.canvas.draw_idle()
        self._llenar_tabla()

    def _llenar_tabla(self):
        h, ind = self.hoja, self.traza.indexado
        self.tabla.delete(*self.tabla.get_children())
        nombres = [f"{f.fase.nombre} ({f.fase.ruta.name})" for f in h.fases]
        self.combo.configure(values=nombres)
        if self.combo.get() not in nombres:
            self.combo.set(nombres[-1] if nombres else "")
        mayor = max((p.area for p in h.picos), default=1)
        for k, f in enumerate(h.fases):
            self.tabla.tag_configure(f"f{k}", foreground=dx.color_fase(self.colores, f))
        for i, (p, a) in enumerate(zip(h.picos, ind.asignaciones)):
            f = h.fases[a.fase] if a else None
            err = f" ± {dx._coma(p.err_dos_theta, 3)}" if p.ajustado else ""
            notas = [("dudoso: " + a.dudoso) if a and a.dudoso else "",
                     "" if p.ajustado else "sin ajuste", "a mano" if p.origen == "manual" else "",
                     ("también: " + ind.otros[i]) if ind.otros[i] else ""]
            self.tabla.insert("", tk.END, iid=str(i), tags=(f"f{a.fase}",) if a else (), values=(
                i + 1, dx._coma(p.dos_theta, 3) + err, dx._coma(p.d, 3),
                dx._coma(100 * p.area / mayor, 1), dx._coma(p.fwhm, 2), dx._coma(p.senal, 1),
                f.fase.nombre if f else ("sin asignar" if h.fases else ""),
                f.hkl[a.linea] if f else "", dx._coma(a.diferencia, 2) if a else "",
                dx._coma(a.obs_calc, 2) if a and a.obs_calc == a.obs_calc else "",
                "; ".join(n for n in notas if n)))
        if h.fases:
            self._estado("   ".join(
                f"{f.fase.nombre}: {s.explicados} picos"
                + (f", celda medida {dx.texto_celda_medida(s.celda)}" if s.celda else "")
                + f" (respecto de la ficha: {dx.texto_corrimiento(s.corrimiento)})"
                + (f", faltan {', '.join(s.faltan)}" if s.faltan else "") + "."
                for f, s in zip(h.fases, ind.resumen)),
                " ".join(f"{f.fase.ruta.name}: {f.fase.aviso}" for f in h.fases if f.fase.aviso))
        elif h.picos:
            self._estado(f"{len(h.picos)} picos. Agregá una fase (.cif) o buscala en tu base o en COD.")

    def ver_todo(self):
        if self.eje is not None:
            self.eje.set_xlim(self.completa[0])
            self.eje.set_ylim(self.completa[1])
            self.canvas.draw_idle()

    # -------------------------------------------------------------- mouse

    def redimensionar(self, _):
        if self.eje is not None:
            dx.acomodar(self.canvas.figure, self.estilo)

    def rueda(self, ev):
        if self.eje is None or ev.inaxes is None:
            return
        factor = FACTOR_ZOOM if ev.button == "up" else 1 / FACTOR_ZOOM
        if ev.guiEvent is not None and ev.guiEvent.state & 0x4:  # Ctrl
            if ev.inaxes is self.eje:
                self.eje.set_ylim(limites_zoom(self.eje.get_ylim(), ev.ydata, factor))
        else:
            a, b = limites_zoom(self.eje.get_xlim(), ev.xdata, factor)
            lo, hi = self.completa[0]
            if b - a > 0.2:
                self.eje.set_xlim(max(a, lo), min(b, hi))
        self.canvas.draw_idle()

    def _comentario(self):
        """El texto del comentario en el gráfico, o None."""
        if self.eje is None:
            return None
        return next((t for t in self.eje.artists if t.get_gid() == "comentario"), None)

    def _ejes_fases(self) -> list:
        """Los paneles de las fases, debajo del difractograma."""
        return [ax for ax in self.canvas.figure.axes if ax is not self.eje]

    def _en_borde(self, ev) -> bool:
        """True si el mouse está sobre el borde entre el difractograma y sus fases."""
        fases = self._ejes_fases()
        return bool(fases) and ev.y is not None and abs(ev.y - fases[0].bbox.y1) <= 5

    def apretar(self, ev):
        if self.eje is None or ev.x is None:
            return
        comentario = self._comentario()
        if ev.button == 1 and not ev.dblclick and self._en_borde(ev):
            fases = self._ejes_fases()
            self.arrastre = ("borde", ev.y, self.eje.bbox.height, fases[0].bbox.height, len(fases))
            self.guia = self.canvas.figure.add_artist(Line2D(
                [0, 1], [ev.y / self.canvas.figure.bbox.height] * 2, color="#888", lw=1, ls="--"))
            return
        if (ev.button == 1 and not ev.dblclick and comentario
                and comentario.get_window_extent().contains(ev.x, ev.y)):
            self.arrastre = ("comentario", ev.x, ev.y, comentario.xybox)
            return
        if ev.inaxes is None:
            return
        if ev.button == 1 and ev.dblclick:
            self.arrastre = None
            self.ver_todo()
        elif ev.button == 1:
            self.arrastre = ("mover", ev.x, ev.y, self.eje.get_xlim(), self.eje.get_ylim(),
                             ev.inaxes is self.eje)
        elif ev.button == 3 and ev.inaxes is self.eje:
            self.menu_picos(float(ev.xdata))

    def _cursor(self, ev):
        """Flecha doble sobre el borde de las fases; mano sobre el comentario."""
        comentario = self._comentario()
        cursor = ("sb_v_double_arrow" if self._en_borde(ev) else
                  "fleur" if comentario and comentario.get_window_extent().contains(ev.x, ev.y)
                  else "")
        widget = self.canvas.get_tk_widget()
        if widget.cget("cursor") != cursor:
            widget.configure(cursor=cursor)

    def arrastrar(self, ev):
        if self.eje is None or ev.x is None:
            return
        if self.arrastre is None:
            self._cursor(ev)
            return
        tipo, *datos = self.arrastre
        if tipo == "borde":
            self.guia.set_ydata([ev.y / self.canvas.figure.bbox.height] * 2)
            self.canvas.draw_idle()
            return
        if tipo == "comentario":
            x0, y0, (px, py) = datos
            caja = self.eje.bbox
            c = self._comentario()
            c.xy = c.xybox = (px + (ev.x - x0) / caja.width, py + (ev.y - y0) / caja.height)
            self.canvas.draw_idle()
            return
        x0, y0, xl, yl, vertical = datos
        caja = self.eje.bbox
        mx = (ev.x - x0) / caja.width * (xl[1] - xl[0])
        my = (ev.y - y0) / caja.height * (yl[1] - yl[0])
        lo, hi = self.completa[0]
        mx = min(max(mx, xl[1] - hi), xl[0] - lo)  # sin salirse de los datos
        self.eje.set_xlim(xl[0] - mx, xl[1] - mx)
        if vertical and yl != self.completa[1]:
            self.eje.set_ylim(yl[0] - my, yl[1] - my)
        self.canvas.draw_idle()

    def soltar(self, ev):
        arrastre, self.arrastre = self.arrastre, None
        if arrastre is None:
            return
        tipo, *datos = arrastre
        if tipo == "comentario":
            x, y = self._comentario().xybox
            self.estilo = self.estilo._replace(comentario_x=round(x, 4), comentario_y=round(y, 4))
        elif tipo == "borde":
            self.guia.remove()
            self.guia = None
            if ev.y is not None:
                y0, alto_traza, alto_fase, n = datos
                movido = ev.y - y0  # hacia arriba: fases más altas
                traza_px, fase_px = alto_traza - movido, alto_fase + movido / n
                if traza_px > 20 and fase_px > 5:
                    nuevo = min(10.0, max(0.5, self.estilo.alto_cm * fase_px / traza_px))
                    self.estilo = self.estilo._replace(alto_fase_cm=round(nuevo, 1))
                    if self.ventana_aspecto is not None:
                        self.ventana_aspecto.vars["alto_fase_cm"].set(f"{self.estilo.alto_fase_cm:g}")
            self.dibujar()

    def menu_picos(self, t: float):
        h = self.hoja
        cerca = min(range(len(h.picos)), key=lambda i: abs(h.picos[i].dos_theta - t), default=None)
        menu = tk.Menu(self.raiz, tearoff=0)
        menu.add_command(label=f"Agregar pico cerca de {dx._coma(t, 2)}°",
                         command=lambda: self.agregar_pico(t))
        if cerca is not None and abs(h.picos[cerca].dos_theta - t) < 1:
            menu.add_command(label=f"Quitar el pico de {dx._coma(h.picos[cerca].dos_theta, 2)}°",
                             command=lambda: self.quitar_pico(cerca))
        menu.tk_popup(self.raiz.winfo_pointerx(), self.raiz.winfo_pointery())

    # -------------------------------------------------------------- picos

    def _con_metodos(self, m: dx.Medicion) -> dx.Medicion:
        return m._replace(metodo_fondo=self.var_metodo_fondo.get(),
                          metodo_picos=self.var_metodo_picos.get())

    def buscar(self):
        if not self._con_hoja():
            return
        k = self._numero(self.var_k, "La altura mínima", 2, 1000)
        s = self._numero(self.var_fondo, "La suavidad del fondo", 0.5, 500)
        if k is None or s is None:
            return
        h = self.hoja
        m = self._con_metodos(h.medicion)._replace(suavidad=s)
        manuales = [p.dos_theta for p in h.picos if p.origen == "manual"]
        picos = dx.buscar_picos(m, k)
        for t in manuales:  # los agregados a mano se conservan
            picos = dx.agregar_pico(m, picos, t)
        self.pico_elegido = None
        self._cambiar(h._replace(medicion=m, picos=picos, k=k, con_fondo=True))
        self.dibujar()
        if not picos:
            self._estado("No se encontraron picos. Probá con una altura mínima menor.")

    def cambiar_fondo(self):
        if not self._con_hoja():
            return
        s = self._numero(self.var_fondo, "La suavidad del fondo", 0.5, 500)
        if s is not None:
            h = con_medicion(self.hoja, self._con_metodos(self.hoja.medicion)._replace(suavidad=s))
            self._cambiar(h._replace(con_fondo=True))
            self.dibujar()
            if not h.picos:
                self._estado("Fondo calculado. «Ver cómo» muestra los pasos. Sigue: «Buscar picos».")

    def elegir_pico(self):
        sel = self.tabla.selection()
        i = int(sel[0]) if sel else None
        if i is not None and i != self.pico_elegido:
            self.pico_elegido = i
            self.dibujar()
            self.tabla.selection_set(str(i))
            self.tabla.see(str(i))

    def quitar_pico(self, i: int | None = None):
        i = self.pico_elegido if i is None else i
        h = self.hoja
        if h is None or i is None or i >= len(h.picos):
            self._estado("Elegí primero un pico en la tabla.")
            return
        self.pico_elegido = None
        self._cambiar(h._replace(picos=dx.quitar_pico(h.medicion, h.picos, i)))
        self.dibujar()

    def agregar_pico(self, t: float):
        h = self.hoja
        picos = dx.agregar_pico(h.medicion, h.picos, t)
        if len(picos) == len(h.picos):
            self._estado("Ese pico ya está en la tabla.")
            return
        self.pico_elegido = None
        self._cambiar(h._replace(picos=picos))
        self.dibujar()

    def cambiar_onda(self):
        if not self._con_hoja():
            return
        a = self._numero(self.var_ka1, "Kα1", 0.1, 5)
        b = a and self._numero(self.var_ka2, "Kα2", 0.1, 5)
        if not (a and b):
            return
        if not a <= b < 1.02 * a:
            messagebox.showerror("Valor no válido", "Kα2 tiene que ser apenas mayor que Kα1.")
            return
        m = self.hoja.medicion
        rad = m.radiacion._replace(ka1=a, ka2=b, origen="elegida por el usuario")
        try:
            self._cambiar(con_medicion(self.hoja, m._replace(radiacion=rad)))
        except ValueError as e:
            messagebox.showerror("Longitud de onda", str(e))
            return
        self.dibujar()

    # -------------------------------------------------------------- fases

    def agregar_fase(self):
        if not self._con_hoja():
            return
        rutas = filedialog.askopenfilenames(
            title="Elegir fases (.cif)",
            initialdir=str(guardado.carpeta_fases() or self.hoja.medicion.ruta.parent),
            filetypes=[("CIF", "*.cif"), ("Todos", "*.*")])
        for r in rutas:
            try:
                self.sumar_fase(dx.cargar_fase(r, self.hoja.medicion))
            except Exception as e:  # noqa: BLE001
                messagebox.showerror("No se pudo leer el .cif", f"{Path(r).name}: {e}")

    def sumar_fase(self, fase: dx.FaseXRD):
        h = self.hoja
        if any(f.fase.ruta == fase.fase.ruta for f in h.fases):
            self._estado("Esa fase ya está agregada.")
            return
        self.fuentes.setdefault(str(fase.fase.ruta), fase.fase.ruta.read_bytes())
        self.colores = con_fase_coloreada(self.colores, fase.fase.ruta)
        self._cambiar(h._replace(fases=h.fases + (fase,)))
        self.combo.set("")
        self.dibujar()
        if self.ventana_aspecto is not None:
            self.ventana_aspecto.refrescar_colores()

    def quitar_fase(self):
        i = self.combo.current()
        if self.hoja and i >= 0:
            self._cambiar(self.hoja._replace(fases=self.hoja.fases[:i] + self.hoja.fases[i + 1:]))
            self.dibujar()
            if not self.hoja.fases:
                self._estado("Sin fases.")

    def sugerir(self, ventana=VentanaLocal):
        if not self._con_hoja():
            return
        if not self.hoja.picos:
            self.buscar()
        if self.hoja.picos:
            ventana(self)

    # ----------------------------------------------- archivo de análisis

    def _datos(self) -> tuple[dict, dict[str, bytes]]:
        datos, archivos = empaquetar(self.hojas, self.colores, self.fuentes)
        return datos | {"estilo": self.estilo._asdict(), "tolerancia": self.var_tol.get(),
                        "elementos": self.elementos}, archivos

    def _escribir(self, ruta: Path):
        datos, archivos = self._datos()
        guardado.escribir_analisis(
            ruta, "XRD", datos | {"activa": self.activa, "vista": self._vista()}, archivos)

    def guardar_analisis(self, como: bool = False):
        """Actualiza el archivo de análisis en uso; la primera vez pregunta dónde."""
        if not self._con_hoja():
            return
        ruta = self.archivo
        if como or ruta is None:
            origen = ruta or self.hoja.medicion.ruta
            ruta = guardado.pedir_archivo(self.raiz, origen, origen.stem, EXTENSION,
                                          "Guardar análisis")
            if ruta is None:
                return
        try:
            self._escribir(ruta)
        except OSError as e:
            messagebox.showerror("Error al guardar", str(e))
            return
        self._usar_archivo(ruta)
        self._estado(f"Análisis guardado: {ruta}")

    def _usar_archivo(self, ruta: Path):
        self.archivo, self.ultimo = ruta, self._datos()[0]
        self.raiz.title(f"{ruta.name} — Indexador de difractogramas")

    def abrir_analisis(self, ruta: str | Path | None = None):
        """Deja la ventana como estaba al guardar. Reemplaza lo que haya abierto."""
        ruta = ruta or filedialog.askopenfilename(
            title="Abrir análisis", filetypes=[("Análisis XRD", f"*{EXTENSION}")])
        if not ruta:
            return
        if self.hojas and self._datos()[0] != self.ultimo and not messagebox.askyesno(
                "Abrir análisis", "Lo que está abierto tiene cambios sin guardar y se va a "
                                  "cerrar. ¿Seguir?"):
            return
        try:
            datos, archivos = guardado.leer_analisis(ruta, "XRD")
            hojas, colores, fuentes = desempaquetar(datos, archivos)
        except Exception as e:  # noqa: BLE001
            messagebox.showerror("No se pudo abrir el análisis", f"{Path(ruta).name}: {e}")
            return
        if self.ventana_aspecto is not None:
            self.ventana_aspecto.cerrar()
        self.hojas, self.colores, self.fuentes = hojas, colores, fuentes
        self.activa = datos["activa"]
        self.estilo = dx.Estilo(**{k: v for k, v in datos["estilo"].items()
                                   if k in dx.Estilo._fields})
        self.var_tol.set(datos["tolerancia"])
        self.elementos = datos.get("elementos", "")
        self.hoja_cambiada()
        if datos["vista"]:
            self.eje.set_xlim(datos["vista"][0])
            self.eje.set_ylim(datos["vista"][1])
        self._usar_archivo(Path(ruta))

    # ------------------------------------------------- aspecto y guardado

    def aspecto(self):
        if self.ventana_aspecto is None:
            self.ventana_aspecto = VentanaAspecto(self)
        self.ventana_aspecto.lift()

    def criterios(self):
        if not self._con_hoja():
            return
        if self.ventana_criterios is None:
            self.ventana_criterios = VentanaCriterios(self)
        self.ventana_criterios.lift()

    def aplicar_criterios(self, cr: dx.Criterios, todos: bool):
        """Vuelve a ajustar los picos con los criterios nuevos."""
        indices = range(len(self.hojas)) if todos else (self.activa,)
        for i in indices:
            h = self.hojas[i]
            self.hojas = reemplazar(self.hojas, i, con_medicion(h, h.medicion._replace(criterios=cr)))
        self.pico_elegido = None
        self.dibujar()
        picos = [p for i in indices for p in self.hojas[i].picos]
        self._estado(f"Criterios aplicados a {'todos los difractogramas' if todos else 'este difractograma'}: "
                     f"{sum(p.ajustado for p in picos)} picos ajustados, "
                     f"{sum(not p.ajustado for p in picos)} sin ajuste. Los anchos se usan también al "
                     "detectar: para eso, «Buscar picos».")

    def exportar(self):
        if not self._con_hoja():
            return
        m = self.hoja.medicion
        ruta = guardado.pedir_archivo(self.raiz, m.ruta, m.nombre, ".xy", "Exportar .xy")
        if ruta is None:
            return
        try:
            dx.exportar_xy(m, ruta)
        except OSError as e:
            messagebox.showerror("Error al guardar", str(e))
            return
        self._estado(f"Exportado: {ruta}")

    def guardar_grafico(self, apilado: bool):
        """Un .png y un .pdf con el difractograma activo o con todos; si hay zoom, guarda esa zona. Si se escribe
        otra extensión, solo ese archivo."""
        if not self._con_hoja():
            return
        tol = self._tolerancia()
        if tol is None:
            return
        origen = self.hoja.medicion.ruta
        ruta = guardado.pedir_archivo(
            self.raiz, origen, "apilado_XRD" if apilado else f"{origen.stem}_grafico", ".png",
            "Guardar gráfico apilado" if apilado else "Guardar gráfico")
        if ruta is None:
            return
        xlim, ylim = self._vista() or (None, None)
        hojas = self.hojas if apilado else (self.hoja,)
        trazas = tuple(traza(h, tol) for h in hojas)
        pdf = ruta.with_suffix(".pdf")
        con_pdf = ruta.suffix.lower() == ".png" and (not pdf.exists() or messagebox.askyesno(
            "Guardar gráfico", f"Ya existe {pdf.name}. ¿Reemplazarlo?", parent=self.raiz))
        try:
            dx.guardar_figura(ruta, trazas, self.colores, self.estilo, xlim,
                              None if apilado else ylim, dx.texto_figura(trazas, [h.k for h in hojas], tol), con_pdf)
        except (OSError, ValueError) as e:
            messagebox.showerror("Error al guardar", str(e))
            return
        self._estado(f"Gráfico guardado: {ruta}" + (f" y {pdf.name}" if con_pdf else "") + (" (solo la zona con zoom)" if xlim else ""))

    def guardar(self):
        if not self._con_hoja():
            return
        h = self.hoja
        if not h.picos:
            messagebox.showinfo("Guardar", "Primero buscá los picos.")
            return
        tol = self._tolerancia()
        if tol is None:
            return
        carpeta = guardado.pedir_carpeta(self.raiz, h.medicion.ruta, "_XRD")
        if carpeta is None:
            return
        try:
            t = traza(h, tol)
            dx.guardar_resultados(t, self.colores, self.estilo, tol, h.k, carpeta)
            mt.guardar(mt.documento(f"Cómo se analizó {h.medicion.ruta.name}",
                                    mt.pasos_xrd(t, self.colores, h.k, tol)),
                       carpeta / f"{h.medicion.nombre}_metodologia.txt")
            self._escribir(carpeta / f"{h.medicion.nombre}{EXTENSION}")
        except Exception as e:  # noqa: BLE001
            messagebox.showerror("Error al guardar", str(e))
            return
        messagebox.showinfo("Guardado", f"Resultados guardados en:\n{carpeta}")


# Campos de Estilo que se editan en la ventana: sección -> (campo, rótulo, opciones).
# Opciones: None = sí/no; str = texto; tupla de textos = lista; (mín., máx., paso) = número.
ASPECTO = (
    ("Datos", (("linea", "Línea", None), ("ancho_linea", "Grosor de la línea", (0.1, 10, 0.2)),
               ("simbolo", "Símbolo", tuple(dx.SIMBOLOS)),
               ("tam_simbolo", "Tamaño del símbolo", (0.5, 20, 0.5)),
               ("hueco", "Símbolo hueco", None))),
    ("Textos y ejes", (("fuente", "Letra de los ejes", (5, 40, 1)),
                       ("fuente_hkl", "Letra de los hkl", (5, 40, 1)),
                       ("fuente_fases", "Letra de las fases", (5, 40, 1)),
                       ("fuente_comentario", "Letra del comentario", (5, 40, 1)),
                       ("titulo_x", "Título horizontal", str),
                       ("titulo_y", "Título vertical", str),
                       ("largo_tick", "Largo de los ticks", (0, 20, 0.5)),
                       ("ancho_borde", "Grosor de los bordes", (0.2, 5, 0.2)))),
    ("Qué mostrar", (("ver_leyenda", "Nombre de la muestra", None),
                     ("ver_marcas", "Marcas de los picos", None),
                     ("ver_hkl", "hkl de los picos", None),
                     ("ver_fases", "Líneas de las fases", None),
                     ("ancho_barras", "Grosor de esas líneas", (0.2, 8, 0.2)),
                     ("ver_fondo", "Fondo", None), ("ver_ajuste", "Ajuste", None))),
    ("Imagen guardada", (("ancho_cm", "Ancho (cm)", (5, 80, 1)),
                         ("alto_cm", "Alto de cada difractograma (cm)", (2, 60, 0.5)),
                         ("alto_fase_cm", "Alto de cada fase (cm)", (0.5, 10, 0.1)),
                         ("ppp", "Resolución (ppp)", (72, 1200, 50)),
                         ("misma_escala", "Misma escala vertical (apilado)", None))),
)


class VentanaAspecto(tk.Toplevel):
    """Edita el aspecto del gráfico; los cambios se ven al instante."""

    def __init__(self, app: App):
        super().__init__(app.raiz)
        self.app = app
        self.title("Aspecto del gráfico")
        self.transient(app.raiz)
        self.resizable(False, False)
        self.protocol("WM_DELETE_WINDOW", self.cerrar)
        self.vars: dict[str, tk.Variable] = {}
        self._pendiente = None
        columnas = [ttk.Frame(self, padding=6), ttk.Frame(self, padding=6)]
        for c in columnas:
            c.pack(side=tk.LEFT, fill=tk.Y)
        for n, (titulo, campos) in enumerate(ASPECTO):
            self._seccion(columnas[n // 2], titulo, campos)
        marco = ttk.LabelFrame(columnas[1], text="Comentario en la imagen", padding=6)
        marco.pack(fill=tk.X, pady=4)
        self.caja_comentario = tk.Text(marco, width=34, height=4, wrap=tk.WORD,
                                       font=("Segoe UI", 9))
        self.caja_comentario.pack(fill=tk.X)
        self.caja_comentario.insert("1.0", app.estilo.comentario)
        self.caja_comentario.edit_modified(False)
        self.caja_comentario.bind("<<Modified>>", self._comentario_cambiado)
        ttk.Label(marco, foreground="#555", wraplength=240, text=(
            "Vacío = sin comentario. Se mueve arrastrándolo en el gráfico. Admite fórmulas entre $ "
            "(CoFe$_2$O$_4$).")).pack(fill=tk.X, pady=(4, 0))
        self.marco_colores = ttk.LabelFrame(columnas[0], text="Nombre y colores", padding=6)
        self.marco_colores.pack(fill=tk.X, pady=4)
        self.refrescar_colores()
        ttk.Button(columnas[1], text="Volver al estilo original", command=self.original
                   ).pack(fill=tk.X, pady=6)

    def _seccion(self, padre, titulo, campos):
        f = ttk.LabelFrame(padre, text=titulo, padding=6)
        f.pack(fill=tk.X, pady=4)
        f.columnconfigure(0, weight=1)
        for i, (campo, rotulo, op) in enumerate(campos):
            valor = getattr(self.app.estilo, campo)
            if op is None:
                var = tk.BooleanVar(value=valor)
                ttk.Checkbutton(f, text=rotulo, variable=var).grid(
                    row=i, column=0, columnspan=2, sticky=tk.W)
            else:
                var = tk.StringVar(value=valor if isinstance(valor, str) else f"{valor:g}")
                ttk.Label(f, text=rotulo).grid(row=i, column=0, sticky=tk.W, padx=(0, 8), pady=1)
                if op is str:
                    w = ttk.Entry(f, textvariable=var, width=18)
                elif isinstance(op[0], str):
                    w = ttk.Combobox(f, textvariable=var, values=op, state="readonly", width=10)
                else:
                    w = ttk.Spinbox(f, textvariable=var, from_=op[0], to=op[1], increment=op[2],
                                    width=7)
                w.grid(row=i, column=1, sticky=tk.E)
            var.trace_add("write", lambda *_: self.programar())
            self.vars[campo] = var

    def _comentario_cambiado(self, _):
        if self.caja_comentario.edit_modified():
            self.caja_comentario.edit_modified(False)
            self.programar()

    def programar(self):
        """Aplica un momento después del último cambio (para no redibujar en cada tecla)."""
        if self._pendiente is not None:
            self.after_cancel(self._pendiente)
        self._pendiente = self.after(200, self.aplicar)

    def aplicar(self):
        self._pendiente = None
        cambios = {}
        for _, campos in ASPECTO:
            for campo, _, op in campos:
                v = self.vars[campo].get()
                if op is None or op is str or isinstance(op[0], str):
                    cambios[campo] = v
                    continue
                try:
                    n = float(v.replace(",", "."))
                except ValueError:
                    continue  # a medio escribir: queda el valor anterior
                if op[0] <= n <= op[1]:
                    cambios[campo] = int(n) if campo == "ppp" else n
        for campo in ("titulo_x", "titulo_y"):  # una fórmula a medio escribir no se dibuja
            if not dx.texto_valido(cambios[campo]):
                del cambios[campo]
        cambios["comentario"] = self.caja_comentario.get("1.0", tk.END).strip()
        self.app.estilo = self.app.estilo._replace(**cambios)
        self.app.dibujar()

    def original(self):
        self.app.estilo = dx.Estilo()
        self.caja_comentario.delete("1.0", tk.END)
        for campo, var in self.vars.items():
            valor = getattr(self.app.estilo, campo)
            var.set(valor if isinstance(valor, (str, bool)) else f"{valor:g}")
        self.refrescar_colores()

    def refrescar_colores(self):
        """Nombre y color del difractograma activo, del fondo, del ajuste y de cada fase."""
        for w in self.marco_colores.winfo_children():
            w.destroy()
        self.marco_colores.columnconfigure(0, weight=1)
        h, e = self.app.hoja, self.app.estilo
        filas = [("Fondo", e.color_fondo, lambda c: self._estilo(color_fondo=c)),
                 ("Ajuste", e.color_ajuste, lambda c: self._estilo(color_ajuste=c))]
        if h:
            var = tk.StringVar(value=h.nombre)
            caja = ttk.Entry(self.marco_colores, textvariable=var, width=28)
            caja.grid(row=0, column=0, columnspan=2, sticky=tk.EW, pady=(0, 4))
            caja.bind("<Return>", lambda ev: self._hoja(nombre=var.get()))
            filas = [("Difractograma", h.color, lambda c: self._hoja(color=c))] + filas + [
                (dx.titulo_fase(f.fase), dx.color_fase(self.app.colores, f),
                 lambda c, r=str(f.fase.ruta): self._fase(r, c)) for f in h.fases]
        for i, (texto, color, orden) in enumerate(filas, start=1):
            ttk.Label(self.marco_colores, text=texto).grid(row=i, column=0, sticky=tk.W)
            tk.Button(self.marco_colores, bg=color, width=6, relief=tk.GROOVE,
                      command=lambda c=color, o=orden: self._elegir(c, o)
                      ).grid(row=i, column=1, sticky=tk.E, pady=1)

    def _elegir(self, actual, orden):
        color = colorchooser.askcolor(color=actual, parent=self)[1]
        if color:
            orden(color)

    def _estilo(self, **cambios):
        self.app.estilo = self.app.estilo._replace(**cambios)
        self.app.dibujar()
        self.refrescar_colores()

    def _hoja(self, **cambios):
        if self.app.hoja and dx.texto_valido(cambios.get("nombre", "")):
            self.app._cambiar(self.app.hoja._replace(**cambios))
            self.app.hoja_cambiada()

    def _fase(self, ruta, color):
        self.app.colores = {**self.app.colores, ruta: color}
        self.app.dibujar()
        self.refrescar_colores()

    def cerrar(self):
        if self._pendiente is not None:
            self.after_cancel(self._pendiente)
            self.aplicar()
        self.app.ventana_aspecto = None
        self.destroy()


CRITERIOS = (
    ("corrimiento", "Corrimiento máximo del centro (°)", (0.02, 2.0, 0.05),
     f"Cuánto puede alejarse el centro ajustado del máximo de los datos suavizados. Valor elegido, "
     f"no viene del equipo: {dx._g(dx.CORRIMIENTO_AJUSTE)}° es 2,5 veces el suavizado con que se detectan "
     f"los picos ({dx._g(dx.SUAVIZADO)}°). Más grande: el ajuste puede irse hacia un pico vecino."),
    ("ancho_min", "FWHM mínimo (°)", (0.01, 1.0, 0.01),
     f"El equipo ensancha todos los picos: uno más angosto que su ancho propio no es un pico. "
     f"{dx._g(dx.ANCHO_MIN)}° es un valor típico de un difractómetro de laboratorio, no medido en el "
     "tuyo. Para medirlo: el FWHM de un patrón (Si, LaB₆) medido en las mismas condiciones. "
     "También se usa al detectar."),
    ("ancho_max", "FWHM máximo (°)", (0.2, 10.0, 0.1),
     f"Un pico más ancho que esto no se distingue del fondo, que no sigue nada más angosto que la "
     f"suavidad del fondo. {dx._g(dx.ANCHO_MAX)}° es un valor elegido. También se usa al detectar."),
    ("veces_error", "Altura mínima (veces su error)", (1.0, 5.0, 0.5),
     "La altura ajustada tiene que ser mayor que estas veces su error, para que no se confunda "
     "con 0. Es una convención estadística: con 2 hay 95 % de confianza; con 3, 99,7 %."),
)


class VentanaCriterios(tk.Toplevel):
    """Cuándo se acepta el ajuste de un pico, con la justificación de cada valor."""

    def __init__(self, app: App):
        super().__init__(app.raiz)
        self.app = app
        self.title("Criterios del ajuste")
        self.transient(app.raiz)
        self.resizable(False, False)
        self.protocol("WM_DELETE_WINDOW", self.cerrar)
        marco = ttk.Frame(self, padding=8)
        marco.pack(fill=tk.BOTH)
        self.titulo = ttk.Label(marco, font=("Segoe UI", 10, "bold"))
        self.titulo.grid(row=0, column=0, columnspan=3, sticky=tk.W, pady=(0, 6))
        self.vars: dict[str, tk.StringVar] = {}
        for i, (campo, rotulo, (lo, hi, paso), por_que) in enumerate(CRITERIOS, start=1):
            ttk.Label(marco, text=rotulo).grid(row=i, column=0, sticky=tk.NW, pady=4)
            var = tk.StringVar()
            ttk.Spinbox(marco, from_=lo, to=hi, increment=paso, width=6, textvariable=var
                        ).grid(row=i, column=1, sticky=tk.NW, padx=6, pady=4)
            ttk.Label(marco, text=por_que, wraplength=430, foreground="#555", justify=tk.LEFT
                      ).grid(row=i, column=2, sticky=tk.W, pady=4)
            self.vars[campo] = var
        ttk.Label(marco, wraplength=650, justify=tk.LEFT, text=(
            "«Aplicar» vuelve a ajustar los picos de la tabla. Los valores quedan guardados en el "
            "análisis, en la metadata exportada y en «¿Cómo se hizo?».")).grid(
            row=len(CRITERIOS) + 1, column=0, columnspan=3, sticky=tk.W, pady=(8, 4))
        botones = ttk.Frame(marco)
        botones.grid(row=len(CRITERIOS) + 2, column=0, columnspan=3, sticky=tk.EW)
        for texto, orden in (("Aplicar a este difractograma", lambda: self.aplicar(False)),
                             ("Aplicar a todos", lambda: self.aplicar(True)),
                             ("Valores originales", self.originales)):
            ttk.Button(botones, text=texto, command=orden).pack(side=tk.LEFT, padx=(0, 4))
        self.refrescar()

    def refrescar(self):
        """Muestra los criterios del difractograma activo."""
        h = self.app.hoja
        if h is None:
            self.cerrar()
            return
        self.titulo.config(text=f"Difractograma: {h.nombre}")
        for campo, var in self.vars.items():
            var.set(f"{getattr(h.medicion.criterios, campo):g}")

    def originales(self):
        for campo, var in self.vars.items():
            var.set(f"{getattr(dx.Criterios(), campo):g}")

    def leer(self) -> dx.Criterios | None:
        """Los valores escritos, o None (con aviso) si alguno no sirve."""
        valores = {}
        for campo, rotulo, (lo, hi, _), _ in CRITERIOS:
            try:
                v = float(self.vars[campo].get().replace(",", "."))
            except ValueError:
                v = None
            if v is None or not lo <= v <= hi:
                messagebox.showerror("Criterios del ajuste",
                                     f"{rotulo}: tiene que ser un número entre {dx._g(lo)} y {dx._g(hi)}.",
                                     parent=self)
                return None
            valores[campo] = v
        if valores["ancho_min"] * 2 > valores["ancho_max"]:
            messagebox.showerror("Criterios del ajuste", "El FWHM máximo tiene que ser al menos el "
                                 "doble del mínimo.", parent=self)
            return None
        return dx.Criterios(**valores)

    def aplicar(self, todos: bool):
        cr = self.leer()
        if cr is not None:
            self.app.aplicar_criterios(cr, todos)

    def cerrar(self):
        self.app.ventana_criterios = None
        self.destroy()


def main():
    raiz = tk.Tk()
    app = App(raiz)
    if len(sys.argv) > 1:
        es_analisis = sys.argv[1].lower().endswith(EXTENSION)
        raiz.after(100, lambda: app.abrir_analisis(sys.argv[1]) if es_analisis
                   else app.abrir(sys.argv[1:]))
    raiz.mainloop()


if __name__ == "__main__":
    main()
