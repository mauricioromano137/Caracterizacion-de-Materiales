"""Ventana "Indexar con fase…": elige un .cif, busca el eje de zona y muestra la figura.

Toma una copia de las líneas medidas al abrirse; si se cambian las mediciones,
hay que volver a abrirla. Los cálculos están en fft_indexado.py.
"""

from __future__ import annotations

import tempfile
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

import fft_indexado as fi
import guardado
import metodologia as mt
from pantalla_como import PantallaComo

CARPETA_FASES = Path(__file__).resolve().parent.parent / "Fases_database"


class VentanaIndexado(tk.Toplevel):
    """Ventana para indexar la FFT con una ficha .cif."""
    def __init__(self, padre, lineas, fft, ruta_imagen: Path, pedir_carpeta=None):
        """`pedir_carpeta()` devuelve la carpeta donde están guardadas estas mediciones
        (las guarda si hace falta), o None si se cancela."""
        super().__init__(padre)
        self.title("Indexar con fase")
        # Que entre en la pantalla (en notebooks 940 px de alto no entran)
        self.geometry(f"{min(1500, self.winfo_screenwidth() - 40)}x"
                      f"{min(940, self.winfo_screenheight() - 80)}+10+10")
        try:
            self.state("zoomed")
        except tk.TclError:
            pass
        self.ruta_imagen = Path(ruta_imagen)
        self.pedir_carpeta = pedir_carpeta or (
            lambda: guardado.pedir_carpeta(self, self.ruta_imagen, "_FFT"))
        self.medidas = fi.medidas_de_lineas(lineas, fi.paso_fft(fft))
        self.fase = None
        self.refl = None
        self.soluciones = []
        self.busqueda = None  # (fase, calibración, ángulo, prohibidas, fracciones) que se usaron
        self.canvas = None
        self.fuentes = {}  # .cif e imagen de VESTA que vinieron en un archivo de análisis
        self.estructura = None  # imagen exportada de VESTA (opcional)

        self.var_cif = tk.StringVar(value="")
        self.var_cal = tk.DoubleVar(value=fi.CALIBRACION_DEFECTO)
        self.var_ang = tk.DoubleVar(value=fi.TOL_ANGULO_DEFECTO)
        self.var_prohibidas = tk.BooleanVar(value=False)
        self.var_fracciones = tk.BooleanVar(value=False)
        self.var_nota = tk.StringVar(value="")
        self.var_radio = tk.DoubleVar(value=fi.RADIO_RED_DEFECTO)
        self.var_estado = tk.StringVar(value="Elegí el .cif de la fase y apretá «Buscar».")
        self._armar()
        self.como = PantallaComo(self)

    # ------------------------------------------------------------ widgets

    def _armar(self):
        f1 = ttk.Frame(self, padding=4)
        f1.pack(side=tk.TOP, fill=tk.X)
        ttk.Button(f1, text="Elegir .cif…", command=self.elegir_cif).pack(side=tk.LEFT, padx=2)
        ttk.Label(f1, textvariable=self.var_cif, width=34).pack(side=tk.LEFT, padx=4)
        for texto, var, desde, hasta, paso in (
                ("Error de calibración (%)", self.var_cal, 0, 20, 0.5),
                ("Tolerancia de ángulo (°)", self.var_ang, 0.5, 15, 0.5)):
            ttk.Label(f1, text=texto).pack(side=tk.LEFT, padx=(10, 2))
            ttk.Spinbox(f1, from_=desde, to=hasta, increment=paso, width=5,
                        textvariable=var).pack(side=tk.LEFT)
        ttk.Checkbutton(f1, text="Incluir prohibidas", variable=self.var_prohibidas
                        ).pack(side=tk.LEFT, padx=(12, 2))
        ttk.Checkbutton(f1, text="Incluir fracciones 1/3 y 2/3 (placas {111})",
                        variable=self.var_fracciones).pack(side=tk.LEFT, padx=2)
        ttk.Button(f1, text="Buscar", command=self.buscar).pack(side=tk.LEFT, padx=10)

        f2 = ttk.Frame(self, padding=(4, 0, 4, 4))
        f2.pack(side=tk.TOP, fill=tk.X)
        ttk.Label(f2, text="Nota para la figura:").pack(side=tk.LEFT)
        entrada = ttk.Entry(f2, textvariable=self.var_nota, width=90)
        entrada.pack(side=tk.LEFT, padx=4)
        entrada.bind("<Return>", lambda e: self.mostrar())
        ttk.Label(f2, text="Tamaño de la red (celdas)").pack(side=tk.LEFT, padx=(10, 2))
        caja = ttk.Spinbox(f2, from_=0.5, to=4.0, increment=0.25, width=5,
                           textvariable=self.var_radio, command=self.mostrar)
        caja.pack(side=tk.LEFT)
        caja.bind("<Return>", lambda e: self.mostrar())
        ttk.Button(f2, text="Imagen de VESTA…", command=self.elegir_estructura).pack(side=tk.LEFT, padx=(10, 2))
        ttk.Button(f2, text="Usar dibujo propio", command=self.quitar_estructura).pack(side=tk.LEFT, padx=2)
        ttk.Button(f2, text="Guardar", command=self.guardar).pack(side=tk.LEFT, padx=10)
        ttk.Button(f2, text="¿Cómo se hizo?", command=self.ver_como).pack(side=tk.LEFT)

        self.etiqueta_estado = ttk.Label(self, textvariable=self.var_estado, padding=(8, 0),
                                         wraplength=1450)
        self.etiqueta_estado.pack(side=tk.TOP, fill=tk.X)

        tablas = ttk.Frame(self, padding=4)
        tablas.pack(side=tk.TOP, fill=tk.X)
        self.arbol_sol = ttk.Treeview(tablas, columns=("eje", "lineas", "err_d", "err_ang"),
                                      show="headings", height=7, selectmode="browse")
        for c, t, w in (("eje", "Eje de zona", 110), ("lineas", "Líneas indexadas", 120),
                        ("err_d", "Error medio en d", 120), ("err_ang", "Error medio de ángulo", 140)):
            self.arbol_sol.heading(c, text=t)
            self.arbol_sol.column(c, width=w, anchor=tk.CENTER)
        self.arbol_sol.pack(side=tk.LEFT, padx=(0, 8))
        self.arbol_sol.bind("<<TreeviewSelect>>", lambda e: self.mostrar())

        cols = ("hkl", "tipo", "d_teo", "d_med", "dif", "ang")
        self.arbol_asig = ttk.Treeview(tablas, columns=cols, show="headings", height=7)
        for c, t, w in zip(cols, ("Plano", "Tipo", "d teórico (Å)", "d medido (Å)",
                                  "Diferencia (%)", "Ángulo (°)"),
                           (150, 100, 110, 110, 110, 90)):
            self.arbol_asig.heading(c, text=t)
            self.arbol_asig.column(c, width=w, anchor=tk.CENTER)
        self.arbol_asig.pack(side=tk.LEFT, fill=tk.X, expand=True)

        self.marco_fig = ttk.Frame(self)
        self.marco_fig.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

    # ------------------------------------------------------------ acciones

    def elegir_cif(self) -> bool:
        inicio = CARPETA_FASES if CARPETA_FASES.is_dir() else self.ruta_imagen.parent
        ruta = filedialog.askopenfilename(parent=self, title="Elegir la fase (.cif)",
                                          initialdir=str(inicio),
                                          filetypes=[("CIF", "*.cif"), ("Todos", "*.*")])
        if not ruta:
            return False
        try:
            self.fase = fi.leer_cif(ruta)
        except Exception as e:  # noqa: BLE001
            messagebox.showerror("No se pudo leer el .cif", str(e), parent=self)
            return False
        self._mostrar_fase()
        return True

    def _mostrar_fase(self):
        self.var_cif.set(self.fase.ruta.name)
        self._estado(f"{self.fase.nombre}: {self.fase.formula}, {self.fase.grupo}, "
                     f"{fi.texto_celda(self.fase)}.", self.fase.aviso)

    # ------------------------------------------------ archivo de análisis

    def datos(self):
        """(datos, archivos) para el archivo de análisis; None si todavía no se indexó."""
        sol = self._solucion()
        if sol is None:
            return None
        rutas = {f"fase/{self.fase.ruta.name}": self.fase.ruta}
        if self.estructura:
            rutas[f"estructura/{self.estructura.name}"] = self.estructura
        return ({"archivos": {n: str(r) for n, r in rutas.items()}, "uvw": sol.uvw,
                 "cal": self.var_cal.get(), "ang": self.var_ang.get(),
                 "prohibidas": self.var_prohibidas.get(), "fracciones": self.var_fracciones.get(),
                 "nota": self.var_nota.get(), "radio": self._radio()},
                {n: self.fuentes.get(n) or r.read_bytes() for n, r in rutas.items()})

    def restaurar(self, datos: dict, archivos: dict):
        """Repite la búsqueda guardada y elige el mismo eje de zona."""
        self.fuentes = dict(archivos)
        for n, ruta in datos["archivos"].items():
            if n.startswith("fase/"):
                self.fase = guardado.leer_desde(archivos[n], n, fi.leer_cif)._replace(ruta=Path(ruta))
            elif Path(ruta).is_file():
                self.estructura = Path(ruta)
            else:  # ya no está donde estaba: se usa la copia del análisis
                self.estructura = Path(tempfile.mkdtemp(prefix="hrtem_")) / Path(ruta).name
                self.estructura.write_bytes(archivos[n])
        for var, clave in ((self.var_cal, "cal"), (self.var_ang, "ang"), (self.var_nota, "nota"),
                           (self.var_prohibidas, "prohibidas"), (self.var_radio, "radio"),
                           (self.var_fracciones, "fracciones")):
            var.set(datos[clave])
        self._mostrar_fase()
        self.buscar()
        ejes = [[int(c) for c in s.uvw] for s in self.soluciones]
        if datos["uvw"] in ejes:
            self.arbol_sol.selection_set(str(ejes.index(datos["uvw"])))

    def elegir_estructura(self):
        """Usa una imagen exportada de VESTA (vista según el eje de zona) en lugar del dibujo."""
        sol = self._solucion()
        eje = fi.texto_uvw(sol.uvw) if sol else "el eje de zona"
        ruta = filedialog.askopenfilename(
            parent=self, title=f"Imagen de VESTA vista según {eje}",
            initialdir=str(self.fase.ruta.parent if self.fase else self.ruta_imagen.parent),
            filetypes=[("Imágenes", "*.png *.tif *.tiff *.jpg *.bmp"), ("Todos", "*.*")])
        if ruta:
            self.estructura = Path(ruta)
            self.mostrar()

    def quitar_estructura(self):
        self.estructura = None
        self.mostrar()

    def _radio(self) -> float:
        try:
            return min(max(float(self.var_radio.get()), 0.3), 6.0)
        except (tk.TclError, ValueError):
            return fi.RADIO_RED_DEFECTO

    def _estado(self, texto: str, aviso: str = ""):
        self.var_estado.set(texto + (f"   ⚠ {aviso}" if aviso else ""))
        self.etiqueta_estado.configure(foreground="#a00000" if aviso else "black")

    def buscar(self):
        if self.fase is None and not self.elegir_cif():
            return
        try:
            cal, tol_ang = float(self.var_cal.get()), float(self.var_ang.get())
        except (tk.TclError, ValueError):
            messagebox.showerror("Indexar", "Las tolerancias tienen que ser números.", parent=self)
            return
        rmax = max(m.r for m in self.medidas)
        gmax = 1.25 * rmax / 10  # Å⁻¹, con margen para la tolerancia y el patrón simulado
        self.config(cursor="watch")
        self.update_idletasks()
        try:
            self.refl = fi.reflexiones(self.fase, gmax, self.var_prohibidas.get(),
                                       self.var_fracciones.get())
            self.soluciones = fi.buscar_zonas(self.fase, self.refl, self.medidas, cal, tol_ang)
            self.busqueda = (self.fase, cal, tol_ang, self.var_prohibidas.get(),
                             self.var_fracciones.get())
        finally:
            self.config(cursor="")
        self.arbol_sol.delete(*self.arbol_sol.get_children())
        for k, s in enumerate(self.soluciones):
            self.arbol_sol.insert("", tk.END, iid=str(k), values=(
                fi.texto_uvw(s.uvw), f"{s.explicadas} de {len(self.medidas)}",
                f"{s.err_d:.1f} %", f"{s.err_ang:.1f}°"))
        if self.soluciones:
            self._estado(f"{len(self.soluciones)} ejes de zona posibles (el primero es el mejor). "
                         "Elegí uno en la lista para verlo.", self.fase.aviso)
            self.arbol_sol.selection_set("0")
        else:
            self.arbol_asig.delete(*self.arbol_asig.get_children())
            self._estado("No se encontró ningún eje de zona. Probá aumentar las tolerancias o "
                         "incluir reflexiones prohibidas o fraccionarias. Hacen falta al menos "
                         "dos líneas no paralelas.", self.fase.aviso)

    def _solucion(self):
        sel = self.arbol_sol.selection()
        return self.soluciones[int(sel[0])] if sel and self.soluciones else None

    def _pasos(self, sol) -> mt.Pasos:
        """Qué se hizo y cómo, con los valores de la última búsqueda."""
        fase, *opciones = self.busqueda
        return mt.pasos_indexado(fase, self.refl, self.medidas, self.soluciones, sol, *opciones)

    def ver_como(self):
        """Pantalla con los pasos hechos; abre en el plano elegido, o en el eje de zona."""
        sol = self._solucion()
        if sol is None:
            messagebox.showinfo("¿Cómo se hizo?", "Primero buscá y elegí un eje de zona.", parent=self)
            return
        sel = self.arbol_asig.selection()
        self.como.abrir(self._pasos(sol), 2 + self.arbol_asig.index(sel[0]) if sel else 1)

    def mostrar(self):
        sol = self._solucion()
        if sol is None:
            return
        self.arbol_asig.delete(*self.arbol_asig.get_children())
        for k, (m, a) in enumerate(zip(self.medidas, sol.asignaciones)):
            self.arbol_asig.tag_configure(f"c{k}", background=m.color,
                                          foreground=_texto_sobre(m.color))
            self.arbol_asig.insert("", tk.END, tags=(f"c{k}",), values=(
                a.etiqueta if a else "sin indexar", a.tipo if a else "",
                f"{a.d_teo:.3f}" if a else "", f"{10 / m.r:.3f}",
                f"{a.dif_pct:+.1f}" if a else "", f"{m.angulo:.1f}"))
        fig = fi.figura_indexado(self.fase, self.refl, self.medidas, sol,
                                 self.ruta_imagen.stem, self.var_nota.get().strip(),
                                 self.estructura, self._radio())
        if self.canvas is not None:
            self.canvas.get_tk_widget().destroy()
        # Misma composición que la figura guardada: se escala la resolución, no el tamaño
        self.marco_fig.update_idletasks()
        ancho, alto = self.marco_fig.winfo_width(), self.marco_fig.winfo_height()
        w, h = fig.get_size_inches()
        if ancho > 100 and alto > 100:
            fig.set_dpi(min(ancho / w, alto / h))
        self.canvas = FigureCanvasTkAgg(fig, master=self.marco_fig)
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.canvas.draw()

    def guardar(self):
        sol = self._solucion()
        if sol is None:
            messagebox.showinfo("Guardar", "Primero buscá y elegí un eje de zona.", parent=self)
            return
        try:
            carpeta = self.pedir_carpeta()
            if carpeta is None:
                return
            rutas = fi.guardar_indexado(self.fase, self.refl, self.medidas, sol,
                                        self.ruta_imagen, self.var_nota.get().strip(),
                                        self.estructura, self._radio(), carpeta,
                                        mt.documento(f"Cómo se indexó {self.ruta_imagen.name}",
                                                     self._pasos(sol)))
        except Exception as e:  # noqa: BLE001
            messagebox.showerror("Error al guardar", str(e), parent=self)
            return
        messagebox.showinfo("Guardado", f"En {carpeta}:\n" + "\n".join(r.name for r in rutas), parent=self)


def _texto_sobre(color: str) -> str:
    """Negro o blanco, lo que se lea mejor sobre `color`."""
    from matplotlib.colors import to_rgb
    r, g, b = to_rgb(color)
    return "black" if 0.299 * r + 0.587 * g + 0.114 * b > 0.55 else "white"
