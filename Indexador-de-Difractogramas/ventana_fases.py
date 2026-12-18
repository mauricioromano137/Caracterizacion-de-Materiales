"""Ventanas para elegir fases: las de la base local y las de COD, ordenadas según los picos."""

from __future__ import annotations

import queue
import shutil
import threading
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

import cod
import guardado
import metodologia as mt
import xrd_core as dx
from pantalla_como import PantallaComo

titulo = dx.titulo_fase  # nombre y fórmula


class VentanaSugerencias(tk.Toplevel):
    """Lista de fases ordenadas por lo bien que explican los picos, con vista previa."""

    POR_RONDA = 5
    EN_COD = False

    def __init__(self, app):
        super().__init__(app.raiz)
        self.app, self.hoja = app, app.hoja
        self.resultado = dx.Sugerencias((), ())
        self.title(f"{self.TITULO} — {self.hoja.medicion.nombre}")
        self.geometry(f"{min(1180, self.winfo_screenwidth() - 60)}x"
                      f"{min(780, self.winfo_screenheight() - 110)}+40+20")
        self.var_el = tk.StringVar(value=app.elementos)
        self.var_texto = tk.StringVar()
        self._armar_controles()
        self.como = None  # pantalla «Ver cómo», se arma la primera vez
        cols = (("fase", "Fase", 240), ("cif", "Archivo", 180), ("grupo", "Grupo", 90),
                ("p", "Puntaje", 60), ("cal", "Calidad", 65), ("n", "Picos", 45),
                ("ex", "Explica de lo medido", 130), ("cob", "Aparece de lo calculado", 145),
                ("c", "Corrimiento de la red", 150))
        ttk.Label(self, textvariable=self.var_texto, padding=(8, 4), wraplength=1130,
                  justify=tk.LEFT).pack(side=tk.BOTTOM, fill=tk.X)
        self.canvas = FigureCanvasTkAgg(Figure(figsize=(10, 2.8)), master=self)
        self.canvas.get_tk_widget().pack(side=tk.BOTTOM, fill=tk.X, padx=6)
        marco = ttk.Frame(self)
        marco.pack(fill=tk.BOTH, expand=True, padx=6)
        self.arbol = ttk.Treeview(marco, columns=[c for c, _, _ in cols], show="tree headings")
        barra = ttk.Scrollbar(marco, command=self.arbol.yview)
        self.arbol.configure(yscrollcommand=barra.set)
        self.arbol.column("#0", width=60, stretch=False)
        for c, t, w in cols:
            self.arbol.heading(c, text=t)
            self.arbol.column(c, width=w, anchor=tk.W if c in ("fase", "cif") else tk.CENTER)
        barra.pack(side=tk.RIGHT, fill=tk.Y)
        self.arbol.pack(fill=tk.BOTH, expand=True)
        self.arbol.tag_configure("ronda", background="#e4e4e4")
        self.arbol.tag_configure("mejor", foreground="#006400")
        self.arbol.tag_configure("pobre", foreground="#999999")
        self.arbol.bind("<Double-1>", lambda ev: self.agregar())
        self.arbol.bind("<<TreeviewSelect>>", lambda ev: self.vista_previa())

    def _entrada_elementos(self, f, texto: str):
        ttk.Label(f, text=texto).pack(side=tk.LEFT)
        e = ttk.Entry(f, textvariable=self.var_el, width=18)
        e.pack(side=tk.LEFT, padx=4)
        e.bind("<Return>", lambda ev: self.calcular())

    def _elementos(self) -> frozenset[str] | None:
        try:
            elementos = dx.elementos_de(self.var_el.get())
        except ValueError as e:
            messagebox.showerror("Elementos", str(e), parent=self)
            return None
        self.app.elementos = self.var_el.get()
        return elementos

    def _elegidas(self) -> list[dx.FaseXRD]:
        return [self.resultado.lista[int(i[1:])].fase for i in self.arbol.selection()
                if i.startswith("s")]

    def mostrar(self, r: dx.Sugerencias):
        """Llena la lista, conservando lo que esté elegido."""
        antes = {str(f.fase.ruta) for f in self._elegidas()}
        self.arbol.delete(*self.arbol.get_children())
        self.resultado = r
        rondas: dict[int, str] = {}
        for i, s in enumerate(r.lista):
            primera = s.ronda not in rondas
            if primera:
                rondas[s.ronda] = self.arbol.insert("", tk.END, text=f"{s.ronda}.ª", open=True,
                    tags=("ronda",), values=("todos los picos" if s.ronda == 1
                                             else "con los picos que quedan",))
            tag = "pobre" if s.calidad == "pobre" else "mejor" if primera else ""
            f = s.fase.fase
            self.arbol.insert(rondas[s.ronda], tk.END, iid=f"s{i}", tags=(tag,), values=(
                ("= " if s.equivalente else "") + titulo(f), f.ruta.name,
                f.grupo.split(" (")[0], f"{s.puntaje:.0f}", s.calidad, len(s.picos),
                f"{100 * s.explicada:.0f} %", f"{100 * s.cobertura:.0f} %",
                dx.texto_corrimiento(s.corrimiento)))
        self.arbol.selection_set([f"s{i}" for i, s in enumerate(r.lista)
                                  if str(s.fase.fase.ruta) in antes][:1])
        self.vista_previa()

    def _pie(self) -> str:
        picos = self.hoja.picos
        quedan = ", ".join(dx._coma(picos[i].dos_theta, 2) + "°" for i in
                           self.resultado.sin_explicar)
        return (f"Picos sin explicar: {quedan or 'ninguno'}.   «=» explica los mismos picos que la "
                "mejor, casi igual de bien: con XRD no se distinguen.")

    def vista_previa(self):
        """Las líneas de la fase elegida sobre los datos, sin fondo."""
        fig = self.canvas.figure
        fig.clear()
        m, picos = self.hoja.medicion, self.hoja.picos
        ax = fig.add_subplot()
        neta = m.y - dx.calcular_fondo(m)
        ax.plot(m.x, neta, color="#9a9a9a", lw=0.7)
        alto = float(neta.max())
        sel = [self.resultado.lista[int(i[1:])] for i in self.arbol.selection()
               if i.startswith("s")]
        for s, color in zip(sel, dx.COLORES_FASE):
            f = s.fase
            tt = dx.dos_theta_de_d(f.d * (1 + dx.correr(f, s.corrimiento) / 100), m.radiacion.ka1)
            # Escala: que la línea más intensa que explica tenga la altura de su pico
            vistos = [(f.intensidad[j], picos[i].altura) for i in s.picos
                      for j in [int(np.argmin(np.abs(tt - picos[i].dos_theta)))]]
            escala = float(np.median([a / max(b, 1) for b, a in vistos])) if vistos else alto / 100
            ax.vlines(tt, 0, np.minimum(f.intensidad * escala, 1.1 * alto), color=color, lw=2,
                      label=f"{titulo(f.fase)} · {f.fase.referencia}")
        ax.set_xlim(m.x[0], m.x[-1])
        ax.set_ylim(-0.05 * alto, 1.15 * alto)
        ax.set_yticks([])
        ax.tick_params(direction="in", top=True)
        ax.set_xlabel(r"$2\theta$ ($^\circ$)")
        if sel:
            ax.legend(frameon=False, fontsize=9, loc="upper right")
        else:
            ax.text(0.99, 0.95, "Elegí una fase para ver sus líneas acá", va="top", ha="right",
                    transform=ax.transAxes, color="#555")
        fig.subplots_adjust(left=0.01, right=0.99, top=0.98, bottom=0.2)
        self.canvas.draw_idle()

    def ver_como(self):
        if self.como is None:
            self.como = PantallaComo(self, "Elegí un paso de la lista.")
        self.como.abrir(mt.pasos_busqueda(self.EN_COD, self.app._tolerancia() or 1.0))

    def agregar(self):
        for fase in self._elegidas():
            if self.app.hoja is None or self.app.hoja.medicion.y is not self.hoja.medicion.y:
                messagebox.showinfo("Agregar", "Elegí de nuevo el difractograma "
                                    f"{self.hoja.medicion.nombre} en la lista.", parent=self)
                return
            self.app.sumar_fase(fase)


class VentanaLocal(VentanaSugerencias):
    """Sugerencias con los .cif de la base local."""

    TITULO = "Sugerir de mi base"

    def __init__(self, app):
        self.carpeta = guardado.pedir_carpeta_fases(app.raiz)
        super().__init__(app)
        self.calcular()

    def _armar_controles(self):
        f = ttk.Frame(self, padding=6)
        f.pack(fill=tk.X)
        self._entrada_elementos(f, "Elementos posibles (vacío = todos):")
        ttk.Button(f, text="Buscar", command=self.calcular).pack(side=tk.LEFT, padx=2)
        ttk.Button(f, text="Carpeta de fases…", command=self.elegir_carpeta
                   ).pack(side=tk.LEFT, padx=8)
        ttk.Button(f, text="Ver cómo", width=9, command=self.ver_como).pack(side=tk.LEFT)
        ttk.Button(f, text="Agregar al difractograma", command=self.agregar
                   ).pack(side=tk.RIGHT, padx=2)

    def elegir_carpeta(self):
        c = filedialog.askdirectory(parent=self, initialdir=str(self.carpeta or Path.home()))
        if c:
            self.carpeta = guardado.anotar_carpeta_fases(c)
            self.calcular()

    def calcular(self):
        tol, elementos = self.app._tolerancia(), self._elementos()
        if tol is None or elementos is None:
            return
        if self.carpeta is None:
            self.mostrar(dx.Sugerencias((), ()))
            self.var_texto.set("No hay carpeta de fases elegida: usá «Carpeta de fases…».")
            return
        bib, errores = dx.cargar_biblioteca(self.carpeta, self.hoja.medicion)
        if not bib:
            self.mostrar(dx.Sugerencias((), ()))
            self.var_texto.set(f"No hay .cif legibles en {self.carpeta}. " + " ".join(errores))
            return
        self.mostrar(dx.sugerir(self.hoja.picos, bib, tol, elementos, self.POR_RONDA))
        self.var_texto.set(f"{len(bib)} fases en {self.carpeta}.   {self._pie()}"
                           + (("\nNo se pudieron leer: " + " | ".join(errores)) if errores else ""))


class VentanaCOD(VentanaSugerencias):
    """Busca en COD por elementos, nombre o celda. Los pedidos van en otro hilo, para no trabar la ventana."""

    TITULO = "Buscar en COD"
    POR_RONDA = 12
    EN_COD = True

    def __init__(self, app):
        super().__init__(app)
        self.mensajes: queue.Queue = queue.Queue()
        self.frenar: threading.Event | None = None
        self.protocol("WM_DELETE_WINDOW", self.cerrar)
        self.vista_previa()
        self.var_texto.set("Escribí los elementos que puede tener la muestra (hasta "
                           f"{cod.MAX_ELEMENTOS}), por ejemplo: Fe Co O. O buscá por nombre (en "
                           "inglés: spinel, hydrotalcite) o por celda (los lados que conozcas): es "
                           "una sola consulta, y los elementos, si los ponés, filtran el resultado."
                           "\n«Solo estos, o parte» consulta cada combinación, y la primera vez "
                           "COD tarda: unos 5 min con 5 elementos, 10 con 6, 20 con 7 y 45 con 8. "
                           "«Todos estos y hasta N más» es una sola consulta: encuentra la misma "
                           "estructura con otro metal. Se puede parar; lo ya consultado no se vuelve "
                           "a pedir durante un mes.")

    def _armar_controles(self):
        f = ttk.Frame(self, padding=6)
        f.pack(fill=tk.X)
        self._entrada_elementos(f, "Elementos posibles:")
        self.var_nombre = tk.StringVar()
        self.var_celda = {lado: tk.StringVar() for lado in "abc"}
        self.var_margen = tk.StringVar(value="3")
        ttk.Label(f, text="Nombre (en inglés):").pack(side=tk.LEFT, padx=(12, 0))
        cajas = [ttk.Entry(f, textvariable=self.var_nombre, width=18)]
        cajas[0].pack(side=tk.LEFT, padx=4)
        ttk.Label(f, text="Celda (Å):").pack(side=tk.LEFT, padx=(12, 0))
        for lado, var in self.var_celda.items():
            ttk.Label(f, text=lado).pack(side=tk.LEFT, padx=(4, 1))
            cajas.append(ttk.Entry(f, textvariable=var, width=6))
            cajas[-1].pack(side=tk.LEFT)
        ttk.Label(f, text="± %").pack(side=tk.LEFT, padx=(6, 1))
        cajas.append(ttk.Entry(f, textvariable=self.var_margen, width=4))
        cajas[-1].pack(side=tk.LEFT)
        f = ttk.Frame(self, padding=(6, 0, 6, 6))
        f.pack(fill=tk.X)
        ttk.Label(f, text="Las fichas tienen:").pack(side=tk.LEFT)
        self.var_otros_si = tk.BooleanVar(value=False)
        ttk.Radiobutton(f, text="solo estos elementos, o parte de ellos", value=False,
                        variable=self.var_otros_si).pack(side=tk.LEFT, padx=(6, 0))
        ttk.Radiobutton(f, text="todos estos elementos y hasta", value=True,
                        variable=self.var_otros_si).pack(side=tk.LEFT, padx=(12, 2))
        self.var_otros = tk.StringVar(value=str(cod.OTROS_DEFECTO))
        cajas.append(ttk.Spinbox(f, from_=0, to=4, width=3, textvariable=self.var_otros,
                                 command=lambda: self.var_otros_si.set(True)))
        cajas[-1].pack(side=tk.LEFT)
        ttk.Label(f, text="más (otro metal, otro anión…)").pack(side=tk.LEFT, padx=(2, 0))
        for caja in cajas:
            caja.bind("<Return>", lambda ev: self.calcular())
        f = ttk.Frame(self, padding=(6, 0, 6, 6))
        f.pack(fill=tk.X)
        self.boton = ttk.Button(f, text="Buscar en COD", command=self.calcular)
        self.boton.pack(side=tk.LEFT, padx=2)
        ttk.Label(f, text="Fichas a comparar").pack(side=tk.LEFT, padx=(12, 2))
        self.var_n = tk.StringVar(value="30")
        ttk.Spinbox(f, from_=10, to=200, increment=10, width=5, textvariable=self.var_n
                    ).pack(side=tk.LEFT)
        self.var_amb = tk.BooleanVar(value=True)
        ttk.Checkbutton(f, text="Solo presión y temperatura ambiente", variable=self.var_amb
                        ).pack(side=tk.LEFT, padx=12)
        ttk.Button(f, text="Ver cómo", width=9, command=self.ver_como).pack(side=tk.LEFT)
        f2 = ttk.Frame(self, padding=(6, 0, 6, 6))
        f2.pack(fill=tk.X)
        self.barra = ttk.Progressbar(f2, length=300)
        self.barra.pack(side=tk.LEFT)
        self.var_avance = tk.StringVar()
        ttk.Label(f2, textvariable=self.var_avance, padding=(8, 0)).pack(side=tk.LEFT)
        ttk.Button(f2, text="Guardar en mi base", command=self.guardar).pack(side=tk.RIGHT, padx=2)
        ttk.Button(f2, text="Probar en el difractograma", command=self.agregar
                   ).pack(side=tk.RIGHT, padx=2)

    def calcular(self):
        if self.frenar is not None:  # está buscando: el botón dice «Parar»
            self.frenar.set()
            return
        tol, elementos = self.app._tolerancia(), self._elementos()
        n = self.app._numero(self.var_n, "La cantidad de fichas", 1, 500)
        if tol is None or elementos is None or n is None:
            return
        nombre, celda, margen = self.var_nombre.get().strip(), {}, 0.0
        for lado, var in self.var_celda.items():
            if var.get().strip():
                v = self.app._numero(var, f"El lado {lado} de la celda", 1, 200)
                if v is None:
                    return
                celda[lado] = v
        if celda:
            margen = self.app._numero(self.var_margen, "El margen de la celda (%)", 0.1, 20)
            if margen is None:
                return
        otros = 0
        if self.var_otros_si.get():
            otros = self.app._numero(self.var_otros, "Cuántos elementos más", 0, 4)
            if otros is None:
                return
        if not nombre and not celda and not 1 <= len(elementos) <= cod.MAX_ELEMENTOS:
            messagebox.showinfo("Buscar en COD", "Poné un nombre, una celda, o entre 1 y "
                                f"{cod.MAX_ELEMENTOS} elementos.", parent=self)
            return
        self.mostrar(dx.Sugerencias((), ()))
        self.boton.configure(text="Parar")
        self.frenar = threading.Event()
        threading.Thread(target=buscar, daemon=True, args=(
            self.hoja.medicion, self.hoja.picos, elementos, tol, int(n), self.var_amb.get(),
            self.POR_RONDA, self.mensajes.put, self.frenar, nombre, celda, margen,
            self.var_otros_si.get(), int(otros))).start()
        self.after(100, self._recibir)

    def _recibir(self):
        """Pasa a la ventana lo que va mandando el hilo de búsqueda."""
        ultimo = None
        while not self.mensajes.empty():
            tipo, *datos = self.mensajes.get()
            if tipo == "avance":
                hecho, total, texto = datos
                self.barra.configure(maximum=total, value=hecho)
                self.var_avance.set(texto)
            elif tipo == "lista":
                ultimo = datos[0]
            else:  # fin
                if ultimo is not None:
                    self.mostrar(ultimo)
                self.boton.configure(text="Buscar en COD")
                self.frenar = None
                self.var_avance.set("")
                self.barra.configure(value=0)
                self.var_texto.set(datos[0] + ("\n" + self._pie() if self.resultado.lista else ""))
                return
        if ultimo is not None:
            self.mostrar(ultimo)
        self.after(150, self._recibir)

    def guardar(self):
        """Copia las fichas elegidas a la base de fases de esta computadora."""
        elegidas = self._elegidas()
        if not elegidas:
            messagebox.showinfo("Guardar en mi base", "Elegí una o más fases de la lista.",
                                parent=self)
            return
        carpeta = guardado.pedir_carpeta_fases(self)
        if carpeta is None:
            return
        nuevas = []
        try:
            for f in elegidas:
                codigo = f.fase.ruta.name.split("-")[0]
                if not any(codigo in r.name for r in carpeta.rglob("*.cif")):
                    shutil.copyfile(f.fase.ruta, carpeta / f.fase.ruta.name)
                    nuevas.append(f.fase.ruta.name)
        except OSError as e:
            messagebox.showerror("Error al guardar", str(e), parent=self)
            return
        self.var_texto.set(f"Guardado en {carpeta}: {', '.join(nuevas)}." if nuevas
                           else "Ya estaba en tu base: no se copió nada.")

    def cerrar(self):
        if self.frenar is not None:
            self.frenar.set()
        self.destroy()


def buscar(m: dx.Medicion, picos, elementos, tolerancia: float, n: int, solo_ambiente: bool,
           por_ronda: int, avisar, frenar: threading.Event, nombre: str = "",
           celda: dict[str, float] | None = None, margen: float = 3.0,
           con_otros: bool = False, otros: int = cod.OTROS_DEFECTO):
    """Búsqueda completa (en otro hilo). Informa con `avisar((tipo, …))`; no toca la ventana.

    Con nombre o celda hace una sola consulta, y los elementos filtran lo que vuelve. Sin
    ninguno de los dos: con `con_otros`, una consulta (todos esos elementos y hasta `otros`
    más); si no, una por cada combinación de elementos. Compara las primeras `n`, y sigue de a
    cod.BLOQUE mientras entre las últimas haya alguna buena o parcial (hasta cod.MAX_VECES × n).
    """
    servidor = cod.Servidor()
    avisos, entradas, fases, sin_leer = [], [], [], []
    try:
        directa = bool(nombre or celda)
        if directa:
            avisar(("avance", 0, 1, "Pidiendo la lista de fichas…"))
            try:
                lista = cod.listar_por(nombre, celda or {}, margen, servidor)
                entradas += (cod.con_otros(lista, elementos, otros) if con_otros
                             else cod.con_elementos(lista, elementos))
            except ValueError as e:
                avisos.append(f"{e} Agregá otra palabra o algún lado de la celda.")
        elif con_otros:
            avisar(("avance", 0, 1, f"Pidiendo las fichas con {'-'.join(sorted(elementos))} "
                                    f"y hasta {otros} elementos más…"))
            try:
                entradas += cod.listar_con_otros(tuple(elementos), otros, servidor)
            except ValueError as e:
                avisos.append(f"{e} Agregá un elemento, bajá «hasta … más», o poné una celda "
                              "o un nombre." + (" Con C y H entran miles de compuestos orgánicos."
                                               if {"C", "H"} <= elementos else ""))
        grupos = () if directa or con_otros else cod.combinaciones(elementos)
        for i, g in enumerate(grupos):
            if frenar.is_set():
                break
            avisar(("avance", i, len(grupos), f"Lista de {'-'.join(g)} ({i + 1} de {len(grupos)})…"))
            try:
                entradas += cod.listar(g, servidor)
            except ValueError as e:
                avisos.append(str(e))
        avisar(("avance", 0, 1, "Comparando celdas con los picos…"))
        elegidas = cod.preseleccionar(entradas, picos, tolerancia, solo_ambiente,
                                      todas=bool(nombre))
        hasta, i, r, bloque = min(n, len(elegidas)), 0, None, []
        while i < hasta and not frenar.is_set():
            e = elegidas[i]
            avisar(("avance", i, hasta, f"Ficha {i + 1} de {hasta}: {e.formula} ({e.grupo})…"))
            i += 1
            try:
                fases.append(dx.cargar_fase(cod.bajar(e, servidor), m))
                bloque.append(fases[-1])
                r = dx.sugerir(picos, tuple(fases), tolerancia, por_ronda=por_ronda)
                avisar(("lista", r))
            except cod.SinConexion:
                raise
            except Exception as error:  # noqa: BLE001  (una ficha mala no frena a las demás)
                sin_leer.append(f"{e.codigo} ({error})")
            if i == hasta and r is not None and cod.hay_buenas(r, bloque):
                hasta = min(hasta + cod.BLOQUE, len(elegidas), cod.MAX_VECES * n)
                bloque = []
        texto = (f"COD: {len(entradas)} fichas encontradas, {len(elegidas)} distintas para probar, "
                 f"{len(fases)} comparadas con los picos."
                 + (f" Se compararon {len(fases) - n} más de las pedidas, porque entre las últimas "
                    "seguía habiendo fases buenas o parciales." if len(fases) > n else "")
                 + (" Búsqueda parada." if frenar.is_set() else ""))
    except cod.SinConexion as e:
        texto = (f"{e}. Probá de nuevo en unos minutos: lo que ya se bajó no se vuelve a pedir."
                 + (f" Se compararon {len(fases)} fichas." if fases else ""))
    except Exception as e:  # noqa: BLE001
        texto = f"La búsqueda falló: {type(e).__name__}: {e}"
    if avisos:
        texto += " No consultado: " + " ".join(avisos)
    if sin_leer:
        texto += f" No se pudieron usar {len(sin_leer)}: {'; '.join(sin_leer[:3])}."
    avisar(("fin", texto))
