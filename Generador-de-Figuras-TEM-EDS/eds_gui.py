"""Ventana para armar una figura con una imagen TEM y su EDS, cargados por separado.

Uso (con uv):
    uv run eds_gui.py [imagen] [espectro] | [análisis.anaeds]

La lectura y el dibujo están en eds_core.py (funciones puras); este archivo solo maneja la
ventana, el mouse y el estado. Ver README.md.
"""

from __future__ import annotations

import sys
import tkinter as tk
from pathlib import Path
from tkinter import colorchooser, filedialog, messagebox, simpledialog, ttk

import matplotlib
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from PIL import Image as PILImage
from PIL import ImageTk

import eds_core as ec
import guardado
import imagen as im
import metodologia as mt
from pantalla_como import PantallaComo

PROGRAMA = "TEM-EDS"
FACTOR_ZOOM = 1.25  # por cada paso de la rueda
CURSORES = {"mover": "fleur", "tamano": "sizing", "espectro": "hand2", "ampliacion": "hand2"}
INDICACION = (
    "Espectro e inset — Rueda: zoom en energía   ·   Ctrl + rueda: zoom vertical   ·   "
    "Arrastrar: mover   ·   Doble clic: volver   ·   Clic derecho en un rótulo: quitarlo\n"
    "Inset — Arrastrar del borde: cambiarlo de lugar   ·   Arrastrar de la esquina de abajo "
    "a la derecha: cambiar el tamaño")
FORMATOS_FIGURA = ("png", "pdf", "svg", "tif")
matplotlib.rcParams["svg.fonttype"] = "none"  # el texto queda editable
matplotlib.rcParams["pdf.fonttype"] = 42

# (sección, ((campo de Estilo, rótulo, opciones), …)); opciones: None = sí/no,
# (mín, máx, paso) = número, ("a", "b") = lista
ASPECTO = (
    ("Letras (puntos)", (("fuente", "Ejes", (5, 40, 1)), ("fuente_titulo", "Título", (5, 40, 1)),
                         ("fuente_picos", "Rótulos de los picos", (4, 40, 1)),
                         ("fuente_tabla", "Tabla y comentarios", (4, 40, 1)),
                         ("fuente_escala", "Barra de escala", (4, 60, 1)))),
    ("Espectro", (("ancho_linea", "Grosor de la línea", (0.1, 6, 0.1)),
                  ("relleno", "Relleno", None),
                  ("solo_visibles", "Rotular solo los picos que se ven", None))),
    ("Qué mostrar", (("ver_titulo", "Título", None), ("ver_escala", "Barra de escala", None),
                     ("ver_tabla", "Tabla", None), ("ver_nota", "Comentarios", None))),
    ("Imagen TEM", (("contraste_min", "Negro: % de píxeles", (0, 45, 0.5)),
                    ("contraste_max", "Blanco: % de píxeles", (55, 100, 0.5)),
                    ("parte_imagen", "Ancho (% de la figura)", (20, 70, 1)))),
    ("Figura guardada", (("ancho_cm", "Ancho (cm)", (8, 100, 1)), ("alto_cm", "Alto (cm)", (5, 80, 1)),
                         ("ppp", "Resolución (ppp)", (72, 1200, 50)),
                         ("formato", "Formato", FORMATOS_FIGURA))),
)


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


def numero(texto: str, lo: float, hi: float) -> float | None:
    """El número escrito, con coma o punto; None si no es válido."""
    try:
        v = float(texto.replace(",", "."))
    except ValueError:
        return None
    return v if lo <= v <= hi else None


class App:
    """La ventana principal."""
    def __init__(self, raiz: tk.Tk):
        self.raiz = raiz
        self.img: im.Imagen | None = None
        self.esp: ec.Espectro | None = None
        self.cuant: ec.Cuantificacion | None = None
        self.contenido = ec.Contenido()
        self.estilo = ec.Estilo()
        self.fuentes: dict[str, bytes] = {}  # contenido del espectro y de la cuantificación
        self.archivo: Path | None = None  # archivo de análisis en uso
        self.ultimo = None  # lo último guardado, para avisar si hay cambios
        self.figura = Figure()
        self.lienzo = FigureCanvasAgg(self.figura)
        self.dibujo = ec.Dibujo()
        self.fondo = None  # la figura sin el espectro, para mover y hacer zoom rápido
        self.previa = (None, None, None)  # (clave, imagen reducida, límites de contraste)
        self.foto = None
        self.arrastre = None  # función que recibe la posición del mouse
        self.eligiendo = False  # se espera que marque la zona a ampliar
        self.zona_marcada = None  # en píxeles
        self.ventana_aspecto = None
        self._pendiente = None
        self._cargando = False  # se están llenando los campos: no reaccionar
        raiz.title("Generador de figuras TEM-EDS")
        raiz.geometry(f"{min(1500, raiz.winfo_screenwidth() - 40)}x"
                      f"{min(820, raiz.winfo_screenheight() - 90)}+10+10")
        ttk.Style(raiz).theme_use("clam")
        self.var_estado = tk.StringVar(value="Abrí la imagen TEM y el EDS, en cualquier orden.")
        self._armar_izquierda()
        self.etiqueta_estado = ttk.Label(raiz, textvariable=self.var_estado, padding=(8, 4),
                                         wraplength=1050)
        self.etiqueta_estado.pack(side=tk.BOTTOM, fill=tk.X)
        ttk.Label(raiz, foreground="#555", padding=(8, 1), text=INDICACION
                  ).pack(side=tk.BOTTOM, fill=tk.X)
        self.vista = tk.Canvas(raiz, bg="#8a8a8a", bd=0, highlightthickness=0)
        self.vista.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.vista.bind("<Configure>", lambda e: self.programar())
        self.vista.bind("<Button-3>", self.quitar_rotulo)
        self.vista.bind("<Button-1>", self.apretar)
        self.vista.bind("<B1-Motion>", lambda e: self.arrastre and self.arrastre(*self._punto(e)))
        self.vista.bind("<ButtonRelease-1>", self.soltar)
        self.vista.bind("<Double-Button-1>", self.vista_inicial)
        self.vista.bind("<Motion>", self.cambiar_cursor)
        self.como = PantallaComo(raiz, "Elegí un paso de la lista. Esto mismo se guarda como texto al "
                                       "guardar la figura.")
        raiz.bind("<MouseWheel>", self.rueda)
        raiz.bind("<Escape>", lambda e: self.elegir_zona(False))
        raiz.bind("<Control-s>", lambda e: self.guardar_analisis())

    # ------------------------------------------------------------ widgets

    def _armar_izquierda(self):
        f = ttk.Frame(self.raiz, padding=6)
        f.pack(side=tk.LEFT, fill=tk.Y)
        fila = ttk.Frame(f)
        fila.pack(fill=tk.X)
        for texto, orden in (("Abrir análisis…", self.abrir_analisis),
                             ("Guardar análisis", self.guardar_analisis),
                             ("Guardar como…", lambda: self.guardar_analisis(True))):
            ttk.Button(fila, text=texto, command=orden).pack(side=tk.LEFT, fill=tk.X, expand=True)

        self.vars: dict[str, tk.Variable] = {}
        s = self._seccion(f, "Archivos")
        self.nombre_img = self._archivo(s, "Abrir imagen TEM…", self.abrir_imagen)
        self._campo(s, "pixel", "Escala (nm por píxel)", 10, self.cambiar_escala,
                    "Se lee de la imagen. Si no la trae, escribila y apretá Enter.")
        self.nombre_esp = self._archivo(s, "Abrir EDS (.spc o .csv)…", self.abrir_espectro)
        self._campo(s, "ev", "Energía por canal (eV)", 10, self.cambiar_ev,
                    "Se lee del .spc (para un .csv, del .spc del mismo nombre).\n"
                    "Con un valor incorrecto, los picos no coinciden con sus rótulos.")
        self.nombre_cuant = self._archivo(s, "Abrir cuantificación (.txt)…",
                                          self.abrir_cuantificacion)

        s = self._seccion(f, "Figura")
        self._campo(s, "titulo", "Título", 26, self.aplicar)
        self._campo(s, "elementos", "Elementos", 26, self.aplicar,
                    "Los que se rotulan en el espectro. Ejemplo: C O Fe Co Cu")
        self._rango(s, "Energía de", "v0", "v1")
        self._campo(s, "suavizado", "Suavizado (canales)", 10, self.aplicar,
                    "Cuántos canales vecinos se promedian al dibujar.\n"
                    "1 = los datos tal cual. No cambia la cuantificación.")
        self.boton_ampliar = ttk.Button(s, text="Agregar inset", command=self.ampliar)
        self.boton_ampliar.pack(fill=tk.X, pady=(6, 1))
        self.fila_zona = self._rango(s, "Inset de", "z0", "z1")
        ttk.Label(s, text="Comentarios (opcional)").pack(anchor=tk.W, pady=(4, 0))
        self.nota = tk.Text(s, width=44, height=4, wrap=tk.WORD, font="TkDefaultFont")
        self.nota.pack(fill=tk.X)
        self.nota.bind("<<Modified>>", self._nota_cambiada)
        b = ttk.Button(s, text="Agregar relación atómica…", command=self.agregar_relacion)
        b.pack(fill=tk.X, pady=(3, 0))
        Ayuda(b, "La calcula con los % atómicos de la tabla, para los elementos que elijas.")

        f2 = ttk.Frame(f, padding=(0, 8))
        f2.pack(fill=tk.X)
        ttk.Button(f2, text="Aspecto…", command=self.aspecto).pack(side=tk.LEFT, expand=True,
                                                                   fill=tk.X)
        ttk.Button(f2, text="Volver a poner rótulos", command=self.mostrar_rotulos
                   ).pack(side=tk.LEFT, expand=True, fill=tk.X)
        ttk.Button(f, text="¿Cómo se hizo?", command=self.ver_como).pack(fill=tk.X, pady=(0, 6))
        ttk.Button(f, text="Guardar figura…", command=self.guardar_figura).pack(fill=tk.X, ipady=4)

    def _seccion(self, padre, titulo):
        s = ttk.LabelFrame(padre, text=titulo, padding=6)
        s.pack(fill=tk.X, pady=(8, 0))
        return s

    def _archivo(self, padre, texto, orden):
        ttk.Button(padre, text=texto, command=orden).pack(fill=tk.X, pady=(6, 0))
        nombre = ttk.Label(padre, text="—", foreground="#555", wraplength=330)
        nombre.pack(anchor=tk.W)
        return nombre

    def _entrada(self, padre, campo, ancho, orden):
        self.vars[campo] = tk.StringVar()
        caja = ttk.Entry(padre, textvariable=self.vars[campo], width=ancho)
        caja.bind("<Return>", lambda e: orden())
        caja.bind("<FocusOut>", lambda e: orden())
        return caja

    def _campo(self, padre, campo, texto, ancho, orden, ayuda=""):
        fila = ttk.Frame(padre)
        fila.pack(fill=tk.X, pady=1)
        rotulo = ttk.Label(fila, text=texto)
        rotulo.pack(side=tk.LEFT)
        caja = self._entrada(fila, campo, ancho, orden)
        caja.pack(side=tk.RIGHT)
        if ayuda:
            Ayuda(rotulo, ayuda)
            Ayuda(caja, ayuda)

    def _rango(self, padre, texto, a, b):
        fila = ttk.Frame(padre)
        fila.pack(fill=tk.X, pady=1)
        ttk.Label(fila, text=texto).pack(side=tk.LEFT)
        for campo, despues in ((a, "a"), (b, "keV")):
            self._entrada(fila, campo, 7, self.aplicar).pack(side=tk.LEFT, padx=3)
            ttk.Label(fila, text=despues).pack(side=tk.LEFT)
        return fila

    def _estado(self, texto: str, aviso: str = ""):
        self.var_estado.set("   ".join(t for t in (texto, aviso and f"⚠ {aviso}") if t))
        self.etiqueta_estado.configure(foreground="#a00000" if aviso else "black")

    def _llenar_campos(self):
        """Pasa el estado a los controles."""
        self._cargando = True
        c = self.contenido
        valores = {"titulo": c.titulo, "elementos": " ".join(c.elementos),
                   "suavizado": str(c.suavizado),
                   "pixel": f"{self.img.pixel:.6g}" if self.img and self.img.unidad == "nm" else "",
                   "ev": f"{self.esp.ev_canal:g}" if self.esp and self.esp.ev_canal else ""}
        for campo, v in valores.items():
            self.vars[campo].set(v)
        self._llenar_rangos()
        self.nota.delete("1.0", tk.END)
        self.nota.insert("1.0", c.nota)
        self.nota.edit_modified(False)
        for etiqueta, dato in ((self.nombre_img, self.img), (self.nombre_esp, self.esp),
                               (self.nombre_cuant, self.cuant)):
            etiqueta.configure(text=dato.ruta.name if dato else "—")
        self._cargando = False

    def _rangos(self) -> dict[str, str]:
        (v0, v1), (z0, z1) = self.contenido.vista, self.contenido.zona
        return {k: f"{v:.4g}" for k, v in (("v0", v0), ("v1", v1), ("z0", z0), ("z1", z1))}

    def _llenar_rangos(self):
        for campo, texto in self._rangos().items():
            self.vars[campo].set(texto)
        puesta = self.contenido.ampliar
        self.boton_ampliar.configure(text=(
            "Cancelar (Esc)" if self.eligiendo else
            "Quitar inset" if puesta else "Agregar inset"))
        for w in self.fila_zona.winfo_children():
            w.configure(state="normal" if puesta else "disabled")

    def _nota_cambiada(self, _=None):
        if self.nota.edit_modified():
            self.nota.edit_modified(False)
            if not self._cargando:
                self.contenido = self.contenido._replace(nota=self.nota.get("1.0", "end-1c"))
                self.programar(300)

    # ------------------------------------------------------------ archivos

    def _pedir(self, titulo, tipos) -> str:
        datos = [d for d in (self.esp, self.img) if d]
        return filedialog.askopenfilename(
            title=titulo, filetypes=tipos + [("Todos", "*.*")],
            **({"initialdir": str(datos[0].ruta.parent)} if datos else {}))

    def abrir_imagen(self, ruta: str | Path | None = None):
        ruta = ruta or self._pedir("Abrir imagen TEM", [
            ("Imágenes de microscopía", " ".join(f"*{x}" for x in im.FORMATOS))])
        if not ruta:
            return
        try:
            nueva = im.cargar_imagen(ruta)
        except Exception as e:  # noqa: BLE001
            messagebox.showerror("No se pudo abrir la imagen", f"{Path(ruta).name}: {e}")
            return
        automatico = "", *(d.ruta.stem for d in (self.img, self.esp) if d)
        if self.contenido.titulo in automatico:  # no pisa un título escrito a mano
            self.contenido = self.contenido._replace(titulo=nueva.ruta.stem)
        self.img = nueva
        self._llenar_campos()
        self.programar()
        self._estado("" if self.esp else "Falta abrir el EDS.", "" if nueva.unidad == "nm" else
                     "La imagen no trae la escala: escribila para que aparezca la barra.")

    def abrir_espectro(self, ruta: str | Path | None = None):
        ruta = ruta or self._pedir("Abrir EDS", [("Espectros EDS", "*.spc *.csv *.txt *.dat")])
        if not ruta:
            return
        try:
            nuevo = ec.leer_espectro(ruta)
            contenido = nuevo.ruta.read_bytes()
        except Exception as e:  # noqa: BLE001
            messagebox.showerror("No se pudo abrir el EDS", f"{Path(ruta).name}: {e}")
            return
        if nuevo.ev_canal == ec.SIN_CALIBRAR:
            ev = simpledialog.askfloat(
                "Energía por canal", f"{nuevo.ruta.name} no dice cuántos eV tiene cada canal.\n"
                "Escribilo (está en el .spc o en el programa del equipo):",
                parent=self.raiz, minvalue=0.1, maxvalue=200)
            if ev is None:
                return
            nuevo = nuevo._replace(ev_canal=ev)
        cuant, aviso = None, ""
        texto = nuevo.ruta.with_suffix(".txt")  # EDAX la guarda con el mismo nombre
        if texto != nuevo.ruta and texto.is_file():
            try:
                cuant = ec.leer_cuantificacion(texto)
            except (ValueError, OSError):
                aviso += f" No se pudo leer la cuantificación de {texto.name}."
        titulo = self.contenido.titulo
        if not titulo or (self.esp and titulo == self.esp.ruta.stem):
            titulo = self.img.ruta.stem if self.img else nuevo.ruta.stem
        self.esp, self.cuant = nuevo, cuant
        self.fuentes = {"espectro": contenido}
        if cuant:
            self.fuentes["cuantificacion"] = texto.read_bytes()
        self.contenido = ec.contenido_inicial(nuevo, cuant, titulo)
        self.eligiendo = False
        self._llenar_campos()
        self.programar()
        self._estado(" ".join((
            f"Abrí también la cuantificación, {texto.name}." if cuant else
            "No hay un .txt de cuantificación con el mismo nombre; se puede abrir aparte.",
            self._faltan(), "" if self.img else "Falta abrir la imagen TEM.")).strip(),
            aviso.strip())

    def abrir_cuantificacion(self, ruta: str | Path | None = None):
        if self.esp is None:
            messagebox.showinfo("TEM + EDS", "Primero abrí el EDS.")
            return
        ruta = ruta or self._pedir("Abrir cuantificación", [("Cuantificación EDAX", "*.txt")])
        if not ruta:
            return
        try:
            nueva = ec.leer_cuantificacion(ruta)
            self.fuentes["cuantificacion"] = nueva.ruta.read_bytes()
        except Exception as e:  # noqa: BLE001
            messagebox.showerror("No se pudo abrir la cuantificación", f"{Path(ruta).name}: {e}")
            return
        c = self.contenido
        if c.nota in ("", ec.nota_de(self.cuant)):
            c = c._replace(nota=ec.nota_de(nueva))
        self.cuant = nueva
        if not c.elementos:
            c = c._replace(elementos=ec.contenido_inicial(self.esp, nueva, "").elementos)
        self.contenido = c
        self._llenar_campos()
        self.programar()
        self._estado("Cuantificación cargada.")

    # ------------------------------------------------------------- campos

    def cambiar_escala(self):
        texto = self.vars["pixel"].get().strip()
        if self.img is None or not texto or (self.img.unidad == "nm"
                                             and texto == f"{self.img.pixel:.6g}"):
            return
        v = numero(texto, 1e-6, 1e6)
        if v is None:
            self._estado("", "La escala tiene que ser un número mayor que 0.")
            return
        self.img = self.img._replace(pixel=v, unidad="nm")
        self._estado("Escala cambiada.")
        self.programar()

    def cambiar_ev(self):
        texto = self.vars["ev"].get().strip()
        if self.esp is None or self.esp.ev_canal is None or texto == f"{self.esp.ev_canal:g}":
            return
        v = numero(texto, 0.1, 200)
        if v is None:
            self._estado("", "La energía por canal tiene que estar entre 0,1 y 200 eV.")
            return
        self.esp = self.esp._replace(ev_canal=v)
        self._estado("Energía por canal cambiada.")
        self.programar()

    def aplicar(self):
        """Pasa los controles al estado. Un valor no válido se avisa y queda el anterior."""
        if self._cargando:
            return
        v, c = self.vars, self.contenido
        elementos, raros = ec.leer_elementos(v["elementos"].get())
        errores = [f"Elementos no reconocidos: {', '.join(raros)}."] if raros else []
        cambios = {"titulo": v["titulo"].get().strip(), "elementos": elementos}
        n = numero(v["suavizado"].get(), 1, 51)
        if n is None:
            errores.append("El suavizado va de 1 a 51.")
        else:
            cambios["suavizado"] = int(n)
        puestos = self._rangos()
        for campo, (a, b), nombre in (("vista", ("v0", "v1"), "El espectro"),
                                      ("zona", ("z0", "z1"), "El inset")):
            if all(v[k].get() == puestos[k] for k in (a, b)):
                continue  # no se tocó: no perder los decimales que no se muestran
            z = [numero(v[k].get(), 0, 1000) for k in (a, b)]
            if None in z or z[1] - z[0] < ec.ANCHO_MINIMO:
                errores.append(f"{nombre} va de una energía menor a una mayor.")
            else:
                cambios[campo] = tuple(z)
        nuevo = c._replace(**cambios)
        if nuevo != c:
            self.contenido = nuevo
            self.programar()
        if nuevo != c or errores:
            self._estado(self._faltan(), " ".join(errores))

    def _faltan(self) -> str:
        c = self.contenido
        falta = ec.sin_pico(self.esp, c.elementos) if self.esp else []
        return f"Sin un pico claro, no se rotula: {', '.join(falta)}." if falta else ""

    # ------------------------------------------------------------- dibujo

    def programar(self, espera: int = 60):
        """Redibuja todo un momento después del último cambio."""
        self.fondo = None
        self._programar(espera)

    def _programar(self, espera: int):
        if self._pendiente is not None:
            self.raiz.after_cancel(self._pendiente)
        self._pendiente = self.raiz.after(espera, self.dibujar)

    def mover(self, **cambios):
        """Cambio hecho con el mouse: redibuja solo el espectro, sin esperar a que termine."""
        self.contenido = self.contenido._replace(**cambios)
        self._llenar_rangos()
        if self._pendiente is None:
            self._programar(5)

    def _preparar(self, fig: Figure, *imagen) -> ec.Dibujo:
        """Arma la figura en su tamaño real. `imagen`: (reducida, límites) para la vista previa."""
        e = self.estilo
        fig.set_size_inches(e.ancho_cm / 2.54, e.alto_cm / 2.54)
        img, limites = imagen or (self.img, None)
        return ec.dibujar(fig, img, self.esp, self.cuant, self.contenido, e, limites)

    def _imagen_previa(self, ancho: int, alto: int):
        if self.img is None:
            return None, None
        e = self.estilo
        clave = (id(self.img.datos), self.img.pixel, self.img.unidad, ancho, alto,
                 e.contraste_min, e.contraste_max)
        if self.previa[0] != clave:
            self.previa = (clave, ec.imagen_reducida(self.img, ancho, alto), im.limites_contraste(
                self.img.datos, (e.contraste_min, e.contraste_max)))
        return self.previa[1:]

    def dibujar(self):
        """La vista previa es la misma figura que se guarda, con menos resolución."""
        self._pendiente = None
        ancho, alto = self.vista.winfo_width() - 12, self.vista.winfo_height() - 12
        if (self.img is None and self.esp is None) or ancho < 50 or alto < 50:
            return
        e, fig = self.estilo, self.figura
        if self.fondo is None:
            fig.set_dpi(min(ancho / (e.ancho_cm / 2.54), alto / (e.alto_cm / 2.54)))
            try:
                self.dibujo = self._preparar(fig, *self._imagen_previa(ancho, alto))
            except ValueError as err:
                self.dibujo = ec.Dibujo()
                self._estado("", str(err))
                return
            self._ejes(lambda ax: ax.set_visible(False))
            self.lienzo.draw()
            self.fondo = self.lienzo.copy_from_bbox(fig.bbox)
            self._ejes(lambda ax: ax.set_visible(True))
        else:
            self._ejes(lambda ax: ax.remove())
            self.dibujo = ec.dibujar_espectro(fig, self.dibujo.marco, self.esp, self.contenido, e)
            self.lienzo.restore_region(self.fondo)
        self._ejes(lambda ax: ax.draw(self.lienzo.get_renderer()))
        if self.dibujo.ampliacion is not None and self.contenido.lugar is None:
            a, b = self.dibujo.ampliacion.bbox, self.dibujo.espectro.bbox
            self.contenido = self.contenido._replace(  # se fija, para que no salte con el zoom
                lugar=(float((a.x0 - b.x0) / b.width), float((a.y0 - b.y0) / b.height)))
        w, h = self.lienzo.get_width_height()
        self.foto = ImageTk.PhotoImage(PILImage.frombuffer(
            "RGBA", (w, h), self.lienzo.buffer_rgba(), "raw", "RGBA", 0, 1), master=self.raiz)
        self.vista.delete("figura")
        self.vista.create_image(*self._origen(), image=self.foto, anchor=tk.NW, tags="figura")
        self.vista.tag_lower("figura")

    def _ejes(self, orden):
        for ax in (self.dibujo.espectro, self.dibujo.ampliacion):
            if ax is not None:
                orden(ax)

    # ---------------------------------------------------------- inset

    def ampliar(self):
        if self.esp is None:
            messagebox.showinfo("TEM + EDS", "Primero abrí el EDS.")
        elif self.eligiendo:
            self.elegir_zona(False)
        elif self.contenido.ampliar:
            self.mover(ampliar=False)
            self._estado("Inset quitado.")
        else:
            self.elegir_zona(True)

    def elegir_zona(self, si: bool):
        if si or self.eligiendo:
            self.eligiendo, self.arrastre, self.zona_marcada = si, None, None
            self.vista.delete("zona")
            self._llenar_rangos()
            self._estado("Arrastrá sobre el espectro para marcar la zona que querés ampliar."
                         if si else "")

    def _marcar_zona(self, x0: float):
        """Devuelve la función que dibuja la zona mientras se arrastra."""
        b, (ox, oy) = self.dibujo.espectro.bbox, self._origen()
        h = self.lienzo.get_width_height()[1]

        def marcar(x, _y):
            x = min(max(x, b.x0), b.x1)
            self.zona_marcada = sorted((x0, x))
            self.vista.delete("zona")
            self.vista.create_rectangle(x0 + ox, h - b.y1 + oy, x + ox, h - b.y0 + oy, width=2,
                                        outline="#1f4e9c", fill="#1f4e9c", stipple="gray25",
                                        tags="zona")
        return marcar

    # -------------------------------------------------------------- mouse

    def _origen(self) -> tuple[int, int]:
        """Esquina de arriba a la izquierda de la figura en la ventana."""
        w, h = self.lienzo.get_width_height()
        return (self.vista.winfo_width() - w) // 2, (self.vista.winfo_height() - h) // 2

    def _punto(self, ev) -> tuple[float, float]:
        """Posición del mouse en píxeles de la figura (origen abajo a la izquierda)."""
        ox, oy = self._origen()
        return (ev.x_root - self.vista.winfo_rootx() - ox,
                self.lienzo.get_width_height()[1] - (ev.y_root - self.vista.winfo_rooty() - oy))

    def _sobre(self, x: float, y: float) -> str | None:
        """Qué hay en ese punto: ampliacion, mover (su borde), tamano (su esquina) o espectro."""
        ax, ins = self.dibujo.espectro, self.dibujo.ampliacion
        if ins is not None:
            b = ins.bbox
            if abs(x - b.x1) < 9 and abs(y - b.y0) < 9:
                return "tamano"
            letra = 0.8 * self.estilo.fuente_picos * self.figura.dpi / 72
            if b.x0 + 4 < x < b.x1 - 4 and b.y0 + 4 < y < b.y1 - 4:
                return "ampliacion"
            if b.x0 - 4 * letra < x < b.x1 + 8 and b.y0 - 2.2 * letra < y < b.y1 + 8:
                return "mover"
        return "espectro" if ax is not None and ax.bbox.contains(x, y) else None

    def cambiar_cursor(self, ev):
        if self.arrastre is None:
            self.vista.configure(cursor="crosshair" if self.eligiendo else
                                 CURSORES.get(self._sobre(*self._punto(ev)), ""))

    def quitar_rotulo(self, ev):
        x, y = self._punto(ev)
        for t in self.dibujo.textos:
            b = t.get_window_extent()
            if b.x0 - 4 <= x <= b.x1 + 4 and b.y0 - 4 <= y <= b.y1 + 4:
                c = self.contenido
                self.contenido = c._replace(ocultos=c.ocultos + (t.get_text(),))
                self._estado(f"Rótulo quitado: {t.get_text()}.")
                self.programar()
                return

    def mostrar_rotulos(self):
        self.contenido = self.contenido._replace(ocultos=())
        self.programar()

    def apretar(self, ev):
        self.vista.focus_set()  # confirma lo que se estaba escribiendo
        x, y = self._punto(ev)
        que = self._sobre(x, y)
        if self.eligiendo:
            if self.dibujo.espectro is not None and self.dibujo.espectro.bbox.contains(x, y):
                self.zona_marcada = None
                self.arrastre = self._marcar_zona(x)
        elif que in ("mover", "tamano"):
            self.arrastre = self._mover_ampliacion(x, y, que)
        elif que:
            self.arrastre = self._correr_grafico(x, y, que)

    def soltar(self, _=None):
        self.arrastre = None
        if not self.eligiendo or self.zona_marcada is None:
            return
        aqui = self.dibujo.espectro.transData.inverted()
        a, b = (float(aqui.transform((x, 0))[0]) for x in self.zona_marcada)
        if b - a < ec.ANCHO_MINIMO:
            return  # fue un clic: se sigue esperando la zona
        self.elegir_zona(False)
        self.mover(ampliar=True, zona=(a, b), zona_elegida=(a, b), zona_alto=None, lugar=None)

    def _mover_ampliacion(self, x0, y0, que):
        b = self.dibujo.espectro.bbox
        (fx, fy), (fw, fh) = self.contenido.lugar, self.contenido.tamano

        def mover(x, y):
            dx, dy = float((x - x0) / b.width), float((y - y0) / b.height)
            if que == "mover":
                self.mover(lugar=(min(max(fx + dx, 0), 1 - fw), min(max(fy + dy, 0), 1 - fh)))
            else:  # la esquina de arriba a la izquierda queda fija
                w = min(max(fw + dx, 0.15), 1 - fx)
                h = min(max(fh - dy, 0.15), fy + fh)
                self.mover(tamano=(w, h), lugar=(fx, fy + fh - h))
        return mover

    def _campos_de(self, que) -> tuple[str, str, object]:
        """(campo de la energía, campo de la altura, ejes)."""
        return (("vista", "alto", self.dibujo.espectro) if que == "espectro" else
                ("zona", "zona_alto", self.dibujo.ampliacion))

    def _correr_grafico(self, x0, y0, que):
        campo, campo_alto, ax = self._campos_de(que)
        lim, alto = getattr(self.contenido, campo), getattr(self.contenido, campo_alto)
        ancho_px, alto_px = float(ax.bbox.width), float(ax.bbox.height)
        tope = max(float(ec.energia(self.esp)[-1]), lim[1])

        def mover(x, y):
            cambios = {campo: ec.correr(lim, (x0 - x) / ancho_px * (lim[1] - lim[0]), tope)}
            if alto is not None:  # con la altura automática solo se mueve a los costados
                cambios[campo_alto] = ec.correr(alto, (y0 - y) / alto_px * (alto[1] - alto[0]))
            self.mover(**cambios)
        return mover

    def rueda(self, ev):
        if self.raiz.winfo_containing(ev.x_root, ev.y_root) is not self.vista:
            return
        x, y = self._punto(ev)
        que = self._sobre(x, y)
        if que is None or self.arrastre or self.eligiendo:
            return
        campo, campo_alto, ax = self._campos_de(que)
        factor = FACTOR_ZOOM if ev.delta > 0 else 1 / FACTOR_ZOOM
        if ev.state & 0x4:  # Ctrl
            a, b = getattr(self.contenido, campo_alto) or map(float, ax.get_ylim())
            if (b - a) / factor > 1:
                self.mover(**{campo_alto: (a, a + (b - a) / factor)})
            return
        lim = getattr(self.contenido, campo)
        donde = min(max(float((x - ax.bbox.x0) / ax.bbox.width), 0), 1)
        self.mover(**{campo: ec.acercar(lim, lim[0] + donde * (lim[1] - lim[0]), factor,
                                        float(ec.energia(self.esp)[-1]))})

    def vista_inicial(self, ev):
        que = self._sobre(*self._punto(ev))
        if self.eligiendo or que is None:
            return
        self.arrastre = None
        if que == "espectro":
            self.mover(vista=ec.vista_inicial(self.esp), alto=None)
        elif que == "ampliacion":
            self.mover(zona=self.contenido.zona_elegida, zona_alto=None)

    def agregar_relacion(self):
        if self.cuant is None:
            messagebox.showinfo("TEM + EDS", "Primero abrí la cuantificación.")
            return
        texto = simpledialog.askstring("Relación atómica", "¿Entre qué elementos? Por ejemplo: Fe Co",
                                       parent=self.raiz)
        if not texto:
            return
        elementos, raros = ec.leer_elementos(texto)
        try:
            if raros:
                raise ValueError(f"Elementos no reconocidos: {', '.join(raros)}.")
            renglon = ec.relacion_atomica(self.cuant, elementos)
        except ValueError as e:
            messagebox.showerror("Relación atómica", str(e))
            return
        self.nota.insert(tk.END, ("\n" if self.contenido.nota.strip() else "") + renglon)

    def aspecto(self):
        if self.ventana_aspecto is None:
            self.ventana_aspecto = VentanaAspecto(self)
        self.ventana_aspecto.lift()

    def _pasos(self) -> list[tuple]:
        """Qué se hizo y cómo, para la pantalla «¿Cómo se hizo?» y para el archivo de texto."""
        return mt.pasos_figura(self.img, self.esp, self.cuant, self.contenido, self.estilo)

    def ver_como(self):
        self.aplicar()
        pasos = self._pasos()
        if not pasos:
            messagebox.showinfo("¿Cómo se hizo?", "Primero abrí la imagen TEM o el EDS.")
            return
        self.como.abrir(pasos)

    # ------------------------------------------------------------ guardar

    def _completa(self) -> bool:
        if self.img is None or self.esp is None:
            messagebox.showinfo("TEM + EDS", "Faltan archivos: abrí la imagen TEM y el EDS.")
            return False
        self.aplicar()
        return True

    def guardar_figura(self):
        if not self._completa():
            return
        e = self.estilo
        ruta = guardado.pedir_archivo(self.raiz, self.img.ruta, f"{self.img.ruta.stem}_TEM-EDS",
                                      f".{e.formato}", "Guardar figura")
        if ruta is None:
            return
        pdf = ruta.with_suffix(".pdf")
        con_pdf = e.formato == "png" and ruta != pdf and (not pdf.exists() or messagebox.askyesno(
            "Guardar figura", f"Ya existe {pdf.name}. ¿Reemplazarlo?", parent=self.raiz))
        fig = Figure()
        FigureCanvasAgg(fig)
        try:
            self._preparar(fig)
            fig.savefig(ruta, dpi=e.ppp, format=e.formato)
            if con_pdf:  # vectorial, para LaTeX
                fig.savefig(pdf, dpi=e.ppp, format="pdf")
            mt.guardar(mt.documento(f"Cómo se armó {ruta.name}", self._pasos()),
                       ruta.with_name(f"{ruta.stem}_metodologia.txt"))
        except (OSError, ValueError) as err:
            messagebox.showerror("Error al guardar", str(err))
            return
        self._estado(f"Figura guardada: {ruta}" + (f" y {pdf.name}" if con_pdf else "")
                     + f". Metodología: {ruta.stem}_metodologia.txt")

    def _datos(self) -> dict:
        """Todo el estado, en datos simples (la imagen se agrega al guardar)."""
        return {"escala": [self.img.pixel, self.img.unidad] if self.img else None,
                "ruta_imagen": str(self.img.ruta) if self.img else None,
                "espectro": str(self.esp.ruta) if self.esp else None,
                "ev_canal": self.esp.ev_canal if self.esp else None,
                "elementos_espectro": list(self.esp.elementos) if self.esp else [],
                "cuantificacion": str(self.cuant.ruta) if self.cuant else None,
                "contenido": self.contenido._asdict(), "estilo": self.estilo._asdict()}

    def guardar_analisis(self, como: bool = False):
        """Actualiza el archivo de análisis en uso; la primera vez pregunta dónde."""
        if not self._completa():
            return
        ruta = self.archivo
        if como or ruta is None:
            origen = ruta or self.img.ruta
            ruta = guardado.pedir_archivo(
                self.raiz, origen, ruta.stem if ruta else f"{origen.stem}_TEM-EDS",
                ec.EXTENSION, "Guardar análisis")
            if ruta is None:
                return
        try:
            datos = self._datos()
            guardado.escribir_analisis(ruta, PROGRAMA, {
                **datos, "imagen": {"ruta": str(self.img.ruta), **self._huella()}}, self.fuentes)
        except OSError as e:
            messagebox.showerror("Error al guardar", str(e))
            return
        self._usar_archivo(ruta)
        self._estado(f"Análisis guardado: {ruta}")

    def _huella(self) -> dict:
        return im.huella(self.img.ruta)

    def _usar_archivo(self, ruta: Path):
        self.archivo, self.ultimo = ruta, self._datos()
        self.raiz.title(f"{ruta.name} — Generador de figuras TEM-EDS")

    def abrir_analisis(self, ruta: str | Path | None = None):
        """Deja la ventana como estaba al guardar. Reemplaza lo que haya abierto."""
        ruta = ruta or filedialog.askopenfilename(
            title="Abrir análisis", filetypes=[("Generador de figuras TEM-EDS", f"*{ec.EXTENSION}")])
        if not ruta:
            return
        if (self.img or self.esp) and self._datos() != self.ultimo and not messagebox.askyesno(
                "Abrir análisis", "Lo que está abierto tiene cambios sin guardar y se va a "
                                  "cerrar. ¿Seguir?"):
            return
        try:
            datos, archivos = guardado.leer_analisis(ruta, PROGRAMA)
            lugar = im.buscar_imagen(datos["imagen"], ruta)
            if lugar is None:
                messagebox.showinfo("Abrir análisis", "No se encontró la imagen "
                                    f"{Path(datos['imagen']['ruta']).name}. Indicá dónde está.")
                lugar = filedialog.askopenfilename(title="¿Dónde está la imagen?")
                if not lugar:
                    return
                if not im.es_la_imagen(lugar, datos["imagen"]):
                    raise ValueError("no es la imagen con la que se armó la figura.")
            pixel, unidad = datos["escala"]
            img = im.cargar_imagen(lugar)._replace(pixel=pixel, unidad=unidad)
            r = Path(datos["espectro"])
            esp = guardado.leer_desde(archivos["espectro"], r.name, ec.leer_espectro)._replace(
                ruta=r, ev_canal=datos["ev_canal"],
                elementos=tuple(datos["elementos_espectro"]))
            cuant = None
            if datos["cuantificacion"]:
                r = Path(datos["cuantificacion"])
                cuant = guardado.leer_desde(archivos["cuantificacion"], r.name,
                                            ec.leer_cuantificacion)._replace(ruta=r)
            c = {k: tuple(v) if isinstance(v, list) else v for k, v in datos["contenido"].items()
                 if k in ec.Contenido._fields}
            if "emax" in datos["contenido"]:  # guardado con la primera versión
                c |= {"vista": (0.0, datos["contenido"]["emax"]), "zona_elegida": c["zona"]}
            contenido = ec.Contenido(**c)
            estilo = ec.Estilo(**{k: v for k, v in datos["estilo"].items()
                                  if k in ec.Estilo._fields})
        except Exception as e:  # noqa: BLE001
            messagebox.showerror("No se pudo abrir el análisis", f"{Path(ruta).name}: {e}")
            return
        if self.ventana_aspecto is not None:
            self.ventana_aspecto.cerrar()
        self.img, self.esp, self.cuant = img, esp, cuant
        self.contenido, self.estilo, self.fuentes = contenido, estilo, archivos
        self.eligiendo = False
        self._llenar_campos()
        self._usar_archivo(Path(ruta))
        self.programar()
        self._estado(f"Análisis abierto: {Path(ruta).name}")


class VentanaAspecto(tk.Toplevel):
    """Edita el aspecto de la figura; los cambios se ven al instante."""

    def __init__(self, app: App):
        super().__init__(app.raiz)
        self.app = app
        self.title("Aspecto de la figura")
        self.transient(app.raiz)
        self.resizable(False, False)
        self.protocol("WM_DELETE_WINDOW", self.cerrar)
        self.vars: dict[str, tk.Variable] = {}
        self._pendiente = None
        columnas = [ttk.Frame(self, padding=6), ttk.Frame(self, padding=6)]
        for c in columnas:
            c.pack(side=tk.LEFT, fill=tk.Y)
        for n, (titulo, campos) in enumerate(ASPECTO):
            self._seccion(columnas[n // 3], titulo, campos)
        self.boton_color = tk.Button(columnas[1], text="Color del espectro…", fg="white",
                                     bg=app.estilo.color, relief=tk.GROOVE,
                                     command=self.elegir_color)
        self.boton_color.pack(fill=tk.X, pady=6)
        ttk.Button(columnas[1], text="Volver al estilo original", command=self.original
                   ).pack(fill=tk.X)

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
                if isinstance(op[0], str):
                    w = ttk.Combobox(f, textvariable=var, values=op, state="readonly", width=7)
                else:
                    w = ttk.Spinbox(f, textvariable=var, from_=op[0], to=op[1], increment=op[2],
                                    width=7)
                w.grid(row=i, column=1, sticky=tk.E)
            var.trace_add("write", lambda *_: self.programar())
            self.vars[campo] = var

    def programar(self):
        if self._pendiente is not None:
            self.after_cancel(self._pendiente)
        self._pendiente = self.after(200, self.aplicar)

    def aplicar(self):
        self._pendiente = None
        cambios = {}
        for _, campos in ASPECTO:
            for campo, _, op in campos:
                v = self.vars[campo].get()
                if op is None or isinstance(op[0], str):
                    cambios[campo] = v
                elif (n := numero(v, op[0], op[1])) is not None:  # a medio escribir: el anterior
                    cambios[campo] = int(n) if campo == "ppp" else n
        self.app.estilo = self.app.estilo._replace(**cambios)
        self.app._estado("")
        self.app.programar()

    def elegir_color(self):
        color = colorchooser.askcolor(color=self.app.estilo.color, parent=self)[1]
        if color:
            self.app.estilo = self.app.estilo._replace(color=color)
            self.boton_color.configure(bg=color)
            self.app.programar()

    def original(self):
        self.app.estilo = ec.Estilo()
        for campo, var in self.vars.items():
            valor = getattr(self.app.estilo, campo)
            var.set(valor if isinstance(valor, (str, bool)) else f"{valor:g}")
        self.boton_color.configure(bg=self.app.estilo.color)

    def cerrar(self):
        if self._pendiente is not None:
            self.after_cancel(self._pendiente)
            self.aplicar()
        self.app.ventana_aspecto = None
        self.destroy()


def main():
    raiz = tk.Tk()
    app = App(raiz)

    def abrir():
        for r in sys.argv[1:]:
            ext = Path(r).suffix.lower()
            (app.abrir_analisis if ext == ec.EXTENSION else
             app.abrir_imagen if ext in im.FORMATOS else app.abrir_espectro)(r)

    raiz.after(100, abrir)
    raiz.mainloop()


if __name__ == "__main__":
    main()
