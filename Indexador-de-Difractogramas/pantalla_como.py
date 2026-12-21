"""Pantalla «¿Cómo se hizo?»: a la izquierda, qué se hizo; a la derecha, cómo.

Ocupa toda la ventana, por encima de lo demás, hasta que se toca «Volver». No sabe nada
del programa: recibe la lista de pasos ya escrita. Cada paso es (qué, cómo, funciones) y, si
tiene gráfico, una función más que lo dibuja en la figura que recibe. Debajo de cada
explicación hay links al código de esas funciones, que se muestra solo para leerlo.

Este archivo es igual en los tres programas: un cambio en uno hay que copiarlo a los otros.
"""

from __future__ import annotations

import inspect
import io
import re
import tkinter as tk
import tokenize
from pathlib import Path
from tkinter import ttk

from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

CARPETA = Path(__file__).resolve().parent
AVISO = ("Elegí un paso de la lista. Esto mismo se guarda como texto al guardar los resultados.")


# --------------------------------------------------- subíndices y superíndices
# En los textos, «x_[abc]» es x con subíndice abc y «x^[2]», x con superíndice 2 (por ejemplo H_[irr]^[+]).
# En pantalla se dibujan como subíndice y superíndice; en los archivos de texto quedan como x_abc y x^2.

_INDICE = re.compile(r"([_^])\[([^\]]*)\]")


def sin_formato(texto: str) -> str:
    """El texto para un archivo .txt: x_[abc] → x_abc, x^[2] → x^2."""
    return _INDICE.sub(lambda m: m.group(1) + m.group(2), texto)


def preparar_indices(widget: tk.Text, familia: str = "Segoe UI", tamano: int = 10) -> None:
    """Crea en un tk.Text las marcas «sub» y «sup» (letra más chica, bajada o subida)."""
    chico = max(6, round(tamano * 0.72))
    widget.tag_configure("sub", font=(familia, chico), offset=-round(tamano * 0.3))
    widget.tag_configure("sup", font=(familia, chico), offset=round(tamano * 0.45))


def escribir(widget: tk.Text, texto: str, *marcas: str) -> None:
    """Agrega `texto` al final de un tk.Text, con los x_[…] y x^[…] como subíndices y superíndices."""
    inicio = 0
    for m in _INDICE.finditer(texto):
        widget.insert(tk.END, texto[inicio:m.start()], marcas)
        widget.insert(tk.END, m.group(2), marcas + ("sub" if m.group(1) == "_" else "sup",))
        inicio = m.end()
    widget.insert(tk.END, texto[inicio:], marcas)


# ------------------------------------------------------------- archivo de texto


def documento(titulo: str, pasos) -> str:
    """Texto completo: título y pasos numerados (sin los gráficos)."""
    partes = [titulo, "=" * len(titulo)]
    for i, (que, como, funciones, *_) in enumerate(pasos, 1):
        cab = f"{i}. {que}"
        codigo = ", ".join(f"{f.__name__} ({f.__module__}.py)" for f in funciones)
        cab = sin_formato(cab)
        partes += ["", "", cab, "-" * len(cab), sin_formato(como), "", f"Código: {codigo}"]
    return "\n".join(partes) + "\n"


def guardar(texto: str, ruta: Path) -> Path:
    """Escribe el texto en la ruta."""
    ruta.write_text(texto, encoding="utf-8-sig")  # con BOM: lo abre bien cualquier editor
    return ruta


# ------------------------------------------------------ código (funciones puras)


def _es_del_programa(objeto) -> bool:
    """True si es una función escrita en esta carpeta (no de una librería)."""
    return inspect.isfunction(objeto) and Path(objeto.__code__.co_filename).resolve().parent == CARPETA


def nombre_de(funcion) -> str:
    """Nombre de la función y archivo donde está."""
    return f"{funcion.__name__}, en {Path(funcion.__code__.co_filename).name}"


def resumen(funcion) -> str:
    """Primera oración de su descripción."""
    doc = inspect.getdoc(funcion) or ""
    return " ".join(doc.split("\n\n")[0].split())


def marcas_del_codigo(funcion) -> tuple[str, list[tuple]]:
    """(código, marcas). Cada marca es (fila, columna, fila final, columna final, qué).

    `qué` es "comentario" (comentarios y descripciones) o la función del programa que se
    nombra ahí, para poder ir a ella.
    """
    codigo = inspect.getsource(funcion).rstrip()
    marcas, anteriores = [], []
    for t in tokenize.generate_tokens(io.StringIO(codigo + "\n").readline):
        if t.type == tokenize.COMMENT or (t.type == tokenize.STRING and t.string.startswith('"""')):
            marcas.append((*t.start, *t.end, "comentario"))
        elif t.type == tokenize.NAME:
            destino = funcion.__globals__.get(t.string)
            if len(anteriores) > 1 and anteriores[-1] == ".":  # p. ej. fc.medir
                modulo = funcion.__globals__.get(anteriores[-2])
                destino = getattr(modulo, t.string, None) if inspect.ismodule(modulo) else None
            if _es_del_programa(destino) and destino is not funcion:
                marcas.append((*t.start, *t.end, destino))
        anteriores = (anteriores + [t.string])[-2:]
    return codigo, marcas


# -------------------------------------------------------------------- pantalla


class PantallaComo(ttk.Frame):
    """La pantalla: lista de pasos, gráfico, explicación y código."""
    def __init__(self, ventana, aviso: str = AVISO):
        super().__init__(ventana, padding=8)
        self.pasos = []
        self.camino = []  # funciones abiertas, de la primera a la que se está viendo
        fila = ttk.Frame(self)
        fila.pack(side=tk.TOP, fill=tk.X, pady=(0, 8))
        ttk.Button(fila, text="← Volver", command=self.volver).pack(side=tk.LEFT)
        ttk.Label(fila, text="¿Cómo se hizo?", font=("TkDefaultFont", 13, "bold")
                  ).pack(side=tk.LEFT, padx=12)
        ttk.Label(fila, text=aviso, foreground="#444").pack(side=tk.LEFT)

        izq = ttk.Frame(self)
        izq.pack(side=tk.LEFT, fill=tk.Y, padx=(0, 8))
        self.lista = tk.Listbox(izq, width=46, font=("Segoe UI", 11), activestyle="none",
                                exportselection=False, relief=tk.FLAT, highlightthickness=1)
        barra = ttk.Scrollbar(izq, orient=tk.VERTICAL, command=self.lista.yview)
        self.lista.configure(yscrollcommand=barra.set)
        self.lista.pack(side=tk.LEFT, fill=tk.Y)
        barra.pack(side=tk.LEFT, fill=tk.Y)

        self.derecha = ttk.Frame(self)
        self.derecha.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.derecha.columnconfigure(0, weight=1)
        self.canvas = FigureCanvasTkAgg(Figure(), master=self.derecha)
        self.grafico = self.canvas.get_tk_widget()
        self.grafico.configure(width=100, height=100)  # el tamaño lo da la ventana
        self.grafico.grid(row=0, column=0, sticky="nsew", pady=(0, 6))
        der = ttk.Frame(self.derecha)
        der.grid(row=1, column=0, sticky="nsew")
        self.texto = tk.Text(der, wrap=tk.WORD, width=40, height=5, font=("Segoe UI", 12), relief=tk.FLAT, padx=16,
                             pady=12, spacing1=2, spacing3=2, state=tk.DISABLED,
                             highlightthickness=1)
        self.texto.tag_configure("titulo", font=("Segoe UI", 14, "bold"), spacing3=10)
        self.texto.tag_configure("gris", foreground="#555")
        self.texto.tag_configure("codigo", font=("Consolas", 11), spacing1=0, spacing3=0)
        self.texto.tag_configure("comentario", foreground="#2e7d32")
        self.texto.tag_configure("link", foreground="#0b57d0", underline=True)
        preparar_indices(self.texto, tamano=12)
        self.texto.tag_bind("link", "<Enter>", lambda e: self.texto.configure(cursor="hand2"))
        self.texto.tag_bind("link", "<Leave>", lambda e: self.texto.configure(cursor=""))
        barra = ttk.Scrollbar(der, orient=tk.VERTICAL, command=self.texto.yview)
        self.texto.configure(yscrollcommand=barra.set)
        barra.pack(side=tk.RIGHT, fill=tk.Y)
        self.texto.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

        self.lista.bind("<<ListboxSelect>>", lambda e: self._elegir())
        self.texto.bind("<Button-1>", lambda e: self.texto.focus_set())  # para copiar con Ctrl+C
        for w in (self.lista, self.texto):
            w.bind("<Escape>", self._atras)
            # Que Supr y Ctrl+Z no borren líneas de la ventana que quedó detrás
            for tecla in ("<Delete>", "<Control-z>", "<Control-Z>"):
                w.bind(tecla, lambda e: "break")

    def abrir(self, pasos, elegido: int = 0) -> None:
        """Muestra los pasos [(qué, cómo, funciones[, gráfico])], con `elegido` a la vista."""
        self.pasos = pasos
        self.lista.delete(0, tk.END)
        for i, paso in enumerate(pasos, 1):
            self.lista.insert(tk.END, f" {i}. {paso[0]}")
        elegido = min(max(elegido, 0), len(pasos) - 1)
        self.lista.selection_set(elegido)
        self.lista.activate(elegido)
        self.lista.see(elegido)
        self._elegir()
        self.place(x=0, y=0, relwidth=1, relheight=1)
        self.lift()
        self.lista.focus_set()

    # ------------------------------------------------------------- contenido

    def _mostrar_grafico(self, dibujar=None) -> None:
        """Arriba el gráfico del paso y abajo el texto; sin gráfico, el texto ocupa todo."""
        self.derecha.rowconfigure(0, weight=1 if dibujar else 0, uniform="mitad" if dibujar else "")
        self.derecha.rowconfigure(1, weight=1, uniform="mitad" if dibujar else "")
        if dibujar is None:
            self.grafico.grid_remove()
            return
        self.grafico.grid()
        dibujar(self.canvas.figure)
        self.canvas.draw_idle()

    def _vaciar(self) -> None:
        self.texto.configure(state=tk.NORMAL)
        self.texto.delete("1.0", tk.END)
        for tag in self.texto.tag_names():
            if tag.startswith("ir"):
                self.texto.tag_delete(tag)

    def _link(self, inicio: str, fin: str, accion) -> None:
        tag = f"ir{len(self.texto.tag_names())}"
        self.texto.tag_add("link", inicio, fin)
        self.texto.tag_add(tag, inicio, fin)
        self.texto.tag_bind(tag, "<ButtonRelease-1>", lambda e: accion())

    def _escribir_link(self, texto: str, accion) -> None:
        inicio = self.texto.index("end-1c")
        self.texto.insert(tk.END, texto)
        self._link(inicio, self.texto.index("end-1c"), accion)

    def _elegir(self) -> None:
        """Explicación del paso elegido, con los links a su código."""
        sel = self.lista.curselection()
        if not sel:
            return
        self.camino = []
        que, como, funciones, *dibujar = self.pasos[sel[0]]
        self._mostrar_grafico(*dibujar)
        self._vaciar()
        escribir(self.texto, que + "\n", "titulo")
        escribir(self.texto, como + "\n\n")
        self.texto.insert(tk.END, "Ver el código que lo hace (solo lectura):\n", "gris")
        for f in funciones:
            self.texto.insert(tk.END, "  ")
            self._escribir_link(nombre_de(f), lambda f=f: self._ver_codigo([f]))
            self.texto.insert(tk.END, f"  {resumen(f)}\n", "gris")
        self.texto.configure(state=tk.DISABLED)

    def _ver_codigo(self, camino: list) -> None:
        """Código de la última función de `camino`; las otras son por donde se llegó."""
        self.camino = camino
        funcion = camino[-1]
        self._mostrar_grafico()
        self._vaciar()
        self._escribir_link("← Volver a la explicación" if len(camino) == 1
                            else f"← Volver a {camino[-2].__name__}", self._atras)
        self.texto.insert(tk.END, f"\n{nombre_de(funcion)}\n", "titulo")
        self.texto.insert(tk.END, "Solo lectura. En verde, los comentarios; los nombres subrayados "
                                  "llevan a otra función del programa.\n\n", "gris")
        try:
            codigo, marcas = marcas_del_codigo(funcion)
        except (OSError, SyntaxError, tokenize.TokenError):
            codigo, marcas = "No se pudo leer el archivo del código.", []
        base = int(self.texto.index("end-1c").split(".")[0]) - 1
        self.texto.insert(tk.END, codigo + "\n", "codigo")
        for f0, c0, f1, c1, que in marcas:
            inicio, fin = f"{base + f0}.{c0}", f"{base + f1}.{c1}"
            if que == "comentario":
                self.texto.tag_add(que, inicio, fin)
            else:
                self._link(inicio, fin, lambda q=que: self._ver_codigo(camino + [q]))
        self.texto.configure(state=tk.DISABLED)
        self.texto.yview_moveto(0)

    # -------------------------------------------------------------- volver

    def _atras(self, _ev=None) -> str:
        """Un paso atrás: del código a donde se estaba; de la explicación, a la ventana."""
        if len(self.camino) > 1:
            self._ver_codigo(self.camino[:-1])
        elif self.camino:
            self._elegir()
        else:
            self.volver()
        return "break"

    def volver(self) -> None:
        self.place_forget()
        self.master.focus_set()
