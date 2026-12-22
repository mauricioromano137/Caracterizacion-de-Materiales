"""Ventana del convertidor de .dm3/.dm4 a .png.

Uso (con uv):
    uv run conv_gui.py [archivo ...]

La conversión está en conv_core.py (funciones puras); este archivo solo maneja la ventana.
"""

from __future__ import annotations

import sys
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

from PIL import Image, ImageTk

import conv_core as cc
import guardado

TITULO = "Convertidor de DM3 a PNG"
VACIO = "Agregá uno o más archivos .dm3 o .dm4."


class App:
    """Lista de archivos a la izquierda; a la derecha, la vista previa del elegido."""

    def __init__(self, raiz: tk.Tk):
        self.raiz = raiz
        self.rutas: list[Path] = []
        self.abierta: cc.Imagen | None = None  # la última leída
        self.vista: Image.Image | None = None  # la elegida, ya convertida
        self.op = cc.Opciones()
        raiz.title(TITULO)
        raiz.geometry("1040x720")
        ttk.Style(raiz).theme_use("clam")
        barra = ttk.Frame(raiz, padding=(8, 8, 8, 4))
        barra.pack(fill=tk.X)
        for texto, orden in (("Agregar archivos…", self.agregar), ("Quitar de la lista", self.quitar),
                             ("Convertir todos a .png…", self.guardar)):
            ttk.Button(barra, text=texto, command=orden).pack(side=tk.LEFT, padx=(0, 4))
        ajustes = ttk.Frame(raiz, padding=(8, 0, 8, 4))
        ajustes.pack(fill=tk.X)
        self.campos = {}
        for nombre, texto in (("oscuros", "Píxeles más oscuros a negro (%)"),
                              ("claros", "Píxeles más claros a blanco (%)")):
            ttk.Label(ajustes, text=texto).pack(side=tk.LEFT, padx=(0, 4))
            campo = ttk.Entry(ajustes, width=6)
            campo.insert(0, self._texto(getattr(self.op, nombre)))
            campo.pack(side=tk.LEFT, padx=(0, 16))
            for evento in ("<Return>", "<FocusOut>"):
                campo.bind(evento, lambda e: self.aplicar())
            self.campos[nombre] = campo
        self.var_barra = tk.BooleanVar(value=self.op.barra)
        ttk.Checkbutton(ajustes, text="Barra de escala", variable=self.var_barra,
                        command=self.aplicar).pack(side=tk.LEFT)
        self.var_estado = tk.StringVar(value=VACIO)
        ttk.Label(raiz, textvariable=self.var_estado, padding=(8, 4)).pack(side=tk.BOTTOM, fill=tk.X)
        cuerpo = ttk.PanedWindow(raiz, orient=tk.HORIZONTAL)
        cuerpo.pack(fill=tk.BOTH, expand=True, padx=8)
        izq = ttk.Frame(cuerpo)
        self.lista = tk.Listbox(izq, exportselection=False, width=40)
        v = ttk.Scrollbar(izq, command=self.lista.yview)
        self.lista.configure(yscrollcommand=v.set)
        v.pack(side=tk.RIGHT, fill=tk.Y)
        self.lista.pack(fill=tk.BOTH, expand=True)
        self.lienzo = tk.Canvas(cuerpo, background="#404040", highlightthickness=0)
        cuerpo.add(izq, weight=1)
        cuerpo.add(self.lienzo, weight=3)
        self.lista.bind("<<ListboxSelect>>", lambda e: self.mostrar())
        self.lista.bind("<Delete>", lambda e: self.quitar())
        self.lienzo.bind("<Configure>", lambda e: self._dibujar())

    @staticmethod
    def _texto(valor: float) -> str:
        return f"{valor:g}".replace(".", ",")

    def _elegida(self) -> int | None:
        return next(iter(self.lista.curselection()), None)

    def agregar(self, rutas=None):
        rutas = rutas or filedialog.askopenfilenames(
            parent=self.raiz, title="Agregar archivos",
            filetypes=[("Digital Micrograph", " ".join(f"*{x}" for x in cc.FORMATOS))])
        errores = []
        for ruta in map(Path, rutas):
            if ruta in self.rutas:
                continue
            try:
                self.abierta = cc.leer(ruta)
            except (OSError, ValueError) as e:
                errores.append(f"{ruta.name}: {e}")
                continue
            self.rutas.append(ruta)
            self.lista.insert(tk.END, ruta.name)
        if errores:
            messagebox.showerror(TITULO, "\n".join(errores), parent=self.raiz)
        self._elegir(len(self.rutas) - 1)

    def quitar(self):
        i = self._elegida()
        if i is not None:
            del self.rutas[i]
            self.lista.delete(i)
            self._elegir(min(i, len(self.rutas) - 1))

    def _elegir(self, i: int):
        self.lista.selection_clear(0, tk.END)
        if i >= 0:
            self.lista.selection_set(i)
            self.lista.see(i)
        self.mostrar()

    def _leer_ajustes(self) -> bool:
        """Pasa los campos a `self.op`. Si un valor no es válido, vuelve al anterior y devuelve False."""
        try:
            valores = {n: float(c.get().replace(",", ".")) for n, c in self.campos.items()}
            if not all(0 <= x < 50 for x in valores.values()):
                raise ValueError
        except ValueError:
            for n, c in self.campos.items():
                c.delete(0, tk.END)
                c.insert(0, self._texto(getattr(self.op, n)))
            self.var_estado.set("El porcentaje tiene que ser un número desde 0 y menor que 50.")
            return False
        self.op = cc.Opciones(**valores, barra=self.var_barra.get())
        return True

    def aplicar(self):
        anterior = self.op
        if self._leer_ajustes() and self.op != anterior:
            self.mostrar()

    def _imagen(self, ruta: Path) -> cc.Imagen:
        if self.abierta is None or self.abierta.ruta != ruta:
            self.abierta = cc.leer(ruta)
        return self.abierta

    def mostrar(self):
        """La vista previa del archivo elegido, igual a como se va a guardar."""
        i = self._elegida()
        self.vista = None
        if i is None:
            self.var_estado.set(VACIO)
        else:
            try:
                img = self._imagen(self.rutas[i])
                self.vista, _ = cc.convertir(img, self.op)
                escala = f"{img.pixel_nm:.4g} nm por píxel" if img.pixel_nm else "sin escala en el archivo"
                self.var_estado.set(f"{img.ruta.name}   {self.vista.width} × {self.vista.height} px, {escala}")
            except (OSError, ValueError) as e:
                self.var_estado.set(f"{self.rutas[i].name}: {e}")
        self._dibujar()

    def _dibujar(self):
        self.lienzo.delete("all")
        ancho, alto = self.lienzo.winfo_width(), self.lienzo.winfo_height()
        if self.vista is None or min(ancho, alto) < 20:
            return
        copia = self.vista.copy()
        copia.thumbnail((ancho, alto), Image.Resampling.LANCZOS)
        self.foto = ImageTk.PhotoImage(copia, master=self.raiz)
        self.lienzo.create_image(ancho // 2, alto // 2, image=self.foto)

    def guardar(self, carpeta=None):
        """Un .png por archivo, con el mismo nombre. Si ya existe, agrega _1, _2…"""
        if not self.rutas or not self._leer_ajustes():
            return
        carpeta = carpeta or filedialog.askdirectory(parent=self.raiz, title="Carpeta para los .png",
                                                     initialdir=str(self.rutas[0].parent))
        if not carpeta:
            return
        errores = []
        for n, ruta in enumerate(self.rutas, 1):
            self.var_estado.set(f"Convirtiendo {n} de {len(self.rutas)}: {ruta.name}")
            self.raiz.update_idletasks()
            try:
                im, metadatos = cc.convertir(self._imagen(ruta), self.op)
                base = guardado.base_libre(Path(carpeta) / ruta.stem, (".png",))
                cc.guardar(im, metadatos, guardado.con_extension(base, ".png"))
            except (OSError, ValueError) as e:
                errores.append(f"{ruta.name}: {e}")
        self.mostrar()
        self.var_estado.set(f"Imágenes guardadas: {len(self.rutas) - len(errores)}. Carpeta: {carpeta}")
        if errores:
            messagebox.showerror(TITULO, "\n".join(errores), parent=self.raiz)


def main():
    raiz = tk.Tk()
    app = App(raiz)
    if len(sys.argv) > 1:
        raiz.update()
        app.agregar(sys.argv[1:])
    raiz.mainloop()


if __name__ == "__main__":
    main()
