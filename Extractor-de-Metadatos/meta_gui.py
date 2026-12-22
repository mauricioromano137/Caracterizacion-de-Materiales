"""Ventana del extractor de metadatos.

Uso (con uv):
    uv run meta_gui.py [archivo ...]

La lectura de cada formato está en meta_core.py (funciones puras); este archivo solo maneja la ventana.
"""

from __future__ import annotations

import sys
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import guardado
import meta_core as mc

TITULO = "Extractor de metadatos"
TODOS = " ".join(f"*{e}" for e in mc.LECTORES)
TIPOS = [("Todos los formatos", TODOS), ("VSM y texto", "*.dat *.txt *.xy"), ("Difractogramas", "*.raw"),
         ("Microscopía", "*.dm3 *.dm4 *.tif *.tiff"), ("EDS", "*.spc"), ("Imágenes", "*.png *.jpg *.jpeg")]


class App:
    """Lista de archivos a la izquierda; a la derecha, los metadatos del elegido."""

    def __init__(self, raiz: tk.Tk):
        self.raiz = raiz
        self.archivos: list[mc.Metadatos] = []
        raiz.title(TITULO)
        raiz.geometry("1040x660")
        ttk.Style(raiz).theme_use("clam")
        barra = ttk.Frame(raiz, padding=(8, 8, 8, 4))
        barra.pack(fill=tk.X)
        for texto, orden in (("Agregar archivos…", self.agregar), ("Quitar de la lista", self.quitar),
                             ("Guardar todos en .txt…", self.guardar)):
            ttk.Button(barra, text=texto, command=orden).pack(side=tk.LEFT, padx=(0, 4))
        self.var_completo = tk.BooleanVar(value=False)
        self.casilla = ttk.Checkbutton(barra, text="Mostrar la lista completa", variable=self.var_completo,
                                       command=self.mostrar)
        self.casilla.pack(side=tk.LEFT, padx=(12, 0))
        self.var_estado = tk.StringVar(value="Agregá uno o más archivos.")
        ttk.Label(raiz, textvariable=self.var_estado, padding=(8, 4)).pack(side=tk.BOTTOM, fill=tk.X)
        cuerpo = ttk.PanedWindow(raiz, orient=tk.HORIZONTAL)
        cuerpo.pack(fill=tk.BOTH, expand=True, padx=8)
        izq, der = ttk.Frame(cuerpo), ttk.Frame(cuerpo)
        cuerpo.add(izq, weight=1)
        cuerpo.add(der, weight=2)
        self.lista = tk.Listbox(izq, exportselection=False, width=46)
        self.texto = tk.Text(der, wrap=tk.NONE, font=("Consolas", 10), state=tk.DISABLED)
        for marco, w in ((izq, self.lista), (der, self.texto)):
            v = ttk.Scrollbar(marco, command=w.yview)
            h = ttk.Scrollbar(marco, orient=tk.HORIZONTAL, command=w.xview)
            w.configure(yscrollcommand=v.set, xscrollcommand=h.set)
            v.pack(side=tk.RIGHT, fill=tk.Y)
            h.pack(side=tk.BOTTOM, fill=tk.X)
            w.pack(fill=tk.BOTH, expand=True)
        self.lista.bind("<<ListboxSelect>>", lambda e: self.mostrar())
        self.lista.bind("<Delete>", lambda e: self.quitar())
        self.mostrar()

    def agregar(self, rutas=None):
        rutas = rutas or filedialog.askopenfilenames(parent=self.raiz, title="Agregar archivos", filetypes=TIPOS)
        errores = []
        for ruta in map(Path, rutas):
            if ruta in (m.ruta for m in self.archivos):
                continue
            try:
                self.archivos.append(mc.leer(ruta))
            except (OSError, ValueError) as e:
                errores.append(f"{ruta.name}: {e}")
                continue
            self.lista.insert(tk.END, ruta.name)
        if errores:
            messagebox.showerror(TITULO, "\n".join(errores), parent=self.raiz)
        self._elegir(len(self.archivos) - 1)

    def quitar(self):
        for i in self.lista.curselection():
            del self.archivos[i]
            self.lista.delete(i)
            self._elegir(min(i, len(self.archivos) - 1))

    def _elegir(self, i: int):
        self.lista.selection_clear(0, tk.END)
        if i >= 0:
            self.lista.selection_set(i)
            self.lista.see(i)
        self.mostrar()

    def mostrar(self):
        """Los metadatos del archivo elegido. La casilla se habilita si además hay una lista completa."""
        elegido = self.lista.curselection()
        m = self.archivos[elegido[0]] if elegido else None
        self.texto.configure(state=tk.NORMAL)
        self.texto.delete("1.0", tk.END)
        if m:
            self.texto.insert("1.0", mc.texto(m, self.var_completo.get()))
        self.texto.configure(state=tk.DISABLED)
        self.casilla.configure(state=tk.NORMAL if m and m.completos else tk.DISABLED)
        if m:
            n = sum(len(s.datos) for s in m.completos)
            self.var_estado.set(f"{m.ruta}" + (f"   ({n} datos en la lista completa)" if n else ""))
        else:
            self.var_estado.set("Agregá uno o más archivos.")

    def guardar(self, carpeta=None):
        """Un «archivo.ext_metadatos.txt» por archivo, con la lista completa. Si ya existe, agrega _1, _2…"""
        if not self.archivos:
            return
        carpeta = carpeta or filedialog.askdirectory(parent=self.raiz, title="Carpeta para los metadatos",
                                                     initialdir=str(self.archivos[0].ruta.parent))
        if not carpeta:
            return
        try:
            for m in self.archivos:
                base = guardado.base_libre(Path(carpeta) / f"{m.ruta.name}_metadatos", (".txt",))
                guardado.con_extension(base, ".txt").write_text(mc.texto(m), encoding="utf-8-sig")
        except OSError as e:
            messagebox.showerror(TITULO, str(e), parent=self.raiz)
            return
        self.var_estado.set(f"Archivos guardados: {len(self.archivos)}. Carpeta: {carpeta}")


def main():
    raiz = tk.Tk()
    app = App(raiz)
    if len(sys.argv) > 1:
        app.agregar(sys.argv[1:])
    raiz.mainloop()


if __name__ == "__main__":
    main()
