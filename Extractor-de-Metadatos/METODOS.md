# Extractor de metadatos: de dónde sale cada dato

El programa no calcula: copia lo que trae el archivo. Los títulos de los datos principales están en español; los de las
listas completas son los del archivo.

- **`.dat` del VSM**: secciones entre asteriscos, con líneas «Clave valor». La medición («Experiment Data») no se
  incluye. Las listas de más de 20 valores se resumen.
- **Texto**: el encabezado son las líneas que no son filas de números.
- **`.raw`**: binario; cada dato está en una posición fija. Son las mismas que usa el Indexador de difractogramas.
- **`.spc`**: binario, con posiciones fijas. La fecha, la tensión, el tiempo vivo, la resolución, el azimut y la elevación
  se verificaron contra el `.txt` que exporta EDAX de la misma medición (22/12/2026).
- **`.dm3`, `.dm4`**: se leen con `ncempy`. Los datos principales (`PRINCIPALES_DM`) son los de la imagen, no los de la
  miniatura. El tamaño de píxel es la calibración guardada en el archivo.
- **`.tif`**: se lee con `tifffile`. **`.png`, `.jpg`**: con `Pillow`; la cámara y la ubicación salen de los campos EXIF.
- **`.png` de los otros programas**: el texto está en el campo «Description».

**Agregar un formato**: una función que recibe la ruta y devuelve `Metadatos`, y su extensión en `LECTORES`.

## Qué hace cada función

### `meta_core.py`

| Función | Qué hace |
|---|---|
| `Seccion` (datos) | Un grupo de datos. |
| `Metadatos` (datos) | Lo que trae un archivo además de sus datos medidos. |
| `limpio(valor)` | El valor como texto de una línea: sin caracteres de control, y las listas y textos largos, resumidos. |
| `_seccion(titulo, pares)` | Arma una `Seccion`, con los valores como texto de una línea. |
| `_con_datos(secciones)` | Sin las secciones vacías. |
| `texto(m, completo)` | Los metadatos como texto: una sección por bloque y una línea «dato = valor». Con `completo`, agrega la lista completa del archivo si la hay. |
| `_es_numero(t)` | True si el texto es un número (con punto o coma decimal). |
| `_es_fila(linea)` | True si la línea es de datos: solo números (dos o más, o uno solo). |
| `_vsm_dat(ruta, lineas)` | Archivo madre del VSM Lake Shore (.dat): secciones entre asteriscos con líneas «Clave valor». Una clave sola seguida de números es una lista. «Experiment Data» es la medición: no se incluye. |
| `_pares(linea)` | «Clave: valor» de una línea; si hay varios separados por espacios («kV: 200 Azimuth: 0»), cada uno. Una línea sin esa forma queda entera. |
| `leer_texto(ruta)` | .dat del VSM o cualquier texto: el encabezado, es decir, las líneas que no son filas de números. |
| `leer_raw(ruta)` | .raw de Bruker, versión RAW1.01. Las posiciones son las de `leer_raw` del Indexador de difractogramas. |
| `leer_spc(ruta)` | Espectro .spc de EDAX (binario). |
| `leer_dm(ruta)` | .dm3/.dm4 de Digital Micrograph: los datos principales de la imagen (no de la miniatura) y la lista completa. |
| `_aplanar(d, antes)` | Un diccionario con otros adentro, como pares: {"Beam": {"HV": 5}} → ("Beam.HV", 5). |
| `_grados(v)` | Grados, minutos y segundos → grados. |
| `_exif(im)` | (cámara y ubicación (GPS), si están; todos los campos EXIF). |
| `_de_nuestros_programas(texto_png)` | El texto que dejan nuestros programas en sus .png, separado en secciones. |
| `leer_imagen(ruta)` | .png o .jpg: tamaño y resolución, los textos que trae y los datos de la cámara. |
| `leer_tif(ruta)` | .tif: datos básicos y lo que dejaron el microscopio (FEI/Thermo, Zeiss) o ImageJ. La lista completa son todos los campos del archivo. |
| `leer(ruta)` | Los metadatos de un archivo, según su extensión. ValueError si no se puede leer. |

### `meta_gui.py`

| Función | Qué hace |
|---|---|
| `App` | La ventana: lista de archivos y metadatos del elegido. |
| `App.agregar`, `App.quitar` | Archivos de la lista. Los que no se pueden leer se informan y no se agregan. |
| `App.mostrar` | Los metadatos del archivo elegido, con la lista completa o sin ella. |
| `App.guardar` | Un `.txt` por archivo, sin reemplazar los que ya existen. |

`guardado.py` es el mismo de los otros programas; de él se usan `base_libre` y `con_extension`.
