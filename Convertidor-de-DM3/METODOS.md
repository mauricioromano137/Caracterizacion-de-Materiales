# Convertidor de DM3 a PNG: cómo se hace cada cosa

## 1. Contraste

El `.dm3` guarda cuentas; el `.png`, 256 grises (0 = negro, 255 = blanco).

    gris = 255 · (cuentas − negro) / (blanco − negro)        redondeado, y limitado entre 0 y 255

- `negro`: las cuentas por debajo de las que está el porcentaje elegido de los píxeles (0,1 % de entrada).
- `blanco`: las cuentas por encima de las que está el otro porcentaje (0,1 % de entrada).

Se calculan para cada imagen por separado: el mismo gris en dos `.png` no corresponde a las mismas cuentas. Los valores
usados quedan en los metadatos.

## 2. Barra de escala

El largo es el mayor valor 1, 2 o 5 × 10ⁿ que no supera un octavo del ancho de la imagen, el mismo criterio que en
Medidor-de-Redes-HRTEM. En píxeles, `largo / tamaño de píxel`. El tamaño de píxel es la calibración guardada en el archivo;
si no la trae en una unidad de longitud, no hay barra. La barra reemplaza los píxeles que cubre.

## 3. Metadatos

Texto en el campo «Description» del `.png`. Los datos del microscopio son los que trae el archivo (`DATOS_DM`).

## Verificación (22/12/2026)

Con dos `.dm3` de 2048 × 2048: las cuentas y el tamaño de píxel leídos son iguales a los de Medidor-de-Redes-HRTEM; fuera de
la barra, cada píxel del `.png` es el de la fórmula; la barra de 5 nm mide 145 píxeles, que son 5,01 nm. No se probó con un
`.dm4`.

## Qué hace cada función

### `conv_core.py`

| Función | Qué hace |
|---|---|
| `Imagen` (datos) | Una imagen de microscopía. |
| `Opciones` (datos) | Cómo se convierte. |
| `leer(ruta)` | Abre un .dm3 o .dm4. Si es una pila de imágenes, toma la primera. ValueError si no se puede leer. |
| `_datos(tags)` | Los DATOS_DM que trae el archivo, tomados de la imagen y no de la miniatura. |
| `limites(cuentas, op)` | (cuentas que van a negro, cuentas que van a blanco), según el % de píxeles de cada extremo. |
| `a_grises(cuentas, negro, blanco)` | Cuentas → 256 grises: 0 hasta `negro`, 255 desde `blanco` y proporcional entre los dos. |
| `largo_redondo(objetivo)` | El mayor 1, 2 o 5 × 10ⁿ que no supera `objetivo`. |
| `_fuente(alto)` | Letra de la barra de escala: Arial negrita o, si no está, la de Pillow. |
| `dibujar_barra(im, pixel_nm)` | Barra de escala blanca con borde negro, abajo a la izquierda. Devuelve el largo escrito. |
| `convertir(img, op)` | (imagen de 8 bits con todos los píxeles del original, metadatos como texto). |
| `guardar(im, metadatos, ruta)` | Escribe el .png con sus metadatos adentro. |

### `conv_gui.py`

| Función | Qué hace |
|---|---|
| `App` | La ventana: lista de archivos, contraste y vista previa. |
| `App.agregar`, `App.quitar` | Archivos de la lista. Los que no se pueden leer se informan y no se agregan. |
| `App.aplicar` | Toma los valores de los campos y actualiza la vista previa. |
| `App.mostrar` | Convierte la imagen elegida y la muestra. |
| `App.guardar` | Un `.png` por archivo, sin reemplazar los que ya existen. |

`guardado.py` es el mismo de los otros programas; de él se usan `base_libre` y `con_extension`.
