# Extractor de metadatos

Programa con ventana para ver los metadatos de mediciones e imágenes y guardarlos en un `.txt`. Muestra lo que trae
cada archivo; no modifica los originales.

**De dónde sale cada dato y qué hace cada función: [METODOS.md](METODOS.md).**

## Cómo abrirlo

Doble clic en `Abrir_Metadatos.bat`, o arrastrar uno o más archivos sobre él. La primera vez uv instala las librerías en
`%LOCALAPPDATA%\uv-envs\extractor-de-metadatos`.

## Uso

1. **Agregar archivos…**: uno o varios, de cualquier formato de la tabla. Al elegir uno de la lista se ven sus metadatos.
2. **Mostrar la lista completa**: en los formatos con muchos datos (`.dm3`, `.dm4`, `.tif`, fotos), la pantalla muestra
   los principales; con esta casilla, todos.
3. **Guardar todos en .txt…**: un archivo por cada uno (`archivo.ext_metadatos.txt`), con la lista completa, en la carpeta
   elegida. Si ya existe, agrega `_1`, `_2`…

## Formatos

| Archivo | Qué muestra |
|---|---|
| `.dat` del VSM Lake Shore | Unidades, configuración de la medición y resultados del equipo |
| `.txt`, `.xy` y otros `.dat` | El encabezado: las líneas que no son filas de números |
| `.raw` de Bruker (RAW1.01) | Muestra, fecha, tubo y barrido |
| `.spc` de EDAX | Fecha, tensión, tiempo vivo, detector y elementos marcados |
| `.dm3`, `.dm4` de Digital Micrograph | Escala, sesión, microscopio y cámara |
| `.tif` | Tamaño, y los datos de FEI/Thermo, Zeiss o ImageJ |
| `.png`, `.jpg` | Tamaño, textos, cámara y ubicación (GPS). En los `.png` de los otros programas del repositorio: la muestra, los parámetros y los ajustes |

Las fotos de celular pueden traer la ubicación donde se sacaron: queda en el `.txt`.
