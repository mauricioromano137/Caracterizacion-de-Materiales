# Convertidor de DM3 a PNG

Programa con ventana para pasar imágenes de Digital Micrograph (`.dm3`, `.dm4`) a `.png`. No modifica los originales.

**Qué se hace con los datos y qué hace cada función: [METODOS.md](METODOS.md).**

## Cómo abrirlo

Doble clic en `Abrir_Convertidor.bat`, o arrastrar uno o más archivos sobre él. La primera vez uv instala las librerías en
`%LOCALAPPDATA%\uv-envs\convertidor-de-dm3`.

## Uso

1. **Agregar archivos…**: uno o varios. Al elegir uno de la lista se ve como se va a guardar.
2. **Píxeles más oscuros a negro (%)** y **Píxeles más claros a blanco (%)**: el contraste. Se aplican con Enter o al salir
   del campo, y valen para todos los archivos de la lista.
3. **Barra de escala**: se dibuja si el archivo trae la calibración.
4. **Convertir todos a .png…**: un `.png` por archivo, con el mismo nombre y la misma cantidad de píxeles, en la carpeta
   elegida. Si ya existe, agrega `_1`, `_2`…

Cada `.png` lleva adentro sus metadatos: tamaño de píxel, datos del microscopio y contraste usado. Se leen con
[Extractor-de-Metadatos](../Extractor-de-Metadatos/README.md).

El `.png` tiene 256 grises; el `.dm3` conserva las cuentas de la cámara. Para medir, usar el `.dm3`.
