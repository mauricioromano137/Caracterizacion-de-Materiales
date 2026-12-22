# Caracterización de materiales

Programas con ventana para analizar mediciones de caracterización de materiales. Todos tienen la
misma estructura: el cálculo separado de la ventana, un README con el uso, un METODOS.md con cómo se
calcula cada cosa y una pantalla «¿Cómo se hizo?» que muestra cada paso con los datos usados.

| Herramienta | Qué hace |
|---|---|
| [Indexador-de-Difractogramas](Indexador-de-Difractogramas/README.md) | Rayos X (DRX): fondo, picos, fases (.cif propios o de COD), planos (hkl) y celda medida. |
| [Medidor-de-Redes-HRTEM](Medidor-de-Redes-HRTEM/README.md) | HRTEM: FFT de una zona de la imagen, distancias interplanares, ángulos, indexado con una fase y parámetro de red. |
| [Generador-de-Figuras-TEM-EDS](Generador-de-Figuras-TEM-EDS/README.md) | Figura con una imagen TEM, su espectro EDS, un inset opcional y la cuantificación. |
| [Analizador-de-Ciclos-VSM](Analizador-de-Ciclos-VSM/README.md) | VSM: ciclos de histéresis M(H) de polvos y pastillas, con sus parámetros magnéticos, dM/dH y B(H). |
| [Extractor-de-Metadatos](Extractor-de-Metadatos/README.md) | Metadatos de mediciones e imágenes (`.dat`, `.raw`, `.dm3`, `.spc`, `.tif`, `.png`…), en pantalla y en `.txt`. |
| [Convertidor-de-DM3](Convertidor-de-DM3/README.md) | Imágenes `.dm3` y `.dm4` a `.png`, con barra de escala y metadatos. |

## Cómo abrir un programa

Doble clic en el `Abrir_*.bat` de su carpeta. Hace falta [uv](https://docs.astral.sh/uv/). La primera vez
arma el entorno de Python (unos minutos); después abre directo. El entorno y la caché de Python se
guardan en `%LOCALAPPDATA%`, fuera de esta carpeta.

## Base de fases

El indexador y el medidor usan una carpeta con fichas `.cif`: la base de fases. Es personal y no está
en este repositorio. Cada computadora anota dónde está en `carpetas.ini`, en esta carpeta (tampoco se
sube). La primera vez que hace falta, el programa pregunta cuál es. Para cambiarla: «Carpeta de
fases…» en «Sugerir de mi base…», o editar `carpetas.ini`:

    [carpetas]
    fases = D:\mis-datos\Fases_database
