# Indexador de difractogramas: picos, indexado y sugerencia de fases

Programa con ventana para difractogramas de polvo. Parte del `.raw` del equipo, busca los
picos, les asigna hkl con uno o más `.cif` y sugiere qué fases de una biblioteca los
explican. No hace Rietveld.

**Cómo se calcula cada cosa y qué hace cada función: [METODOS.md](METODOS.md).**

## Cómo abrirlo

Doble clic en `Abrir_XRD.bat`. La primera vez uv instala las librerías en
`%LOCALAPPDATA%\uv-envs\indexador-de-difractogramas`, fuera de Google Drive. Desde una terminal, con esa
ruta en `UV_PROJECT_ENVIRONMENT`: `uv run xrd_gui.py archivo.raw`.

## Uso

1. **Abrir .raw / .xy…**: uno o varios. El `.raw` es el archivo madre: trae la longitud de
   onda y los datos de la medición. Con un archivo de texto se usa Cu.
2. **A la izquierda**: la lista de difractogramas abiertos y los datos de la medición elegida.
   ▲ ▼ cambian el orden del apilado.
3. **Fondo y picos**. Los botones están en recuadros con título según la tarea: Fondo, Picos, Fases,
   Longitud de onda, Gráfico y Resultados. Al lado de cada botón se elige el método (por ahora, uno de
   cada uno).
   - **Calcular fondo**: calcula y dibuja solo el fondo.
   - **Buscar picos**: detecta y ajusta (calcula el fondo si falta). *Altura mínima (× ruido)*: cuántas veces tiene que sobresalir un pico
     respecto del ruido. Si faltan picos, bajarla; si sobran, subirla.
   - **Criterios del ajuste…**: cuándo se acepta el ajuste de un pico. Son cuatro valores, cada uno con
     su justificación escrita al lado: corrimiento máximo del centro (0,25°), FWHM mínimo (0,1°) y máximo
     (2°), y altura mínima en veces su error (2). Los anchos se usan también al detectar. «Aplicar» vuelve
     a ajustar los picos de este difractograma o de todos. Quedan en el análisis, la metadata y «¿Cómo se
     hizo?». Un pico sin ajuste dice en «¿Cómo se hizo?» qué criterio no cumplió, con sus valores.
   - *Suavidad (°)*: el fondo no sigue nada más angosto que ese valor. Más bajo se
     pega más a los datos; más alto es más rígido.
   - **Clic derecho** en el gráfico: agregar o quitar un pico. «Quitar pico» o Supr borran
     el elegido en la tabla.
4. **Fases**:
   - **Agregar fase (.cif)…**: una o varias, cada una con su color.
   - **Buscar en COD…**: busca fichas en internet, las ordena según los picos y muestra las líneas
     de la elegida sobre los datos. Se puede buscar de estas maneras:
     - **por elementos, «solo estos, o parte de ellos»** (hasta 8): consulta cada combinación, así
       que la primera vez tarda (unos 5 min con 5 elementos, 10 con 6, 20 con 7 y 45 con 8).
       Después, segundos;
     - **por elementos, «todos estos y hasta N más»**: una sola consulta, como en el sitio de COD.
       Encuentra la misma estructura con otro metal (con Co Fe y 2 más: ferritas con Zn, Cr, V…). Con C
       y H entran miles de compuestos orgánicos: conviene combinarlo con una celda o un nombre. Si
       son más de 3000 fichas, avisa;
     - **por nombre**, en inglés (`spinel`, `hydrotalcite`): una sola consulta;
     - **por celda**: los lados que se conozcan (a, b, c en Å) y un margen. Sirve para encontrar la
       misma estructura con otros metales. También es una sola consulta.

     Nombre y celda se pueden combinar. Si además se ponen elementos, filtran lo que vuelve, según la
     opción elegida. Se comparan las primeras «Fichas a comparar»; si entre las últimas sigue
     habiendo fases buenas o parciales, se comparan más. «Probar en el difractograma» la agrega al
     análisis; **«Guardar en mi base»** copia la ficha a tu base de fases. Lo que no se guarda
     no queda en la base.
   - **Sugerir de mi base…**: compara con todos los `.cif` de tu base de fases (ver «Base de fases»
     en el README general). «Carpeta de fases…» la cambia.
     Doble clic en una fase para agregarla.
   - *Diferencia máx. con la ficha (% en d)*: cuánto puede apartarse la d medida de la de la
     ficha. Con 1 %, una línea de 2,50 Å acepta picos entre 2,475 y 2,525 Å.
   - Abajo se lee la **celda medida** con los picos de cada fase, y cuánto difiere de la ficha. En una
     fase hexagonal, trigonal o tetragonal, a y c pueden diferir distinto: entonces se informan los dos.
   - En el gráfico: ▼ lleno = asignado; ▼ vacío y «?» = dudoso o sin asignar.
5. **Zoom**: rueda = 2θ; Ctrl + rueda = vertical; arrastrar = mover; doble clic = ver todo.
6. **Aspecto…** (recuadro Gráfico): línea, símbolo, colores, letras, títulos, ticks, qué se muestra y
   tamaño de la imagen. Se ve al instante. El nombre de la muestra se confirma con Enter.
   - **Comentario en la imagen**: texto libre (vacío de entrada), con fórmulas entre $ si hace falta
     (`CoFe$_2$O$_4$`). Aparece arriba a la izquierda; se mueve **arrastrándolo** en el gráfico.
   - Debajo del difractograma va un panel por fase, con su nombre, fórmula y ficha. Su alto se cambia
     **arrastrando el borde** entre el difractograma y las fases, o en «Alto de cada fase».
7. **Guardar**. Siempre se sugiere un nombre libre (`_1`, `_2`, `_3`…).
   - **Guardar individual…** (recuadro Gráfico): lo que se ve (si hay zoom, solo esa zona). Guarda un `.png` y,
     con el mismo nombre, un `.pdf` vectorial para LaTeX. Para SVG, escribir esa extensión en el nombre. El `.png`
     lleva adentro sus metadatos: la medición, los parámetros del análisis, las fases y los picos.
   - **Guardar apilado…**: todos los abiertos, uno abajo del otro, cada uno con sus picos y las
     líneas de **sus** fases justo debajo. Usa el zoom en 2θ.
   - **Exportar .xy…**: el difractograma en dos columnas.
   - **Exportar (carpeta)…** (recuadro Resultados): crea `<archivo>_XRD` (el nombre se puede cambiar) con
     `_indexado.png` y `_indexado.pdf` (completos, sin zoom), `_picos.csv`, `_metadata.csv` (medición y
     parámetros del análisis), `_metodologia.txt` (cómo se hizo), el `.xy` y el archivo de análisis.
8. **Archivo de análisis (`.anaxrd`)**: guarda todo lo abierto (difractogramas, picos, fases,
   ajustes, aspecto y zoom) para seguir otro día.
   - **Guardar análisis** (Ctrl+S): la primera vez pregunta dónde; después actualiza ese mismo
     archivo. **Guardar como…**: otro archivo.
   - **Abrir análisis…**: deja la ventana como estaba. También se puede arrastrar el archivo
     sobre `Abrir_XRD.bat`.
   - Incluye una copia de los `.raw` y `.cif`: se abre aunque los originales se muevan.

## ¿Cómo se hizo?

El botón **«¿Cómo se hizo?»** abre una pantalla con la lista de lo que se hizo: el fondo, cada pico, cada fase. Al elegir
un paso se ve el gráfico, la idea, las fórmulas con cada símbolo nombrado y las cuentas con los valores de esa
medición. Los botones **«Ver cómo»** abren la misma pantalla en el paso que corresponde. «Volver» o Esc cierra.

Debajo hay links al **código** de cada cálculo, solo para mirarlo. Los nombres subrayados llevan a las otras funciones.

Lo mismo, sin los gráficos, se guarda como `_metodologia.txt` al exportar los resultados. El detalle general de los métodos
y de cada función está en [METODOS.md](METODOS.md).

## Archivos y estilo

- `xrd_core.py`: funciones puras. Cada paso recibe datos y devuelve datos nuevos
  (`Medicion` → `Pico` → `Indexado` → figura o CSV). Los parámetros están al principio.
- `xrd_gui.py`: ventana, mouse y estado.
- `ventana_fases.py`: las ventanas para sugerir fases (base local y COD).
- `cod.py`: la consulta a COD y la preselección de fichas.
- `metodologia.py`: los textos y gráficos de «¿Cómo se hizo?». Si cambia un criterio del cálculo, hay que
  actualizarlos, y también `METODOS.md`.
- `pantalla_como.py`: la pantalla que los muestra (igual en los programas de análisis).
- `cristal.py`: lectura del `.cif` y reflexiones. Es una copia de esa parte de
  `fft_indexado.py` (analizador de TEM): una corrección en uno hay que repetirla en el otro.
- `guardado.py`: diálogo de guardado y archivo de análisis: un `.zip` con `analisis.json` (también es igual en todos los programas).
- Librerías: numpy, scipy, matplotlib, tkinter.
- `PLAN.md`: el plan acordado y la comparación de métodos de búsqueda de picos.
