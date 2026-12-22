# Medidor de redes HRTEM

Programa con ventana para medir distancias interplanares y ángulos sobre
la FFT de una zona (ROI) de una imagen de microscopía (TEM de alta resolución,
por ejemplo), e indexarla con una ficha `.cif`.

**Cómo se calcula cada cosa y qué hace cada función: [METODOS.md](METODOS.md).**

## Cómo abrirlo (con uv)

Doble clic en `Abrir_HRTEM.bat`, o desde una terminal en esta carpeta:

```
uv run fft_gui.py [ruta_de_la_imagen]
```

La primera vez uv instala las dependencias (`numpy`, `matplotlib`,
`pillow`, `ncempy`), que están en `pyproject.toml`. El `.bat` guarda el
entorno virtual en `%LOCALAPPDATA%\uv-envs\medidor-de-redes-hrtem`, fuera de Google
Drive, para que Drive no sincronice miles de archivos de librerías. Si lo
corrés a mano con `uv run`, conviene hacer lo mismo:

```
set UV_PROJECT_ENVIRONMENT=%LOCALAPPDATA%\uv-envs\medidor-de-redes-hrtem
```

## Uso

1. **Abrir imagen**: `.dm3`, `.dm4`, `.tif`, `.png`, `.jpg`. Al abrirla se
   calcula la FFT de la imagen entera.
   - **Escala**: los `.dm3`/`.dm4` y los TIFF de FEI/Thermo, Zeiss o
     ImageJ/Fiji traen el tamaño de píxel y se usa solo. Si la imagen no lo
     trae (un `.png`, por ejemplo), se abre un diálogo para escribirlo, o
     para medirlo trazando una línea sobre la barra de escala de la imagen
     e indicando cuánto mide. El botón "Escala…" permite cambiarlo después.
     Las medidas quedan en nm y nm⁻¹.
   - Para TEM conviene abrir el `.dm3` original y no un `.png` exportado:
     tiene toda la resolución y la escala exacta.
2. **Elegir la ROI** (zona de análisis): arrastrar con el mouse sobre la imagen (izquierda).
   La FFT de esa ROI aparece a la derecha. "Usar imagen completa" vuelve a
   toda la imagen.
3. **Zoom en la FFT**: rueda del mouse sobre la FFT (o la lupa de la barra
   de herramientas). "Ver FFT entera" vuelve al encuadre completo. La barra
   de escala en nm⁻¹ (abajo a la izquierda) se ajusta sola al zoom.
4. **Medir**: trazar el **diámetro**, arrastrando desde un spot hasta su
   spot opuesto (pasando por el centro). Mientras se arrastra, arriba se
   ve la medida en vivo. Al soltar, la línea se agrega a la tabla y sus
   medidas (radio, d y ángulo) aparecen arriba a la derecha de la FFT, en
   el color de la línea.
   **Detección automática** ("Detectar picos", segunda fila): busca los
   spots sola y agrega un diámetro por cada par de spots opuestos. La
   región de cada spot (segmentada a media altura) se pinta del mismo
   color que su etiqueta y su fila de la tabla; esa zona pintada es la
   marca del pico (no se dibuja línea).
   - "Umbral": cuántas veces tiene que sobresalir un spot del ruido (σ) para
     contarlo (5 de entrada). Más bajo encuentra spots más débiles, pero
     también falsos. Se descartan regiones alargadas (no son spots).
   - "máx." limita cuántos pares se agregan (los más intensos primero).
   - Volver a detectar reemplaza todos los picos (también los elegidos
     con clic); las líneas trazadas a mano quedan. La columna "Origen"
     dice si cada medida es manual o automática, con su señal en
     veces el ruido.
   - Los armónicos (2.º, 3.er orden de un mismo spot) aparecen como picos
     aparte, en la misma dirección y a 2 o 3 veces la distancia al centro.

   **Tres paneles**: la imagen original, la FFT (que queda siempre limpia,
   para comparar) y "Picos y mediciones": fondo negro con el centro
   marcado, donde aparecen los picos pintados y las líneas, así no se
   pierden aunque sean chicos. Los dos paneles de la FFT comparten el
   zoom, y se puede hacer clic, arrastrar o clic derecho en cualquiera.

   **Elegir un pico con un clic**: un clic izquierdo (sin arrastrar) cerca
   de un spot busca el máximo en esa zona, lo segmenta y lo mide igual que
   la detección automática. Si ahí solo hay ruido (menos de 3,5
   veces el ruido), avisa
   y no agrega nada. Si el pico ya estaba, lo selecciona en la tabla.

   **Clic derecho** sobre una línea o un pico: menú para eliminarlo o
   cambiarle el color.

   **Paleta**: lista de paletas para los colores ("Distintos", turbo,
   viridis, plasma, ...). Al elegir una se recolorean todas las líneas y
   picos, en orden, y las nuevas siguen esa paleta.

   **Opacidad de los picos (%)**: 100 = color lleno (por defecto); se
   aplica también a la figura guardada.

5. **Color y espesor**:
   - Sin ninguna fila seleccionada, "Elegir…" fija el color de las
     próximas líneas y "Auto" vuelve a los colores automáticos. El
     espesor elegido se usa para las próximas líneas.
   - Con una fila seleccionada en la tabla, "Elegir…" y el espesor le
     cambian el color o el grosor a esa línea. Un clic en una zona vacía
     de la tabla quita la selección.
6. **Borrar**: clic en la ✕ de su fila, clic derecho sobre la línea o el
   pico en la FFT (menú "Eliminar"), o Ctrl+Z para la última.
   "Borrar todas" limpia la tabla.
7. **Tamaño del texto**: en la segunda fila de controles se elige el
   tamaño de las etiquetas de resultados y el de las barras de escala (el
   grosor de las barras acompaña al texto). Se aplica también a la figura
   guardada.
8. **Guardar resultados**: crea una carpeta por análisis, con todos sus archivos. El
   diálogo se abre donde está la imagen y sugiere `<imagen>_FFT`; el nombre y el lugar
   se pueden cambiar. Nunca se pisa un análisis anterior: si la carpeta existe, crea
   `_1`, `_2`, `_3`… Contiene:
   - `<imagen>_mediciones.csv`: una fila por línea (color, espesor, extremos, diámetro,
     radio, d y ángulo).
   - `<imagen>_FFT.png` y `<imagen>_FFT.pdf` (para LaTeX: textos y líneas vectoriales, y las imágenes a 300 ppp):
     tres paneles, igual que en la ventana: la imagen original con su barra de
     escala y la ROI marcada; la FFT limpia; y el panel "Picos y mediciones" (fondo
     negro, mismo zoom que la FFT) con los picos pintados, las líneas, sus medidas en
     el mismo color y las barras de escala.
   - `<imagen>_metodologia.txt`: qué se hizo y cómo (ver abajo).

   Los `.png` llevan adentro sus metadatos: la imagen y su escala, la ROI y las mediciones; el del indexado, la
   fase, los criterios, el eje de zona, los planos y el parámetro de red.

## ¿Cómo se hizo?

El botón **«¿Cómo se hizo?»** (en la ventana principal y en la de indexado) abre una pantalla con
la lista de lo que se hizo y, al elegir un paso, la idea, las fórmulas y las cuentas con los
valores de ese análisis. Si hay una fila de la tabla elegida, abre en esa. «Volver» o Esc cierra.

Debajo de cada explicación hay links al **código** que hace ese cálculo, solo para mirarlo. Dentro
del código, los nombres subrayados llevan a las otras funciones del programa que se usan ahí.

Lo mismo queda como texto al guardar: `<imagen>_metodologia.txt` con las mediciones y
`<imagen>_indexado_metodologia.txt` con el indexado. Los textos están en `metodologia.py`: si se
cambia un criterio del cálculo, hay que actualizarlos, y también [METODOS.md](METODOS.md).

## Archivo de análisis (`.anahrtem`)

Guarda la ROI, la escala, las líneas y picos, los colores, los ajustes, el zoom y el indexado.

- **Guardar análisis** (Ctrl+S): la primera vez pregunta dónde; después actualiza ese mismo
  archivo. **Guardar como…**: otro archivo. «Guardar resultados» también deja uno en la carpeta.
- **Abrir análisis…**: deja la ventana como estaba y, si había un indexado, lo abre. También se
  puede arrastrar el archivo sobre `Abrir_HRTEM.bat`.
- La imagen **no** va adentro (pesa ~17 MB): se busca donde estaba, junto al archivo o una
  carpeta más arriba; si no aparece, el programa pregunta. Comprueba que sea la misma imagen.
- El `.cif` y la imagen de VESTA sí van adentro.

## Por qué se traza el diámetro

Medir entre dos spots opuestos (un par de Friedel) no depende de dónde
está exactamente el centro de la FFT: si el centro se marca corrido, la
distancia entre los dos spots no cambia, mientras que la distancia
centro-spot sí. Además, al promediar los dos spots se reduce el error de
marcar cada uno.

## Qué mide cada columna

- **Diámetro**: largo de la línea en el espacio recíproco, en nm⁻¹ (si la
  imagen está calibrada, como los `.dm3`) o en px⁻¹.
- **Radio** = diámetro / 2: la frecuencia espacial del spot.
- **d = 1 / radio**: la distancia interplanar, en nm (o px).
- **Ángulo**: en grados (0–180), desde la horizontal y en sentido
  antihorario tal como se ve en pantalla. Como un diámetro no tiene
  sentido, da igual desde cuál de los dos spots se empiece.

Cambiar la ROI, la escala o la ventana de Hann recalcula la FFT y borra las líneas
(el programa pregunta antes).

## Archivos

- `fft_core.py`: cálculos y dibujo (carga, ROI, FFT, medidas, barras de
  escala, guardado), todos como funciones puras.
- `fft_gui.py`: la ventana (tkinter + matplotlib).
- `metodologia.py` / `pantalla_como.py`: las explicaciones y la pantalla que las muestra.
- `guardado.py`: el diálogo de guardado, la sugerencia de nombres y la escritura del archivo
  de análisis (un `.zip` con `analisis.json`).
- `fft_analisis.py`: qué se guarda en el archivo de análisis y cómo se recupera.
- `pyproject.toml` / `uv.lock`: dependencias para uv.
- `Abrir_HRTEM.bat`: lanzador con doble clic.

## Indexar con una fase (.cif)

Botón **«Indexar con fase…»** (segunda fila). Abre una ventana aparte con una copia de
las líneas medidas (si cambiás las mediciones, volvé a abrirla). Hace falta la escala
en nm y al menos dos líneas no paralelas.

1. **Elegir .cif…**: la fase. Abre en tu base de fases (ver «Base de fases» en el README general), si está elegida.
   Si la fórmula que generan los átomos no coincide con la declarada en la ficha
   (error de origen, como en COD 5910063), aparece un aviso en rojo.
2. Opciones:
   - **Error de calibración (%)**: 2 % por defecto. La tolerancia en d de cada línea
     es Δd/d = Δr/r + calibración, con Δr el radio del pico (o un paso de la FFT
     para las líneas manuales).
   - **Tolerancia de ángulo (°)**: 3° por defecto.
   - **Incluir prohibidas**: reflexiones con F ≈ 0 (doble difracción).
   - **Incluir fracciones 1/3 y 2/3**: como las 1/3{422} de placas {111}.
3. **Buscar**: lista de ejes de zona [uvw] posibles, el mejor primero (más líneas
   indexadas, menor error). Al elegir uno se ve la tabla de hkl y la figura:
   - una celda vista según [uvw], con esferas sombreadas, enlaces catión–anión,
     aristas de la celda y los planos medidos en sus colores;
   - la FFT simulada: ○ = reflexión permitida, ○ punteado = fraccionaria o
     prohibida, ● = pico medido (su hkl está en la tabla, mismo color). Cada familia
     simulada lleva un rótulo junto a uno de sus spots. Lo simulado es todo lo que
     esa fase daría en esa orientación: no todo tiene por qué verse en la FFT;
   - la tabla y, debajo, el **parámetro de red calculado** con los spots indexados
     (a; o a, b, c y ángulos si la red no es cúbica). Sale de los d medidos y sus hkl por
     cuadrados mínimos: 1/d² = (h²+k²+l²)/a² en una cúbica. De la ficha se usan solo los
     hkl y la simetría. Los spots más lejanos pesan más. El ± es cuánto discrepan los spots
     entre sí: **no incluye el error de calibración del microscopio**, que suele ser mayor
     (1–2 %) y corre todos los valores juntos. Si la vista no alcanza para algún parámetro,
     lo dice.
4. **Tamaño de la red (celdas)**: radio de la red dibujada, en parámetros de red
   (1,35 por defecto; más chico = menos átomos y más grandes).
5. **Imagen de VESTA…**: usa una imagen exportada de VESTA (vista según el eje de
   zona encontrado, con los planos de la tabla) en lugar del dibujo propio.
   «Usar dibujo propio» vuelve al dibujo automático.
6. **Nota para la figura**: texto libre que va al pie (Enter para actualizar).
7. **Guardar**: `<imagen>_indexado.png`, `.pdf`, `.csv` y `_metodologia.txt`, en la misma carpeta que las mediciones
   indexadas (si no estaban guardadas, las guarda también). Otro indexado de las mismas
   mediciones se agrega ahí como `_indexado_1`, `_2`…

Limitaciones: f ≈ número atómico (las intensidades son orientativas; en TEM además
la difracción es dinámica). Los hkl se muestran con el eje de zona escrito en su
forma más simple ([1 1 1] y no [-1 1 1]); son equivalentes por simetría.
Cálculos en `fft_indexado.py`; ventana en `ventana_indexado.py`.

Posición de los picos detectados: ajuste parabólico en el máximo (con decimales de
píxel). No se corre aunque la mancha sea irregular o alargada; la mancha se usa
para dibujar y para el tamaño del pico (tolerancia del indexado).

## ROI libre

Marcá **«ROI libre (lazo)»** (primera fila) y dibujá el contorno a mano alzada sobre
la imagen. La FFT se calcula sobre el rectángulo que contiene el contorno, con lo de
afuera en cero y un borde suave hacia adentro (hace el papel de la ventana de Hann,
que en este modo no se usa). Desmarcá la opción para volver al rectángulo.
