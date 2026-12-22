# Generador de figuras TEM-EDS

Programa con ventana para armar una figura con una imagen TEM a la izquierda y su EDS a la
derecha: espectro con los picos rotulados, inset y tabla de cuantificación. Cada archivo se
abre por separado, así que no hace falta que se llamen igual. **Elegir el par correcto queda a
cargo de quien lo usa**: el programa no puede comprobarlo.

**Qué se hace con los datos y qué hace cada función: [METODOS.md](METODOS.md).**

## Cómo abrirlo

Doble clic en `Abrir_TEM-EDS.bat`. La primera vez uv instala las librerías en
`%LOCALAPPDATA%\uv-envs\generador-de-figuras-tem-eds`, fuera de Google Drive.

## Uso

1. **Abrir imagen TEM…**: `.dm3`, `.dm4`, `.tif`, `.png`… Conviene el `.dm3`: trae la escala.
   Un `.png` no la trae (hay que escribirla) y puede tener ya dibujada otra barra.
2. **Abrir EDS…**: `.spc` de EDAX, o `.csv` / texto con dos columnas (canal o energía, y cuentas).
   - La energía por canal sale del `.spc`; para un `.csv`, del `.spc` del mismo nombre si está al
     lado. Si no, la pregunta.
   - Si al lado hay un `.txt` de EDAX con el mismo nombre, abre también la cuantificación.
3. **Abrir cuantificación (.txt)…**: solo si está en otro lugar o con otro nombre.
4. **Ajustar**: título, elementos, rango de energía, suavizado. Los cambios se aplican con Enter o
   al salir del campo.
   - **Con el mouse**, en el espectro y en el inset: rueda = zoom en energía; Ctrl + rueda =
     zoom vertical; arrastrar = mover; doble clic = volver a la vista inicial; clic derecho en un
     rótulo = quitarlo. La altura se ajusta sola hasta que se usa Ctrl + rueda.
   - **Agregar inset** (opcional): apretar el botón y arrastrar sobre el espectro la zona que
     se quiere ampliar (Esc cancela). Se cambia de lugar arrastrándolo del borde y de tamaño
     arrastrando la esquina de abajo a la derecha. El mismo botón lo quita.
   - **Comentarios** (opcional): texto libre debajo de la tabla. **Agregar relación atómica…**
     escribe ahí la de los elementos que se elijan.
   - **Aspecto…**: letras, color, contraste, qué se muestra, tamaño, resolución y formato
     (png, pdf, svg, tif).
5. **Guardar figura…**: se abre en la carpeta de la imagen y sugiere `<imagen>_TEM-EDS`, o con
   `_1`, `_2`… si ya existe. Lo que se ve es lo que se guarda. Con el
   formato png guarda además un `.pdf` vectorial, para LaTeX (la imagen TEM va como imagen). Al lado queda
   `<figura>_metodologia.txt`, con cómo se hizo.
6. **Guardar análisis** (Ctrl+S): archivo `.anaeds` para seguir editando. Incluye el EDS y la
   cuantificación; la imagen no, por el peso: la busca donde estaba o junto al análisis.

## ¿Cómo se hizo?

El botón **«¿Cómo se hizo?»** abre una pantalla con la lista de lo que se hizo: la imagen, el espectro, cada elemento (por qué
se rotuló o no, con su gráfico y sus números) y la tabla. Debajo de cada explicación hay links al **código**, solo para
mirarlo. «Volver» o Esc cierra.

## Para tener en cuenta

- Al abrir, la figura solo lleva datos de los archivos. Lo demás lo agrega quien la usa.
- La cuantificación es la de EDAX, sin recalcular.
- Solo se rotulan los elementos de la lista. Un pico puede coincidir con la energía de un elemento y ser de otro: el
  rótulo no lo identifica.

## Archivos

- `eds_core.py`: lectura y dibujo (funciones puras). `eds_gui.py`: ventana.
- `lineas.py`: energías de las líneas. `imagen.py`: copia de partes de Medidor-de-Redes-HRTEM.
- `metodologia.py`: los textos y gráficos de «¿Cómo se hizo?». Si cambia un criterio, hay que actualizarlos, y también
  `METODOS.md`.
- `pantalla_como.py` y `guardado.py`: iguales en los programas de análisis.
