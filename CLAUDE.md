# Caracterizacion-de-Materiales

Programas de análisis del doctorado (ciencia de materiales). Repositorio git, privado por ahora:
https://github.com/mauricioromano137/Caracterizacion-de-Materiales. Los **datos** de medición están en
Google Drive (`Investigacion-Mauricio`), no acá.

## Cómo trabajar acá

- Todo en **español**. Términos del usuario: **ROI** (zona de análisis) e **inset** (gráfico chico dentro
  de otro).
- **No modificar los datos originales**: generar siempre archivos nuevos. Hacer solo lo pedido.
- Estilo **funcional**: cálculo puro en `*_core.py` (y afines), la ventana aparte (`*_gui.py`).
- Pruebas sobre **copias en una carpeta temporal**, nunca sobre los datos del usuario.
- Sin **cajas negras**: cada símbolo se nombra donde aparece; cada afirmación da la causa formal
  (criterio y valores), no una conclusión. Si cambia un cálculo, actualizar `metodologia.py` (pantalla
  «¿Cómo se hizo?») y `METODOS.md` (incluida la tabla «Qué hace cada función», que sale de los
  docstrings). El uso va en `README.md`.
- Mensajes cortos; avanzar de a un paso.
- Python con **uv**. Cada `Abrir_*.bat` fija el entorno en `%LOCALAPPDATA%\uv-envs\<proyecto>` y la
  caché en `%LOCALAPPDATA%\pycache\<proyecto>`. Nunca `.venv` ni `__pycache__` en el repositorio.
- Commits en español; subir a GitHub cuando el usuario lo pida.

## Archivos compartidos

`pantalla_como.py` y `guardado.py` son iguales en los tres programas: corregir en todos. `cristal.py`
(indexador) es copia de la parte `.cif` de `fft_indexado.py` (medidor); `imagen.py` (generador) es copia
de partes de `fft_core.py` y `fft_analisis.py`.

## Base de fases

Personal, fuera del repositorio. Cada computadora la anota en `carpetas.ini` (raíz, no se sube); la lee
`guardado.carpeta_fases()`. En la computadora del usuario está en
`Investigacion-Mauricio\Fases_database` (Drive).

## Programas

- **Indexador-de-Difractogramas** (`Abrir_XRD.bat`): `.raw` de Bruker; fondo, picos, criterios del
  ajuste, fases (base propia o COD por internet, con `urllib`: pasa por el proxy de Windows), hkl, celda
  medida. Análisis: `.anaxrd`. La caché de COD sigue en `%LOCALAPPDATA%\analizador-xrd\cod`.
- **Medidor-de-Redes-HRTEM** (`Abrir_HRTEM.bat`): FFT de una ROI, distancias, ángulos, indexado con
  `.cif` y parámetro de red. Análisis: `.anahrtem`.
- **Generador-de-Figuras-TEM-EDS** (`Abrir_TEM-EDS.bat`): imagen TEM + espectro EDS + inset y
  cuantificación. Análisis: `.anaeds`.
- Próximo: **Analizador-de-Ciclos-VSM** (se diseña en otro chat).

Los programas guardan cada análisis en una carpeta nueva al lado de los datos (`_XRD`, `_FFT`…; si
existe, `_1`, `_2`…).
