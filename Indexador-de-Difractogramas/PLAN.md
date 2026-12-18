# Plan: herramienta de DRX (picos, indexado y sugerencia de fases)

Estado: **etapas 1 a 4 hechas** (15/12/2026); la 5 queda opcional. Uso y método final: `README.md`.

> Cambió después del plan: el programa está en su propia carpeta (`Indexador-de-Difractogramas\`), los
> archivos se llaman `xrd_*` y `cristal.py`, y al guardar se elige nombre y carpeta. Donde este
> documento diga otra cosa, vale `README.md`.

## Objetivo

Cargar el `.raw` del difractómetro como archivo madre, ver sus datos de medición,
encontrar los picos, indexarlos con fases (`.cif`) y **sugerir qué compuestos** los
explican, como HighScore. **Sin Rietveld.**

Sobre "orientaciones": en polvo, cada pico es una familia de planos {hkl}, no una
orientación del cristal como en la FFT. Lo que sí se puede ver es **orientación
preferencial**: una familia mucho más intensa que lo calculado. Va como columna en la tabla.

## Forma de trabajo

- Por etapas; cada una se prueba y se acuerda antes de seguir.
- En cada etapa se declara qué método, funciones y librerías se usan. Eso queda en
  `README_DRX.md`: método, fórmula, parámetros y sus valores por defecto, limitaciones.
- Estilo funcional: funciones puras en `drx_core.py` (reciben datos, devuelven datos
  nuevos); la ventana, aparte.

## Archivos (en `Medidor-de-Redes-HRTEM\`)

| Archivo | Contenido |
|---|---|
| `drx_core.py` | lectura, fondo, picos, indexado, sugerencias, figuras, CSV |
| `drx_gui.py` | ventana tk |
| `Abrir_DRX.bat` | lanzador, mismo entorno uv que FFT |
| `README_DRX.md` | uso y metodología |

Librerías: numpy, scipy, matplotlib y tkinter (todas ya están). `fft_indexado.py` se
importa (`leer_cif`, `reflexiones`) y **no se modifica**.

---

## Etapa 1: leer, mostrar, convertir, graficar

**Lectura del `.raw`** (Bruker RAW1.01): lector propio con `struct`, sin DiffPy. Probado:
da exactamente las mismas intensidades que tus `.xy` en las tres muestras. También abre
`.xy`/`.dat`/`.txt`.

**Metadata.** Lo que traen tus archivos:

| Dato | Valor |
|---|---|
| Fecha y hora, tal como figuran en el archivo | p. ej. 09/24/26 09:48:27 |
| Identificador de muestra | p. ej. `20260924_U0Fe50Co50_18h_295C` (a veces vacío) |
| Ánodo | Cu |
| Kα1 / Kα2 / Kα media | 1,5406 / 1,54439 / 1,54184 Å |
| Kβ, relación Kα2/Kα1 | 1,39222 Å, 0,5 |
| Tubo | 40 kV, 30 mA |
| Rango, paso, puntos | 10–90°, 0,01988°, 4026 |
| Tiempo por paso declarado | 260,1 s (*) |
| Radio del goniómetro | 217,5 mm |
| Rendija de divergencia | 0,6° |
| Otras rendijas, Soller, filtro Kβ | hay códigos; falta confirmar su significado (**) |

(*) No es tiempo real por punto: 4026 × 260 s serían 12 días. Probablemente es el tiempo
acumulado por un detector lineal. Se muestra como "declarado".
(**) La posición de estos campos la conozco por lectores de código abierto, no por un manual
de Bruker. Los inseguros se muestran así, o no se muestran.

**Exportar `.xy`** con el mismo encabezado que los que ya tenés.

**Gráfico** (estilo de `analisis-difractogramas.ipynb`): ticks hacia adentro en los cuatro
bordes, línea + círculos blancos, leyenda sin recuadro. Individual o **apilado** sin
separación, con los difractogramas que se elijan, en el orden y color que se elijan.

## Etapa 2: buscar los picos (a decidir)

Comparación con difractogramas simulados: el fondo de tu muestra 18h_295C, ruido de conteo
y 10 picos conocidos, 40 repeticiones. El ruido es de ~80 cuentas.

| Método | Pico de 150 | de 250 | de 400 o más | Falsos por difractograma | Separa dos picos a 0,55° |
|---|---|---|---|---|---|
| Altura mínima fija (`problema-A5`) | 95 % | 98 % | 100 % | **137** | sí |
| **A. Prominencia sobre el ruido** (K = 6) | 59 % | 100 % | 100 % | **0,03** | no |
| B. Segunda derivada (K = 4) | 16 % | 69 % | 100 % | 0,05 | **sí** |
| C. Ondículas (CWT) | 75 % | 98 % | 100 % | 2,5 | a medias |

**Propuesta: A para encontrar picos + B solo para detectar picos dobles dentro de uno ya
encontrado.** Se aprovecha lo mejor de cada uno. (La combinación todavía no está probada.)

Pasos:
1. **Suavizado** gaussiano, σ = 5 puntos (0,1°), solo para detectar. `gaussian_filter1d`.
2. **Fondo** SNIP: recorta los picos en forma iterativa, con ventana de 1,5°. Función propia.
3. **Ruido** de conteo (Poisson): σ = √N, reducido según el suavizado.
4. **Detección**: señal/ruido con prominencia ≥ **K = 6** y ancho entre 0,1° y 2°.
   `scipy.signal.find_peaks`.
5. **Picos dobles**: mínimos de la segunda derivada. `savgol_filter`.
6. **Ajuste** sobre los datos sin suavizar: pseudo-Voigt con doblete Kα1/Kα2 y fondo lineal;
   los solapados, juntos. `scipy.optimize.curve_fit`.
   pV = η·Lorentz + (1−η)·Gauss. Da 2θ, altura, área, FWHM y sus errores.
7. d = λ / (2 sen θ), con λ = Kα1 del `.raw`.

K es ajustable y se pueden agregar o quitar picos con clic. Con A y K = 6 se encuentran 16
picos en U0Fe50Co50 y 10 en 18h_295C.

## Etapa 3: indexar con `.cif`

- Una o **varias fases**, cada una con su color.
- Reflexiones de cada fase con multiplicidad e intensidad Σ|F|² × Lorentz-polarización
  (orientativa: f ≈ número atómico).
- Un pico coincide si su d difiere menos que la tolerancia (1 %). Entre varios candidatos
  gana el que sigue el **corrimiento común** de la fase.
- Marcas: **dudoso**, **sin asignar** e intensidad observada/calculada.
- Figura: difractograma con hkl y, debajo, barras de cada fase. Tabla CSV.

## Etapa 4: sugerir compuestos

El programa compara los picos con **todos** los `.cif` de una biblioteca
(`Investigacion-Mauricio\Fases_database\`) y arma una lista ordenada:

1. Para cada fase, prueba un corrimiento de red entre −1 % y +1 %.
2. Puntaje = (parte de la intensidad medida que explica) × (parte de la intensidad
   calculada que aparece). Penaliza las fases a las que les faltan líneas intensas.
3. Se acepta la mejor, se sacan sus picos y se repite con lo que queda (mezclas).
4. Filtro por elementos posibles (p. ej. Fe, Co, O, C, H).

Prueba previa con los 9 `.cif` que ya tenés:

| Muestra | Sugerencia | Sin explicar |
|---|---|---|
| 18h_295C | CoFe (Wairauite) 3 picos + espinela 7 picos | ninguno de 10 |
| U0Fe50Co50 | espinela 7 picos; el resto, hidróxido doble laminar (coincidencia pobre) | 23,7° |

- **Límite**: no distingue espinelas entre sí. CoFe₂O₄, Fe₃O₄ y la ferrita hexagonal dan
  puntajes casi iguales: la lista los muestra juntos como "equivalentes".
- Solo sugiere lo que está en la biblioteca. HighScore usa la base PDF, que es paga.

## Etapa 5 (opcional): ampliar la biblioteca desde COD

Buscar por elementos en la Crystallography Open Database (gratuita) y bajar los `.cif`
elegidos a `Fases_database\`. Usa internet, siempre con confirmación.

---

## Salidas

Carpeta `<difractograma>_DRX` al lado del `.raw`, sin pisar resultados anteriores:
`<nombre>.xy`, `<nombre>_metadata.csv`, `<nombre>_picos.csv`, `<nombre>_indexado.png`.

## Pruebas (copias en carpeta temporal)

Picos simulados con posición y ancho conocidos; fondo solo; `.raw` contra `.xy`; las
muestras U0Fe50Co50, 18h_295C y U0Fe65Co35; ficha 5910063 sin corregir → tiene que avisar.

## Para acordar

1. Método de picos: ¿A + B como está propuesto?
2. ¿Creo la carpeta `Fases_database\` con **copias** de los `.cif` que ya tenés?

`.cif` de FeCo: ya hay uno, `charlita-doctorado\XRD\U0Fe50Co50\CoFe Awairauita.cif`
(Wairauite, CoFe, Pm-3m, a = 2,857 Å). No hace falta buscar otro para empezar.

## Fuera de este plan

Rietveld, cuantificación, tamaño de cristalita (falta el ancho instrumental).
