# Plan: indexado de la FFT con una fase (.cif)

Estado: **borrador para acordar antes de escribir código.**

## Objetivo

A partir de las líneas medidas en Medidor-de-Redes-HRTEM (r, d, ángulo, tamaño del pico) y un
`.cif`, proponer el hkl de cada línea, el eje de zona [uvw] y generar una figura
como la armada a mano (`CoFe2O4_[111]_indexado_origen2.png`), sin pasar por VESTA.

## Archivos

- `fft_indexado.py`: funciones puras (sin interfaz). Sin dependencias nuevas
  (numpy + matplotlib).
- `fft_gui.py`: solo un botón **"Indexar con fase…"** que abre una ventana aparte.
- Biblioteca de fases: carpeta `Investigacion-Mauricio\Fases_database\` (un `.cif` por fase).
  El diálogo para elegir el `.cif` abre ahí.

## 1. Leer el `.cif`

- Celda (a, b, c, α, β, γ), operaciones de simetría, átomos (x, y, z, elemento,
  ocupación). Lector propio, chico.
- Generar todos los átomos de la celda aplicando las operaciones y quitando repetidos.
- **Control de la ficha**: comparar la fórmula que sale de los átomos generados con
  `_chemical_formula_sum`. Si no coinciden, avisar (es el error de origen de la ficha
  COD 5910063: daba Co₂FeO₄ en lugar de CoFe₂O₄).
- Funciona para cualquier celda (no solo cúbica): todo se calcula con el tensor
  métrico.

## 2. Lista de reflexiones de la fase

- Todos los hkl con 1/d hasta un poco más del radio máximo medido.
- Para cada uno: d, factor de estructura F = Σ f·exp(2πi·g·r) con f ≈ número
  atómico (aproximación; alcanza para saber qué está permitido y qué es intenso),
  multiplicidad.
- Permitida si |F|² > 1 % del máximo; si no, **prohibida**.

## 3. Comparar cada línea medida

- Tolerancia en d: **Δd = d·Δr/r + error de calibración** (2 % por defecto,
  modificable por el usuario en la ventana).
  Δr = radio equivalente de la mancha (√(área/π), en nm⁻¹); para líneas manuales,
  un paso de la FFT.
- Candidatos de cada línea: familias {hkl} cuyo d cae dentro de la tolerancia.
- Opciones:
  - incluir reflexiones prohibidas (F ≈ 0);
  - incluir **fracciones 1/3 y 2/3** de reflexiones permitidas (caso placas {111},
    como la 0017).

## 4. Buscar el eje de zona

1. Tomar las dos líneas más intensas que no sean paralelas.
2. Para cada par de hkl candidatos (con todas las variantes de signo y permutación),
   comparar el ángulo entre ellos con el medido (tolerancia ±3°, ajustable).
3. Eje de zona = g₁ × g₂, reducido a enteros chicos.
4. Puntuar: cada una de las demás líneas tiene que tener un candidato en esa zona
   (h·u + k·v + l·w = 0) con el ángulo correcto respecto de g₁.
5. Ordenar las soluciones: más líneas explicadas, menor error medio en d y en ángulo.
   Mostrar todas (las equivalentes por simetría se agrupan en una).

## 5. Resultados en la ventana "Indexar"

- Arriba: elegir `.cif`, tolerancias, opciones (prohibidas, fracciones).
- Lista de soluciones: [uvw], líneas explicadas, error medio.
- Tabla de la solución elegida: color, hkl, d teórico, d medido, diferencia %,
  ángulo medido y teórico.
- Figura (se actualiza al elegir otra solución):
  - **Patrón simulado** sobre los picos medidos: círculos vacíos con su hkl, girado
    para coincidir con g₁.
  - **Proyección de la estructura** según [uvw] (tipo VESTA): átomos en colores por
    elemento con leyenda, unas 3 × 3 celdas, orientada igual que la FFT; los
    planos de las líneas medidas dibujados de canto con los colores de las etiquetas.
  - Encabezado: fase, composición, grupo espacial, parámetros de red, eje de zona,
    imagen de origen. Nota corta si hay reflexiones prohibidas o fracciones.
- Botón **Guardar**: en la carpeta `<imagen>_FFT`:
  - `<imagen>_indexado.png` (la figura);
  - `<imagen>_indexado.csv` (tabla de la solución elegida).

## 6. Pruebas (sobre datos sintéticos y copias)

- Patrón sintético de CoFe₂O₄ según [111] y [110] → debe devolver ese eje.
- Mediciones de la 0017 (CSV) con la opción de fracciones → [111] y
  1/3(-4 2 2), 1/3(2 2 -4), 1/3(2 -4 2).
- Una fase no cúbica (hexagonal) para comprobar el tensor métrico.
- La ficha con error de origen → tiene que avisar.

## Fuera de este plan

- Intensidades dinámicas (el TEM no es cinemático: las intensidades son orientativas).
- Rayos X: plan aparte (`Indexador-de-Difractogramas\PLAN.md`), reciclando el código viejo de búsqueda de picos.
