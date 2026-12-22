# Indexador de difractogramas: cómo se calcula cada cosa

Para usar el programa, ver [README.md](README.md). Acá está el cálculo de cada paso y, al final, qué hace
cada función. Con los números de una medición concreta, lo mismo está en el botón **¿Cómo se hizo?** y en
el archivo `_metodologia.txt` que se guarda con los resultados.

| Paso | Método | Función | Parámetro |
|---|---|---|---|
| [Lectura](#1-lectura) | formato Bruker RAW1.01 o texto | `leer` | — |
| [Fondo](#2-fondo) | arPLS | `pasos_fondo` | suavidad = 6° |
| [Detección](#3-detección-de-picos) | prominencia sobre el ruido | `detectar` | altura mínima = 6 × ruido |
| [Ajuste](#4-ajuste-de-picos) | pseudo-Voigt, cuadrados mínimos | `_ajustar_grupo` | ±0,9° |
| [Líneas de una ficha](#5-líneas-de-una-ficha-cif) | factor de estructura | `reflexiones_fase` | — |
| [Planos de cada pico](#6-planos-hkl-de-cada-pico) | corrimiento común de la red | `indexar` | diferencia máxima = 1 % |
| [Celda medida](#7-celda-medida) | cuadrados mínimos | `celda_medida` | — |
| [Fases posibles](#8-fases-posibles) | puntaje por intensidad explicada | `sugerir` | — |
| [Búsqueda en COD](#9-búsqueda-en-cod) | preselección por celda | `cod.py` | 30 fichas |

## Símbolos

| Símbolo | Qué es |
|---|---|
| 2θ | ángulo entre el haz que llega y el que sale |
| d | distancia entre planos, en Å |
| λ | longitud de onda de los rayos X |
| Kα1, Kα2 | las dos longitudes de onda que el tubo emite juntas |
| hkl | nombre de una familia de planos |
| a, b, c | lados de la celda, en Å |
| FWHM | ancho de un pico a la mitad de su altura |
| N | cuentas (fotones) en un punto |

## 1. Lectura

El `.raw` es el formato Bruker RAW1.01: trae las cuentas, el ángulo inicial, el paso, las longitudes de onda
y los datos de la medición.

- Las posiciones de cada dato salen de lectores de código abierto, no de un manual de Bruker. Se comprobó
  que da los mismos ángulos e intensidades que los `.xy` convertidos antes.
- «Tiempo por paso» se muestra como *declarado*: no parece el tiempo real por punto.
- Otras versiones (RAW2, RAW4, `.brml`) no se leen: el programa avisa.
- Un archivo de texto no trae la longitud de onda: se usa la del cobre, y el programa avisa.

De ángulo a distancia, con la ley de Bragg:

    d = λ / (2 · sen θ)        λ: la de Kα1

## 2. Fondo

Método arPLS (Baek et al., *Analyst* 140, 2015, 250). Se busca la curva `z` que pasa cerca de los datos `y` y a
la vez es suave. Es la que hace mínimo

    Σ w · (y − z)²  +  λs · Σ (z″)²

- `w`: peso de cada punto, de 0 a 1. `z″`: cuánto se curva `z`. `λs`: cuánto importa que sea suave.
- `λs = (S / (2π · paso))⁴`, con `S` la suavidad que se elige en la ventana, en °.

1. En la primera vuelta todos los puntos pesan 1.
2. Los que quedan por encima de la curva más que el ruido son picos: su peso baja hacia 0.
3. Se repite hasta que los pesos casi no cambian.

Así el fondo pasa por el medio del ruido, y no por debajo.

## 3. Detección de picos

1. Se suavizan los datos (promedio gaussiano, 0,10°). **Solo para detectar.**
2. **Ruido**: al contar N fotones, el azar hace variar la cuenta en √N. El suavizado lo reduce:
   `ruido = √( N / (2·√π·s) )`, con `s` el ancho del suavizado en puntos.
3. `señal/ruido = (datos suavizados − fondo) / ruido`.
4. **Prominencia** de un máximo: cuánto hay que bajar desde él antes de poder subir a otro más alto. No
   depende del fondo, a diferencia de una altura fija.
5. Se acepta un pico si su prominencia es al menos la «altura mínima» y su ancho está entre el FWHM
   mínimo y el máximo de «Criterios del ajuste» (0,1 y 2° si no se cambian).
6. **Picos dobles**: uno pegado a otro (a 0,25–1,2°) puede no llegar a ser un máximo. Se lo busca con la
   segunda derivada, que marca los cambios de curvatura: tiene que superar 4 veces su ruido.

## 4. Ajuste de picos

Sobre los datos **sin suavizar**, a ±0,9° de cada pico, se ajusta

    fondo + recta de corrección + A · [ η · Lorentz + (1 − η) · Gauss ]

    Gauss = exp(−4 · ln 2 · u²)      Lorentz = 1 / (1 + 4u²)      u = (2θ − centro) / FWHM

- `A`: altura. `η`: qué parte es Lorentz (0 a 1). Esta mezcla se llama pseudo-Voigt.
- A cada pico se le suma su Kα2: la misma forma, en el ángulo que da la ley de Bragg con su λ, y con la
  relación de intensidad del `.raw` (0,5). La posición que se informa es la de Kα1.
- Se busca el mínimo de `Σ (datos − curva)² / N`. Los picos que se solapan se ajustan juntos.

Qué se informa:

- **Posición, altura, FWHM y η**, del ajuste. El FWHM incluye el ancho que agrega el equipo.
- **Área**: Kα1 + Kα2. «I rel.» es el área en % de la del pico mayor.
- **±**: errores del ajuste. No incluyen el cero del equipo ni la altura de la muestra.
- **Sin ajuste**: no convergió, o no cumplió alguno de los **criterios del ajuste**. Se cambian en la
  ventana «Criterios del ajuste…». Esta es la justificación de cada valor de fábrica:

  | Criterio | Valor | De dónde sale |
  |---|---|---|
  | Corrimiento máximo del centro, respecto del máximo de los datos suavizados | 0,25° | Elegido: 2,5 veces el suavizado de la detección (0,10°). No viene del equipo. |
  | FWHM mínimo | 0,1° | Valor típico del ancho que agrega un difractómetro de laboratorio. No está medido en este equipo: se mide con un patrón (Si, LaB₆). |
  | FWHM máximo | 2° | Elegido. |
  | Altura mayor que N veces su error | 2 | Convención estadística: 95 % de confianza de que no es 0 (3 → 99,7 %). |

  Para que el ajuste pueda salir del rango admitido, y así decir que salió, el FWHM puede bajar hasta
  0,4 × el mínimo. Se dan el máximo y el ancho de los datos suavizados. En **¿Cómo se hizo?**, cada
  pico sin ajuste dice qué criterio no cumplió, con sus valores (por ejemplo «FWHM = 0,042°, menor que
  0,10°»), y su gráfico muestra en punteado la curva rechazada. La tabla exportada lo repite en la columna
  `motivo_sin_ajuste`.
- **Puntos dentro de ±2 veces el ruido**: el % de puntos de la zona cuyo resto, (datos − curva) / √cuentas,
  está entre −2 y +2. Si la diferencia fuera solo ruido, sería 95 %.

## 5. Líneas de una ficha (.cif)

    g = h·a* + k·b* + l·c*        d = 1 / |g|        2θ = 2 · arcsen(λ / 2d)
    F = Σ f · exp[2πi (h·x + k·y + l·z)]
    intensidad = Σ |F|² · (1 + cos²2θ) / (sen²θ · cos θ)

- `a*`, `b*`, `c*`: ejes de la red recíproca, que salen de la celda.
- `F`: cuánto difracta ese plano; suma todos los átomos de la celda. `x`, `y`, `z`: su posición. `f`: cuánto
  dispersa cada uno; se aproxima por su número atómico × ocupación.
- La suma de |F|² junta los planos con la misma d. El último factor es el de Lorentz y polarización
  (geometría del equipo).

La intensidad es **orientativa**: no incluye vibración de los átomos, absorción ni orientación preferencial. Si los
átomos de la ficha no dan la fórmula que declara, aparece un aviso.

## 6. Planos (hkl) de cada pico

La red real puede ser un poco más grande o más chica que la de la ficha. Eso corre los picos de manera
ordenada.

**Corrimiento de la red**

1. Se prueban corrimientos iguales en todas las direcciones, de − a + la «diferencia máxima», y queda el que
   hace coincidir más picos. Pesan más las líneas intensas.
2. Si la celda tiene un eje distinto (hexagonal, trigonal, tetragonal) se prueba además correr **a y c por
   separado**. Se acepta solo si así se explican **al menos 2 picos más**: con más libertad siempre se
   coincide mejor, y eso solo no prueba nada.

Cada línea se corre según cuánto depende de c:

    1/d² = [ (1 − w) / (1 + a)² + w / (1 + c)² ] / d_ficha²        w = (l · d_ficha / c_ficha)²

`w` va de 0 (planos como 110) a 1 (como 003). En esta fórmula `a` y `c` son los corrimientos.

Las celdas con tres lados distintos, o con ángulos distintos de 90° y 120°, se corren siempre por igual.

**Qué plano recibe cada pico**: el que menos se aparta de ese corrimiento. Si empatan, el más intenso. Se usan
líneas de al menos 1 % de intensidad calculada.

**Dudoso**, si pasa algo de esto:

- se aparta más de `0,3 % + 100 · Δθ / tan θ`, con Δθ = 0,025° (en radianes): un error de 0,05° en 2θ, que
  pesa más a ángulos bajos;
- otro pico coincide mejor con el mismo plano;
- es más de 5 veces más intenso que lo calculado para una línea débil (menos de 5 %).

**I med./calc.**: intensidad medida sobre calculada, escalada para que la mediana de la fase sea 1. Lejos de 1
puede ser orientación preferencial o un pico de otra fase en el mismo lugar.

## 7. Celda medida

Con los picos asignados y no dudosos se calcula la celda. De la ficha se usan los hkl y la forma, no el tamaño.

    (d_ficha / d)² = (1 − w) · X + w · Y        a = a_ficha / √X        c = c_ficha / √Y

- `X` e `Y` se buscan por cuadrados mínimos con todos los picos. Los de ángulo alto pesan más, porque un error
  en el cero del equipo los afecta menos.
- En una cúbica (o si los picos no alcanzan para separar a de c) toda la celda cambia por igual: `X = Y`. Es lo
  mismo que `a = d · √(h² + k² + l²)`.
- El **±** mide cuánto discrepan los picos entre sí. No incluye el cero del equipo ni la altura de la muestra.

No es un refinamiento Rietveld: usa solo las posiciones.

## 8. Fases posibles

    puntaje = (aparece de lo calculado) × (explica de lo medido) × 100

- *Aparece de lo calculado*: parte de la intensidad de la ficha que tiene un pico medido.
- *Explica de lo medido*: parte de la intensidad medida que cae en líneas de la ficha, entre los picos que
  quedan en esa ronda.

La mejor se acepta, se sacan sus picos y se repite con los que quedan, hasta 4 fases. A igual puntaje va
primero la que menos hay que correr.

| Calidad | Aparece de lo calculado | Picos |
|---|---|---|
| buena | ≥ 60 % | ≥ 3 |
| parcial | ≥ 40 % | ≥ 2 |
| pobre | el resto | |

**«=»**: explica los mismos picos casi igual de bien. Las espinelas (CoFe₂O₄, Fe₃O₄…) no se distinguen así; hace
falta otra técnica. Y solo puede proponer lo que está en la base.

## 9. Búsqueda en COD

[COD](https://www.crystallography.net) (Crystallography Open Database) es una base libre. Solo se le manda lo que se
escribe para buscar y los números de ficha.

1. **Lista**.
   - *Solo estos elementos, o parte*: una consulta por cada combinación (Fe; Co; Fe-O; …), con las fichas que
     tienen exactamente esos.
   - *Todos estos y hasta N más*: una sola consulta, con las fichas que tienen todos esos elementos y hasta N
     distintos, y celda de hasta 5000 Å³. Con más de 3000 fichas no se pide y se avisa (pasa, por ejemplo, con C y H:
     entran miles de compuestos orgánicos).
   - *Por nombre o por celda*: una sola consulta; los elementos, si hay, filtran lo que vuelve según la opción.
2. **Preselección**, solo con la celda. Cada pico que coincide suma −log₁₀(p), con p la probabilidad de que
   coincida por azar, y se resta lo esperado por azar. Una celda muy grande tiene líneas en todos lados: no suma.
   De las fichas casi iguales (composición, grupo y volumen ±1,5 %) queda la mejor. Por nombre no se descarta
   ninguna por este puntaje.
3. **Comparación** con los picos de las primeras, como en el punto 8. Si entre las últimas 10 comparadas hay
   alguna buena o parcial, se comparan 10 más, y así, hasta 3 veces «Fichas a comparar»: así no quedan afuera
   buenas candidatas que la celda sola había puesto más abajo.

Se dejan afuera las fichas sin átomos, las de más de 5000 Å³ y, si está tildado, las medidas fuera de 250–350 K o a
más de 1000 kPa. Las listas se guardan 30 días en `%LOCALAPPDATA%\indexador-de-difractogramas\cod`.

## Pruebas hechas

**Picos** simulados sobre el fondo de una medición real (~6000 cuentas, ruido ~80), 30 difractogramas con 10 picos
de 150 a 2500 cuentas y 0,35° de ancho:

- Encontrados: 100 %, sin picos falsos. Solo con fondo: 0,2 falsos por difractograma en promedio.
- El error de posición es el que informa el ajuste. Ancho: ±5 %; área: ±8 % (800 cuentas o más).
- Dos picos a 0,55° (800 y 500 cuentas): separados en 30 de 30.

Los picos simulados tienen la misma forma que se ajusta: con datos reales es esperable algo peor.

**a y c por separado**:

- Con líneas simuladas de fichas hexagonales, corridas hasta 0,9 %, la celda medida se apartó menos de 0,01 Å, salvo
  una con muchas líneas muy juntas (ferrita romboédrica), que se apartó 0,09 Å en c.
- Con picos puestos al azar, el 2 % de las comparaciones con fichas no cúbicas dio «buena» o «parcial» (7 de 360), y
  el 8 % con cúbicas (61 de 720).

---

## Qué hace cada función

Entre paréntesis, los datos que recibe. Las que empiezan con `_` son pasos internos de otra. «Datos» es un
conjunto de valores con nombre, no un cálculo. El código de las que calculan también se puede ver
desde el programa, en **¿Cómo se hizo?**.

### `xrd_core.py`

Cálculos para difractogramas de rayos X (DRX o XRD) de polvo. Funciones puras, sin ventana.

| Función | Qué hace |
|---|---|
| `Criterios` (datos) | Cuándo se acepta un pico y su ajuste. Se cambian en «Criterios del ajuste…». |
| `Radiacion` (datos) | Longitudes de onda del tubo. |
| `Medicion` (datos) | Un difractograma con sus datos y los métodos elegidos. |
| `_coma(v, dec)` | Número con coma decimal. |
| `leer_raw(ruta)` | Archivo binario de Bruker, versión RAW1.01 (la que exporta el equipo). |
| `_numeros(linea)` | Números de una línea de datos; acepta coma decimal (10,5 200) y coma separadora. |
| `leer_texto(ruta)` | Texto de dos columnas (2θ, intensidad); ignora encabezados y comentarios. |
| `leer(ruta)` | Abre un .raw o un archivo de texto. |
| `texto_xy(m)` | Contenido del .xy exportado: metadata como comentarios y dos columnas. |
| `d_de_2theta(dos_theta, onda)` | Ley de Bragg: d = λ / (2 sen θ). |
| `dos_theta_de_d(d, onda)` | Ley de Bragg al revés: 2θ = 2 · arcsen(λ / 2d). |
| `posicion_ka2(dos_theta, rad)` | 2θ donde aparece la línea Kα2 del pico cuya Kα1 está en `dos_theta`. |
| `lambda_fondo(m)` | Peso de la suavidad: λ = (L / 2π·paso)⁴. |
| `pasos_fondo(m)` | Fondo arPLS (mínimos cuadrados penalizados con pesos asimétricos; Baek et al., 2015). |
| `calcular_fondo(m)` | Fondo con el método elegido. |
| `fondo_arpls(m)` | El fondo: la última vuelta de pasos_fondo. |
| `Senal` (datos) | Datos suavizados, fondo y señal/ruido de cada punto. |
| `calcular_senal(m)` | Señal sobre ruido. El ruido de conteo es √N, reducido por el suavizado. |
| `_dobles(m, principales)` | Picos escondidos al costado de otro: mínimos marcados de la segunda derivada. |
| `principales(m, s, k)` | Índices de los máximos con prominencia ≥ k y ancho admitido. |
| `detectar(m, k)` | Posiciones 2θ aproximadas de los picos (antes del ajuste). |
| `Pico` (datos) | Un pico medido. |
| `pseudo_voigt(x, x0, altura, fwhm, eta)` | η·Lorentz + (1 − η)·Gauss, las dos con el mismo ancho y altura 1. |
| `_area_unitaria(fwhm, eta)` | Área de una pseudo-Voigt de altura 1. |
| `perfil(x, pico, rad)` | Pico completo: Kα1 + Kα2. |
| `_sin_ajuste(m, s, t, origen)` | Pico medido directamente sobre los datos suavizados. |
| `grupos_de_ajuste(pos, dist)` | Índices de picos consecutivos que se solapan y hay que ajustar juntos. |
| `_ajustar_grupo(m, s, pos, origenes)` | Ajusta juntos los picos que se solapan: fondo + recta + una pseudo-Voigt (Kα1 + Kα2) por pico. |
| `_motivos(cr, maximo, x0, alt, w, ex, ea, ew)` | Los criterios que no cumple un ajuste, cada uno con sus valores. Vacía = se acepta. |
| `_g(v)` | Número sin ceros de más, con coma decimal. |
| `texto_criterios(cr)` | Los criterios en una línea, para la metadata y «¿Cómo se hizo?». |
| `ajustar(m, posiciones, origenes)` | Ajusta los picos que están en `posiciones` (°); los solapados, juntos. |
| `buscar_picos(m, k)` | Detecta y ajusta todos los picos. |
| `agregar_pico(m, picos, t, busqueda)` | Agrega a mano el máximo más cercano a `t` y vuelve a ajustar a sus vecinos. |
| `quitar_pico(m, picos, i)` | Saca un pico y vuelve a ajustar los demás. |
| `FaseXRD` (datos) | Una ficha con sus líneas de polvo. |
| `texto_hkl(h)` | Escribe un hkl: «311», o «1 0 10» si hay índices negativos o de dos cifras. |
| `_clave_hkl(h)` | Orden para elegir la escritura más simple de un hkl. |
| `_representante(h, rotaciones)` | De los hkl equivalentes por simetría, el de escritura más simple (311 y no -1 3 1). |
| `lorentz_polarizacion(dos_theta)` | (1 + cos²2θ) / (sen²θ · cosθ), geometría de polvo sin monocromador. |
| `un_eje_distinto(celda)` | True si la celda es hexagonal, trigonal o tetragonal: a = b y un eje c distinto. |
| `parte_del_eje_c(hkl, d, c)` | Cuánto depende cada distancia d del eje c: 0 = nada (110), 1 = solo de c (003). |
| `reflexiones_fase(fase, onda, desde, hasta)` | Líneas de polvo de la fase: junta los hkl con el mismo d y calcula su intensidad. |
| `cargar_fase(ruta, m)` | Lee una ficha y calcula sus líneas en el rango medido. |
| `cargar_biblioteca(carpeta, m)` | Todas las fases de la carpeta y los mensajes de las que no se pudieron leer. |
| `Asignacion` (datos) | El plano que le tocó a un pico. |
| `Corrimiento` (datos) | Cuánto más grande (+) o más chica (−) es la red real que la de la ficha, en %. |
| `CeldaMedida` (datos) | Parámetros de red calculados con los picos asignados. |
| `ResumenFase` (datos) | Cómo le fue a una fase con todos los picos. |
| `Indexado` (datos) | Resultado de comparar los picos con las fases. |
| `_ventana(dos_theta)` | Diferencia admitida en d (%) respecto del corrimiento común. |
| `texto_corrimiento(c)` | P. ej. «0,55 %», o «a −0,25 %, c −1,00 %». |
| `texto_celda_medida(m)` | P. ej. «a = 3,114 ± 0,001 Å, c = 22,57 ± 0,02 Å». |
| `correr(f, c)` | Cuánto cambia la d de cada línea de la ficha (%) con ese corrimiento de los ejes. |
| `_diferencias(picos, f)` | % de d medido respecto de cada línea de la ficha; (picos, líneas). |
| `_mejor(opciones, valores)` | El de mayor puntaje; entre los que empatan, el que menos corre la red. |
| `corrimiento_comun(picos, f, tolerancia, usar)` | Corrimiento de la red (%) que hace coincidir más intensidad de la fase con los picos. |
| `celda_medida(picos, f, asignados)` | Parámetros de red que mejor reproducen las d de los picos asignados: [(pico, línea)]. |
| `_resumen(picos, f, c, asignados)` | Cuánto de la fase aparece, qué falta y qué celda dan los picos asignados. |
| `indexar(picos, fases, tolerancia)` | Propone fase y hkl para cada pico. |
| `Sugerencia` (datos) | Una fase posible y qué tan bien explica los picos. |
| `Sugerencias` (datos) | La lista de fases posibles y los picos que nadie explica. |
| `elementos_de(texto)` | 'Fe, Co O' -> {Fe, Co, O}. Vacío = sin filtro. |
| `_evaluar(picos, areas, libres, f, tolerancia, ronda)` | Puntaje de una fase con los picos que quedan libres en esta ronda. |
| `sugerir(picos, biblioteca, tolerancia, permitidos, por_ronda)` | Ordena las fases de la biblioteca por lo bien que explican los picos. |
| `Estilo` (datos) | Todo lo que se puede cambiar del aspecto del gráfico. |
| `texto_valido(texto)` | Falso si tiene una fórmula ($…$) que matplotlib no puede dibujar. |
| `Traza` (datos) | Un difractograma con su análisis, listo para dibujar. |
| `titulo_fase(f)` | Nombre y fórmula; si la ficha no trae nombre (o el nombre es la fórmula), solo uno. |
| `color_fase(colores, f)` | Color con que se dibuja una fase. |
| `curva_ajuste(m, picos, fondo)` | Lo que se ajustó: en la zona de cada grupo, fondo + corrección local + picos. |
| `_dibujar_traza(ax, t, colores, e, altura, elegido)` | Dibuja un difractograma con su fondo, ajuste, marcas y hkl. |
| `Fila` (datos) | Una franja del gráfico, de arriba abajo. |
| `filas_figura(trazas, e)` | Cada difractograma con sus fases justo debajo; entre uno y el siguiente, un espacio. |
| `tamano_figura(trazas, e)` | Ancho y alto en pulgadas. |
| `dibujar(fig, trazas, colores, e, elegido)` | Cada difractograma con las líneas de sus fases debajo; varios, uno abajo del otro. |
| `cuadro_comentario(e)` | El comentario, renglón por renglón (cada uno puede tener fórmulas entre $), en un recuadro blanco cuya esquina superior izquierda está en (comentario_x, comentario_y) del eje. |
| `acomodar(fig, e)` | Márgenes según el tamaño de la letra y de la figura. |
| `guardar_figura(ruta, trazas, colores, e, xlim, ylim, metadatos, con_pdf)` | Guarda el gráfico; con xlim/ylim, solo la zona que se está viendo. El `.png` lleva adentro `metadatos`; `con_pdf` agrega el `.pdf` vectorial. |
| `filas_picos(picos, fases, ind)` | Tabla de resultados, una fila por pico. |
| `guardar_csv(filas, ruta)` | Guarda una tabla en un .csv. |
| `exportar_xy(m, ruta)` | Guarda el difractograma como texto de dos columnas. |
| `filas_metadata(t, tolerancia, k)` | (dato, valor): medición, parámetros del análisis y resultado de cada fase. |
| `texto_figura(trazas, ks, tolerancia)` | Metadatos que lleva adentro cada `.png`. |
| `guardar_resultados(t, colores, e, tolerancia, k, carpeta)` | Crea `carpeta` (no tiene que existir) con la figura (`.png` y `.pdf`), los picos, la metadata y el .xy. |

### `cod.py`

Búsqueda de fases en COD (Crystallography Open Database, www.crystallography.net).

| Función | Qué hace |
|---|---|
| `Entrada` (datos) | Una ficha de COD, sin las posiciones atómicas. |
| `SinConexion` (clase) | No se pudo llegar al servidor de COD. |
| `Servidor` (clase) | Pedidos a COD de a uno, con pausa y reintentos. Usa el proxy de Windows, si hay. |
| `combinaciones(elementos)` | Fe, Co, O -> Fe; Co; O; Co-Fe; … ; Co-Fe-O. |
| `_num(v)` | Número de un texto de COD, o None. |
| `_entrada(d)` | None si no sirve para calcular el difractograma. |
| `_consultar(nombre, consulta, servidor, contar, limite)` | Las fichas que devuelve COD, o la copia local si tiene menos de DIAS_CACHE días. |
| `listar(elementos, servidor)` | Fichas que tienen exactamente esos elementos. |
| `listar_con_otros(elementos, otros, servidor)` | Fichas que tienen todos esos elementos y hasta `otros` más. Una sola consulta. |
| `listar_por(texto, celda, margen, servidor)` | Fichas con ese texto (nombre, mineral o título) y con esos lados de celda ± margen %. |
| `elementos_de(e)` | Los elementos de la fórmula de la ficha. |
| `con_elementos(entradas, elementos)` | Solo las que no tienen otros elementos. Sin elementos, todas. |
| `con_otros(entradas, elementos, otros)` | Solo las que tienen todos esos elementos y hasta `otros` más. Sin elementos, todas. |
| `nombre_archivo(e)` | Código de COD y fórmula, sin los símbolos que Windows no acepta en un nombre. |
| `bajar(e, servidor)` | La ficha .cif, de la copia local o de COD. |
| `lineas_de_celda(e, dmin)` | (d, parte que depende de c) posibles: solo la celda y el centrado, no otras extinciones. |
| `puntaje_celda(e, picos, tolerancia)` | Cuánto mejor que por azar caen las líneas de la celda en los picos. |
| `_clase(e)` | Igual para fichas casi iguales: misma composición, grupo y volumen (1,5 %). |
| `preseleccionar(entradas, picos, tolerancia, solo_ambiente, todas)` | Una ficha por clase, de la que mejor cae en los picos a la que peor. |
| `hay_buenas(r, fases)` | True si alguna de esas fases está entre las sugeridas como buena o parcial. |

### `cristal.py`

Lectura de fases cristalinas (.cif) y cálculo de sus reflexiones. Funciones puras.

| Función | Qué hace |
|---|---|
| `Fase` (datos) | Lo que se usa de una ficha .cif. |
| `_tokens(texto)` | Tokens de un .cif: respeta comillas y bloques de texto entre ';'. |
| `_leer_campos(texto)` | Separa los campos sueltos y los bloques loop_ de un .cif. |
| `_numero(s)` | '8.35(2)' -> 8.35; '?' o '.' -> None. |
| `_operacion(texto)` | 'x+1/4,-z,y+1/4' -> (R, t) con x' = R·x + t. |
| `matriz_celda(a, b, c, al, be, ga)` | Vectores de la celda (filas) en cartesianas: a sobre x, b en el plano xy. |
| `_elemento(s)` | 'Fe1', 'Fe3+', 'O2-' -> 'Fe', 'Fe', 'O'. |
| `_sin_repetidos(pos, tol)` | Saca los átomos que la simetría pone dos veces en el mismo lugar. |
| `_formula(texto)` | Cantidad de átomos de cada elemento, de un texto como «Co Fe2 O4». |
| `texto_formula(cuentas)` | {'Co': 8, 'Fe': 16, 'O': 32} -> 'Co Fe2 O4' (dividido por el menor). |
| `_controlar_formula(declarada, cuentas)` | Aviso si la fórmula que generan los átomos no coincide con la declarada. |
| `leer_cif(ruta)` | Lee la ficha y genera todos los átomos de la celda con sus operaciones de simetría. |
| `texto_celda(fase)` | Lados y ángulos de la celda, para mostrar. |
| `Reflexiones` (datos) | Planos (hkl) de una fase, con su distancia y su intensidad. |
| `_hkl_txt(h)` | Escribe un hkl para mostrar, también si es una fracción de 1/3. |
| `reflexiones(fase, gmax, prohibidas, fracciones)` | Todas las reflexiones con 1/d ≤ gmax (Å⁻¹). |

### `metodologia.py`

Qué se hizo y cómo: explicación y gráfico de cada cálculo, con los valores de este análisis.

| Función | Qué hace |
|---|---|
| `_g(v)` | Número corto, con coma decimal. |
| `_potencia(v)` | Número grande como 5,3 · 10⁶. |
| `_ejes(fig, alturas)` | Prepara la figura con los paneles pedidos, uno debajo del otro. |
| `dibujar_fondo(fig, m)` | Las primeras vueltas del fondo, la final, y cuánto pesó cada punto. |
| `dibujar_deteccion(fig, m, k)` | Datos suavizados y señal/ruido, con los máximos aceptados y los descartados por poco. |
| `_grupo(picos, i)` | Los picos que se ajustaron junto con el pico i (él incluido). |
| `_resto(m, picos, i, fondo)` | (zona del ajuste, curva ajustada, resto en veces el ruido, χ² reducido) del pico i. |
| `_dentro(m, picos, i, fondo)` | Porcentaje de puntos de la zona cuyo resto está entre −2 y +2 veces el ruido. |
| `dibujar_pico(fig, m, picos, i, fondo)` | El pico separado en fondo, Kα1 y Kα2, y abajo lo que falta explicar. |
| `dibujar_lineas(fig, f, color)` | Las líneas calculadas de la ficha: posición e intensidad. |
| `dibujar_diferencias(fig, t, colores, tolerancia)` | Diferencia en d de cada pico con su plano, y la que se espera según el corrimiento. |
| `_lectura(m)` | Qué se leyó del archivo. |
| `_fondo(m)` | Cómo se calculó el fondo. |
| `_deteccion(m, picos, k)` | Cómo se detectaron los picos. |
| `_ajuste(m, picos)` | Cómo se ajusta la forma de los picos. |
| `_pico(t, i, fondo, tolerancia)` | Resultado de un pico: posición, forma y plano. |
| `_lineas_fase(f)` | Cómo se calcularon las líneas de una ficha. |
| `_comparacion(t, tolerancia)` | Cómo se compararon las fases con los picos. |
| `_celda(t, j)` | Cómo se calculó la celda medida de una fase. |
| `pasos_xrd(t, colores, k, tolerancia)` | Los pasos de este análisis, en orden: lectura, fondo, detección, cada pico y cada fase. |
| `pasos_busqueda(en_cod, tolerancia)` | Cómo se buscan fases: en COD (con lista y preselección) o en la base local. |

### `pantalla_como.py`

Pantalla «¿Cómo se hizo?»: a la izquierda, qué se hizo; a la derecha, cómo.

| Función | Qué hace |
|---|---|
| `documento(titulo, pasos)` | Texto completo: título y pasos numerados (sin los gráficos). |
| `guardar(texto, ruta)` | Escribe el texto en la ruta. |
| `_es_del_programa(objeto)` | True si es una función escrita en esta carpeta (no de una librería). |
| `nombre_de(funcion)` | Nombre de la función y archivo donde está. |
| `resumen(funcion)` | Primera oración de su descripción. |
| `marcas_del_codigo(funcion)` | (código, marcas). Cada marca es (fila, columna, fila final, columna final, qué). |
| `PantallaComo` (clase) | La pantalla: lista de pasos, gráfico, explicación y código. |

### `guardado.py`

Dónde guardar un análisis (una carpeta por análisis, sin pisar nunca la anterior) y escritura del archivo de análisis, que se puede volver a abrir.

| Función | Qué hace |
|---|---|
| `con_extension(base, ext)` | Agrega la extensión sin tocar los puntos del nombre (Fe0.5 -> Fe0.5.png). |
| `base_libre(base, extensiones)` | La misma ruta, o con _1, _2, _3… si ya existe con alguna de las extensiones. |
| `pedir_carpeta(padre, origen, sufijo)` | Pregunta nombre y lugar de la carpeta del análisis. No la crea. |
| `pedir_archivo(padre, origen, nombre, ext, titulo)` | Pregunta dónde guardar un archivo suelto; sugiere un nombre libre. |
| `escribir_analisis(ruta, programa, datos, archivos)` | Guarda el análisis. Escribe aparte y reemplaza al final: si falla, no arruina el anterior. |
| `leer_analisis(ruta, programa)` | (datos, archivos incluidos) de un análisis guardado. |
| `carpeta_fases()` | La carpeta de fichas .cif anotada en carpetas.ini, o None si no hay o ya no existe. |
| `anotar_carpeta_fases(carpeta)` | Guarda en carpetas.ini la carpeta de fichas de esta computadora. |
| `pedir_carpeta_fases(padre)` | La carpeta de fichas; si no está anotada, la pregunta y la anota. None si se cancela. |
| `leer_desde(contenido, nombre, lector)` | Aplica `lector(ruta)` a un archivo incluido en el análisis. |

### `ventana_fases.py`

Ventanas para elegir fases: las de la base local y las de COD, ordenadas según los picos.

| Función | Qué hace |
|---|---|
| `VentanaSugerencias` (clase) | Lista de fases ordenadas por lo bien que explican los picos, con vista previa. |
| `VentanaLocal` (clase) | Sugerencias con los .cif de la base local. |
| `VentanaCOD` (clase) | Busca en COD por elementos, nombre o celda. Los pedidos van en otro hilo, para no trabar la ventana. |
| `buscar(m, picos, elementos, tolerancia, n, solo_ambiente, por_ronda, avisar, frenar, nombre, celda, margen, con_otros, otros)` | Búsqueda completa (en otro hilo). Informa con `avisar((tipo, …))`; no toca la ventana. |

### `xrd_gui.py`

Ventana del analizador XRD: datos de la medición a la izquierda, análisis a la derecha.

| Función | Qué hace |
|---|---|
| `Hoja` (datos) | Un difractograma abierto con su análisis. |
| `color_libre(hojas)` | El primer color que no usa otro difractograma. |
| `reemplazar(tupla, i, valor)` | Copia de la lista con un elemento cambiado. |
| `mover(tupla, i, paso)` | Intercambia con el vecino; si no hay vecino, devuelve la misma tupla. |
| `con_medicion(h, m)` | Cambia la medición (longitud de onda, fondo) y recalcula picos y fases. |
| `traza(h, tolerancia)` | El difractograma comparado con sus fases, listo para dibujar. |
| `con_fase_coloreada(colores, ruta)` | Le da a la fase un color que no esté usado. |
| `limites_zoom(lim, centro, factor)` | Límites de un eje después de acercar o alejar alrededor de un punto. |
| `_incluir(rutas, carpeta)` | Nombre de cada archivo adentro del análisis: ruta original -> carpeta/número/nombre. |
| `empaquetar(hojas, colores, fuentes)` | (datos, archivos) para guardado.escribir_analisis. |
| `desempaquetar(datos, archivos)` | (hojas, colores, fuentes) de un análisis guardado. Los picos no se vuelven a ajustar. |
| `Ayuda` (clase) | Texto que aparece al dejar el mouse sobre un control. |
| `App` (clase) | La ventana principal. |
| `VentanaAspecto` (clase) | Edita el aspecto del gráfico; los cambios se ven al instante. |
| `VentanaCriterios` (clase) | Cuándo se acepta el ajuste de un pico, con la justificación de cada valor. |
