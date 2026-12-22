# Medidor de redes HRTEM: cómo se calcula cada cosa

Para usar el programa, ver [README.md](README.md). Acá está el cálculo de cada paso y, al final, qué hace
cada función. Con los números de una imagen concreta, lo mismo está en el botón **¿Cómo se hizo?** y en los
archivos `_metodologia.txt` que se guardan con los resultados.

| Paso | Función | Parámetro |
|---|---|---|
| [FFT de la ROI](#1-fft-de-la-roi) | `calcular_fft` | ventana de Hann |
| [Detección de spots](#2-detección-de-spots) | `analizar_senal`, `detectar_picos` | umbral = 5 × ruido |
| [Distancia y ángulo](#3-distancia-y-ángulo) | `medir` | — |
| [Planos de la ficha](#4-planos-de-una-ficha-cif) | `leer_cif`, `reflexiones` | — |
| [Eje de zona](#5-eje-de-zona-y-planos-de-cada-línea) | `buscar_zonas` | calibración 2 %, ángulo 3° |
| [Parámetro de red](#6-parámetro-de-red) | `parametros_de_red` | — |

## Símbolos

| Símbolo | Qué es |
|---|---|
| ROI | zona de la imagen que se analiza |
| d | distancia entre planos |
| D, r | distancia entre dos spots opuestos, y de un spot al centro: r = D / 2 |
| σ (sigma) | ruido de la FFT: cuánto sube y baja por azar donde no hay spots |
| Δr, Δd | margen al ubicar el spot, y el que resulta en d |
| hkl | nombre de un plano |
| [uvw] | eje de zona: la dirección del cristal en la que se mira |
| a, b, c | lados de la celda; a*, b*, c*: ejes de la red recíproca |
| F | factor de estructura: cuánto difracta un plano |

## 1. FFT de la ROI

Planos separados una distancia d son un patrón que se repite. La transformada de Fourier (FFT) convierte cada patrón
en un par de spots, a 1/d del centro y en la dirección perpendicular a los planos.

1. A la ROI se le resta su valor medio; si no, el centro taparía todo.
2. **Ventana de Hann**: se atenúa hacia los bordes. Sin eso, el corte brusco dibuja una cruz en la FFT. En la ROI libre,
   lo de afuera vale cero y el borde baja de a poco.
3. FFT en dos dimensiones. Se muestra `log(1 + |F|)`, para ver también los spots débiles.
4. Cada píxel de la FFT vale `1 / (N · tamaño de píxel)`, con N el lado de la ROI en píxeles. Cuanto más grande la
   ROI, más fino ese paso.

La escala (nm por píxel) se lee del `.dm3`/`.dm4` o del TIFF. Un error en la escala pasa igual, en %, a todas las d.

## 2. Detección de spots

1. La FFT se suaviza apenas y se le resta una copia muy suavizada: así se elimina el halo del centro. El resultado es `s`.
2. **Ruido**: `σ = 1,4826 · mediana(|s − mediana(s)|)`. Es la desviación estándar, calculada con medianas para que los
   spots no la agranden; 1,4826 es el factor que las hace equivalentes.
3. Se buscan máximos, sin contar el centro ni el borde.
4. `señal = altura del máximo / σ`: cuántas veces sobresale del ruido. «Detectar picos» pide que supere el umbral de la
   ventana (5 de entrada); un clic, 3,5.
5. **Mancha** (la zona pintada): lo que está por encima de la mitad de la altura. Si es más de 3 veces más larga que
   ancha se descarta: no es un spot.
6. **Posición**: se ajusta una parábola al máximo y sus vecinos. Da más precisión que un píxel y no depende de la
   forma de la mancha.

La FFT de una imagen es simétrica: cada spot tiene su opuesto exacto. Se informa un resultado por par.

## 3. Distancia y ángulo

    D = √(Δx² + Δy²)        r = D / 2        d = 1 / r        ángulo = arctan(Δy / Δx)

Δx y Δy: lo que separa a los dos spots, en horizontal y en vertical.

- Se mide de un spot a su opuesto porque así no importa dónde está exactamente el centro.
- El ángulo va de 0 a 180°, desde la horizontal y en sentido antihorario. Es la dirección perpendicular a los planos.
- Margen: `Δd/d = Δr/r`. Δr es el radio de la mancha (margen amplio: el centro se ubica mejor) o, en una línea a
  mano, un paso de la FFT. Falta sumarle el error de escala del microscopio.

## 4. Planos de una ficha (.cif)

    g = h·a* + k·b* + l·c*        d = 1 / |g|        F = Σ f · exp[2πi (h·x + k·y + l·z)]

- `g` apunta perpendicular al plano: ahí aparece su spot. En una cúbica, `d = a / √(h² + k² + l²)`.
- `F` suma todos los átomos de la celda. `x`, `y`, `z`: su posición. `f`: cuánto dispersa cada uno; se aproxima por su
  número atómico × ocupación. Sirve para saber qué planos se anulan, no para comparar intensidades.
- **Prohibido**: |F|² menor que una milésima del máximo. Puede aparecer igual, por doble difracción.
- **Fracciones 1/3 y 2/3**: no existen en un cristal perfecto e infinito. Aparecen en placas delgadas o con defectos de
  apilamiento.

## 5. Eje de zona y planos de cada línea

Todos los spots de una FFT vienen de planos que contienen la dirección en la que se mira, [uvw].

1. Para cada línea se buscan los hkl cuya d coincide: `|d medida − d teórica| / d teórica ≤ Δr/r + calibración`.
2. Se toman dos líneas no paralelas y los pares de planos que forman el mismo ángulo φ que ellas:
   `cos φ = g₁ · g₂ / (|g₁| |g₂|)`.
3. Cada par propone un eje: `[uvw] = (h₁k₁l₁) × (h₂k₂l₂)`.
4. Con ese eje se prueban las demás líneas. Un plano se acepta si `h·u + k·v + l·w = 0` y coinciden d y ángulo.
5. Primero va el eje que explica más líneas; si empatan, cuentan el error y qué tan simple es.

Que una ficha indexe la FFT no prueba que sea esa fase: otra con la misma estructura y una celda parecida da los mismos
planos.

## 6. Parámetro de red

Cada d medida, con su hkl, dice cuánto mide la celda. De la ficha se usan solo los hkl y la simetría.

- **Cúbica**: `a = d · √N`, con `N = h² + k² + l²`. Se combinan por cuadrados mínimos: `a = √( Σ N·a² / Σ N )`.
- **Cualquier otra**:
  `1/d² = h²a*² + k²b*² + l²c*² + 2kl·b*c*·cos α* + 2hl·a*c*·cos β* + 2hk·a*b*·cos γ*`. La simetría dice cuáles de
  esos valores son independientes; se ajustan por cuadrados mínimos y de ahí salen a, b, c y los ángulos.
- Los spots lejanos pesan más: el mismo error es una fracción menor de su distancia.
- Si la vista no alcanza para algún parámetro, se dice. Por ejemplo, mirando por [001] no se puede medir c.
- El **±** mide cuánto discrepan los spots entre sí. **No incluye el error de escala del microscopio** (1–2 % es
  habitual), que corre todos los valores juntos.

Prueba: con FFT simuladas de fichas cúbicas y hexagonales recupera la celda de partida, y el error informado (0,031 Å)
coincide con el desvío real (0,033 Å).

---

## Qué hace cada función

Entre paréntesis, los datos que recibe. Las que empiezan con `_` son pasos internos de otra. «Datos» es un
conjunto de valores con nombre, no un cálculo. El código de las que calculan también se puede ver
desde el programa, en **¿Cómo se hizo?**.

### `fft_core.py`

Funciones de cálculo para medir distancias sobre la FFT de una imagen.

| Función | Qué hace |
|---|---|
| `Imagen` (datos) | Imagen cargada: datos 2D y tamaño de píxel. |
| `Roi` (datos) | Zona rectangular, en índices de píxel [fila0:fila1, col0:col1]. |
| `Fft` (datos) | FFT centrada de una zona, lista para mostrar. |
| `Mancha` (clase) | Región segmentada de un pico de la FFT (uno de los dos spots del par). |
| `Linea` (datos) | Diámetro trazado sobre la FFT, en unidades de frecuencia. |
| `unidad_reciproca(unidad)` | Texto de la unidad recíproca para mostrar (nm -> nm⁻¹). |
| `_leer_dm(ruta)` | Lee un .dm3/.dm4 y su tamaño de píxel (pasado a nm si se puede). |
| `_leer_raster(ruta)` | Lee un .tif/.png/... en escala de grises, con su calibración si la trae. |
| `_a_nm(valor, unidad)` | Pasa una longitud a nm; None si la unidad no se reconoce. |
| `calibracion_tiff(ruta)` | Tamaño de píxel en nm leído del TIFF, o None si no lo trae. |
| `con_calibracion(img, pixel, unidad)` | Copia de la imagen con un tamaño de píxel nuevo (pasado a nm). |
| `a_2d(datos)` | Devuelve un array 2D: si es una pila, toma el primer cuadro. |
| `cargar_imagen(ruta)` | Carga una imagen de microscopía con su calibración, si la tiene. |
| `limites_contraste(datos, percentiles)` | Valores (vmin, vmax) para mostrar una imagen con buen contraste. |
| `roi_desde_esquinas(x0, y0, x1, y1, forma)` | Convierte dos esquinas (x=columna, y=fila) en una Roi recortada a la imagen. |
| `roi_desde_poligono(vertices, forma)` | ROI libre a partir del contorno dibujado (x = columna, y = fila). |
| `mascara_roi(roi)` | Píxeles del rectángulo de la ROI que caen dentro del contorno (None si es rectangular). |
| `roi_completa(forma)` | Roi que abarca toda la imagen. |
| `recortar(datos, roi)` | Devuelve la zona de la imagen indicada por la Roi. |
| `roi_valida(roi, minimo)` | True si la zona tiene al menos `minimo` píxeles por lado (y de área, si es libre). |
| `ventana_hann(forma)` | Ventana de Hann 2D: atenúa los bordes y evita la cruz en la FFT. |
| `borde_suave(mascara)` | Peso 1 adentro del contorno que baja a 0 en el borde (coseno), y 0 afuera. |
| `calcular_fft(zona, pixel, unidad, hann, mascara)` | FFT 2D centrada de una zona, con su escala en frecuencia. |
| `Senal` (datos) | FFT preparada para buscar picos (se calcula una vez por FFT). |
| `analizar_senal(fft)` | Resta a la FFT un fondo muy suavizado (el halo del centro) y estima el ruido. |
| `_maximo_subpixel(s, f, c)` | Posición del máximo con decimales: parábola por el píxel y sus vecinos en cada eje. |
| `_segmentar(sen, f, c)` | Región del pico con máximo en (fila f, columna c) y su posición. |
| `detectar_picos(fft, max_picos, umbral, senal)` | Busca los spots de toda la FFT y segmenta cada uno. |
| `pico_en_punto(fft, x, y, radio, senal)` | El pico más intenso a menos de `radio` píxeles de la FFT del punto (x, y). |
| `mismo_pico(linea, x, y, tolerancia)` | True si (x, y) es uno de los dos spots de la línea (o muy cerca). |
| `lineas_de_picos(picos, primer_color, ancho, paleta)` | Un diámetro por pico: del spot opuesto (-x, -y) al spot (x, y). |
| `diametro(linea)` | Largo de la línea (el diámetro) en unidades de frecuencia. |
| `angulo(linea)` | Ángulo del diámetro en grados, de 0 a 180. |
| `medir(linea)` | Diámetro, radio (= diámetro / 2), d (= 1 / radio) y ángulo. |
| `distancia_a_segmento(p, a, b)` | Distancia del punto p al segmento ab (en las unidades de los puntos). |
| `linea_mas_cercana(p, segmentos, tolerancia)` | Índice del segmento más cercano a p, o -1 si ninguno está a menos de `tolerancia`. |
| `color_de(indice, paleta)` | Color de la línea número `indice` (desde 0) según la paleta elegida. |
| `recolorear(lineas, paleta)` | Las mismas líneas con los colores de otra paleta, en orden. |
| `cambiar_linea(lineas, indice)` | Copia de las líneas con la número `indice` modificada (color, ancho...). |
| `texto_medidas(m, unidad)` | Texto corto con radio, d y ángulo de una línea (sin número: la identifica el color). |
| `tabla_resultados(lineas, unidad)` | Una fila por línea con número, color, extremos y medidas. |
| `_contorno(ancho)` | Borde negro para que un texto o una línea blanca se vean sobre la imagen. |
| `dibujar_lineas(ax, lineas, unidad, resaltada, tam_texto, opacidad)` | Dibuja las líneas y, arriba a la derecha, sus medidas en el mismo color. |
| `dibujar_mancha(ax, mancha, color, opacidad)` | Pinta la región de un pico con el color de su etiqueta, sin borde. |
| `preparar_panel_picos(ax, fft)` | Panel donde aparecen los picos elegidos: fondo negro del tamaño de la FFT y el centro marcado. |
| `largo_redondo(objetivo)` | Mayor valor 1, 2 o 5 x 10^n que no supera `objetivo`. |
| `dibujar_barra_reciproca(ax, unidad, tam)` | Barra de escala en nm⁻¹ abajo a la izquierda, según el zoom actual. |
| `dibujar_barra_escala(ax, img, tam)` | Barra de escala (nm o µm) abajo a la izquierda de la imagen original. |
| `dibujar_roi(ax, roi)` | Contorno amarillo que marca la ROI sobre la imagen original. |
| `guardar_csv(filas, destino)` | Guarda la tabla de resultados en CSV (separador coma, UTF-8). |
| `figura_resultados(img, roi, fft, lineas, limites_fft, tam_resultados, tam_escala, opacidad)` | Figura de tres paneles: imagen original (ROI marcada), FFT limpia y picos/mediciones (sobre fondo negro, con el mismo zoom que la FFT). |
| `guardar_resultados(img, roi, fft, lineas, carpeta, limites_fft, tam_resultados, tam_escala, opacidad, hann)` | Crea `carpeta` (no tiene que existir) y guarda ahí la tabla CSV y la figura (`.png` y `.pdf`). |
| `guardar_figura(fig, ruta, ppp, metadatos)` | Guarda la figura en `.png`, con sus metadatos adentro, y en `.pdf`. |
| `texto_metadatos(figura, bloques)` | Metadatos de una figura, como texto. |
| `bloques_medicion(img, roi, lineas, hann)` | La imagen, la ROI y lo medido en cada línea, para los metadatos. |

### `fft_indexado.py`

Indexado de la FFT con una fase cristalina (.cif). Funciones puras, sin interfaz.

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
| `Medida` (datos) | Una línea de la FFT: distancia al centro, ángulo y margen. |
| `paso_fft(fft)` | Cuánto vale un píxel de la FFT, en horizontal (1/nm). |
| `medidas_de_lineas(lineas, paso)` | Pasa las líneas de la FFT a distancia, ángulo y margen de error. |
| `tolerancia_relativa(m, calibracion_pct)` | Δd/d = Δr/r + error de calibración. |
| `candidatos(refl, m, calibracion_pct)` | Planos de la ficha cuya d coincide con la medida, dentro de la tolerancia. |
| `Asignacion` (datos) | El plano que le tocó a una línea, y cuánto difiere de lo medido. |
| `Solucion` (datos) | Un eje de zona posible, con el plano de cada línea. |
| `dif_angular(a, b)` | Diferencia entre direcciones (sin sentido), en [0, 90]. |
| `_reducir(v)` | Divide los índices por su divisor común: (2 2 0) pasa a (1 1 0). |
| `canonica(fase, uvw)` | Representante común de las direcciones equivalentes por simetría (y ±). |
| `angulo_en_pantalla(g, sol_e1, sol_e2, theta1)` | Ángulo con que se vería cada plano en la FFT, con la orientación de la solución. |
| `_evaluar(refl, medidas, cands, tol_d, uvw, e1, e2, theta1, tol_ang)` | Prueba un eje de zona: qué líneas explica y con cuánto error. |
| `buscar_zonas(fase, refl, medidas, calibracion_pct, tol_ang, max_indice, max_pares)` | Ejes de zona compatibles con las mediciones, del mejor al peor. |
| `_presentable(fase, refl, indice, sol)` | La misma solución escrita con el eje de zona más simple ([1 1 1] y no [-1 1 1]). |
| `texto_uvw(uvw)` | Eje de zona como «[1 1 0]». |
| `Parametro` (datos) | Un parámetro de red calculado, con su error. |
| `_celda_de(Gr)` | a, b, c (Å), α, β, γ (°) a partir del tensor métrico recíproco. |
| `parametros_de_red(fase, refl, medidas, sol)` | (parámetros, cantidad de spots) que mejor reproducen los d medidos con sus hkl. |
| `texto_parametros(parametros)` | P. ej. «Parámetro de red calculado: a = 8,43 ± 0,02 Å». |
| `filas_indexado(fase, medidas, sol)` | Tabla de resultados del indexado, una fila por línea. |
| `_coma(x, dec)` | Número con coma decimal. |
| `_en_pantalla(v, sol)` | Coordenadas (x, y) en pantalla (y hacia arriba) de vectores cartesianos. |
| `_mezclar(color, con, f)` | Mezcla dos colores. |
| `_atomos_de_la_rebanada(fase, sol, radio)` | Átomos de una rebanada de un período de espesor a lo largo del eje de zona, dentro de un círculo de `radio` (Å) en la proyección. |
| `_enlaces(pos, elem)` | Catión–anión a menos de 1,15 veces la distancia mínima de ese par de elementos. |
| `dibujar_proyeccion(ax, fase, refl, sol, medidas, radio_red)` | Bloque de celdas visto según el eje de zona (bolas y palitos, como VESTA), con los planos medidos de canto en sus colores. |
| `etiqueta_en_solucion(refl, sol, i, indice)` | Rótulo de la reflexión i escrito como en la tabla (misma forma del eje de zona). |
| `_rotular_lineas(ax, refl, sol, zona, rmax, asignadas)` | Un rótulo por cada línea de spots que pasa por el centro, en su extremo. |
| `dibujar_patron(ax, refl, medidas, sol)` | Patrón simulado de la zona (○) sobre los picos medidos (●), en nm⁻¹. |
| `recortar_blanco(ruta, margen)` | Imagen (p. ej. exportada de VESTA) sin el borde blanco. |
| `dibujar_imagen_estructura(ax, fase, sol, ruta)` | Pone en la figura la imagen de la celda hecha con VESTA, con los colores de cada elemento. |
| `figura_indexado(fase, refl, medidas, sol, imagen, nota, estructura, radio_red)` | Figura final: FFT indexada, tabla, parámetro de red y, si se pide, la celda. |
| `bloques_indexado(fase, refl, medidas, sol, imagen, opciones)` | La ficha, los criterios y el plano de cada línea, para los metadatos. |
| `guardar_indexado(fase, refl, medidas, sol, ruta_imagen, nota, estructura, radio_red, carpeta, metodologia, opciones)` | Guarda <imagen>_indexado (.png, .pdf, .csv y …_metodologia.txt) en `carpeta`, la del análisis. |

### `metodologia.py`

Qué se hizo y cómo: los textos que explican cada cálculo, con los valores de este análisis.

| Función | Qué hace |
|---|---|
| `_n(x, cifras)` | Número con coma decimal y `cifras` significativas. |
| `_fft(estado)` | Cómo se calculó la FFT. |
| `_deteccion(estado, senal, umbral, minimo_clic)` | Cómo se encontraron los spots. |
| `_linea(estado, i)` | Cómo se midió una línea. |
| `pasos_mediciones(estado, senal, umbral, minimo_clic)` | Los pasos de las mediciones, en orden. Vacío si no hay imagen. |
| `_N(refl, a)` | h² + k² + l² del plano asignado (también para las fracciones). |
| `_ficha(fase, refl, prohibidas, fracciones)` | Cómo se calcularon los planos de la ficha. |
| `_busqueda(medidas, soluciones, sol, cal, ang)` | Cómo se buscó el eje de zona. |
| `_asignacion(fase, refl, m, a, sol, cubica, cal, ang)` | Por qué esta línea recibió ese plano, o ninguno. |
| `_parametro(refl, medidas, sol, parametros)` | Cómo se calculó el parámetro de red. |
| `pasos_indexado(fase, refl, medidas, soluciones, sol, cal, ang, prohibidas, fracciones)` | Los pasos del indexado, en orden. |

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

### `fft_analisis.py`

Archivo de análisis (.anahrtem): pasa el estado de la ventana a datos simples y de vuelta.

| Función | Qué hace |
|---|---|
| `huella(ruta)` | Tamaño y código SHA-1 de un archivo, para reconocerlo aunque se mueva. |
| `es_la_imagen(ruta, imagen)` | True si el archivo existe y es el mismo que se analizó. |
| `buscar_imagen(imagen, ruta_analisis)` | La imagen original: donde estaba, junto al análisis o una carpeta más arriba. |
| `_de_linea(ln)` | Pasa una línea medida a datos simples, para guardarla. |
| `_a_linea(d)` | Inversa de _de_linea. |
| `empaquetar(estado)` | Todo el análisis en datos simples, para guardarlo en un archivo. |
| `desempaquetar(datos, ruta_imagen)` | El estado de la ventana, con la FFT recalculada. |
| `mismas_lineas(a, b)` | Compara solo la posición: el color y el espesor no cambian el indexado. |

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

### `ventana_indexado.py`

Ventana "Indexar con fase…": elige un .cif, busca el eje de zona y muestra la figura.

| Función | Qué hace |
|---|---|
| `VentanaIndexado` (clase) | Ventana para indexar la FFT con una ficha .cif. |
| `_texto_sobre(color)` | Negro o blanco, lo que se lea mejor sobre `color`. |

### `fft_gui.py`

Interfaz gráfica para medir distancias sobre la FFT de una ROI de la imagen.

| Función | Qué hace |
|---|---|
| `estado_inicial()` | Estado vacío de la aplicación. |
| `con(estado)` | Copia del estado con algunos campos cambiados. |
| `agregar_linea(lineas, linea)` | Copia del estado con una línea más. |
| `quitar_linea(lineas, indice)` | Copia del estado sin esa línea. |
| `estado_con_roi(estado, roi)` | Nuevo estado con otra ROI: recalcula la FFT y borra las líneas. |
| `limites_zoom(lim, centro, factor)` | Nuevos límites de un eje al hacer zoom `factor` alrededor de `centro`. |
| `App` (clase) | Ventana principal. Guarda el estado y redibuja cuando cambia. |
| `_Dialogo` (clase) | Ventana modal chica con un valor numérico y una unidad. |
| `DialogoEscala` (clase) | Pide el tamaño de píxel, u ofrece calibrar con la barra de escala. |
| `DialogoLargo` (clase) | Pide cuánto mide la barra de escala que se trazó. resultado: (valor, unidad) o None. |
| `_texto_sobre(color)` | Negro o blanco, lo que se lea mejor sobre `color` (#rrggbb). |
