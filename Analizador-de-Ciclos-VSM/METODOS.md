# Analizador de ciclos VSM: cómo se calcula cada cosa

Para usar el programa, ver [README.md](README.md). Acá está el cálculo de cada paso y, al final, qué hace
cada función. Con los números de una muestra concreta, lo mismo está en **¿Cómo se hizo?** y en el
`metodologia.txt` que se exporta.

| Paso | Método | Función | Parámetro |
|---|---|---|---|
| [Lectura](#1-lectura) | texto del `.dat` (o `.txt`) | `leer_dat`, `tramos` | — |
| [Normalización](#2-normalización-y-correcciones) | m/masa o m/V; deriva en el tiempo; recta de alto campo | `preparar` | H de corte = 5000 Oe; deriva: apagada |
| [Pastilla](#3-pastilla-campo-interno-b-hc-y-bhmáx) | factor desmagnetizante del cilindro | `factor_desmagnetizante` | — |
| [Mr y Hci](#4-mr-y-hci) | recta local en cada intersección | `interseccion` | 6 puntos |
| [M(Hmáx)](#5-ma-campo-máximo) | punto de campo máximo | `m_hmax` | — |
| [Irreversibilidad](#6-campo-de-irreversibilidad) | diferencia entre ramas | `irreversibilidad` | 0,5 % de M(Hmáx) y 200 Oe; 1 % del máximo de \|dM/dH\| |
| [S\*](#7-s) | pendiente de la recta local | `parametros` | 6 puntos |
| [dH3 y SFD3](#8-dh3-y-sfd3) | recta local en ±Mr/2 | `parametros` | 6 puntos |
| [dM/dH](#9-dmdh) | diferencias centradas + Savitzky–Golay | `derivada` | 11 puntos, grado 2; 95 % de Hmáx; prominencia 20 % |
| [Área](#10-área-del-ciclo) | polígono y trapecio | `areas` | — |
| [χᵢ](#11-susceptibilidad-inicial) | recta por los primeros puntos | `susceptibilidad_inicial` | 10 puntos |
| [Ley de aproximación](#12-ley-de-aproximación-a-la-saturación) | cuadrados mínimos no lineales | `ley_aproximacion` | H ≥ 5000 Oe |

## Símbolos

| Símbolo | Qué es | Unidad |
|---|---|---|
| H | campo. En la pastilla corregida, campo interno | Oe |
| m | momento magnético medido | emu |
| M | magnetización: m por gramo (polvo) o por cm³ (pastilla) | emu/g o emu/cm³ |
| B | inducción, B = H + 4πM (solo con M en emu/cm³) | G |
| Hmáx | campo más alto medido | Oe |
| M(Hmáx) | M en el campo más alto: lo que hoy se usa como Ms | M |
| Mr | remanencia: M en H = 0 | M |
| Hci | coercitividad intrínseca: H donde M = 0 | Oe |
| Hc | coercitividad: H donde B = 0 | Oe |
| N | factor desmagnetizante (0 a 1) | — |
| d, t | diámetro y espesor de la pastilla | mm |
| V | volumen de la pastilla | cm³ |
| χ | susceptibilidad: pendiente dM/dH | M/Oe |
| rama descendente | de +Hmáx a −Hmáx | |
| rama ascendente | de −Hmáx a +Hmáx | |
| tramo inicial | de H ≈ 0 a +Hmáx, antes del ciclo | |

## 1. Lectura

El `.dat` es texto con secciones que empiezan con una línea de asteriscos: **Units**, **Setup**,
**Experiment Data** y **Results**. En Units, Setup y Results cada línea es «Clave valor». En Experiment
Data hay bloques «Nombre Data» con tantos números como `DataPoints`: se usan `Field Data` (H) y
`MomentX Data` (m). Los vértices del ciclo salen de `VertexPts` (0, 400, 1200, 2000): tramo inicial,
rama descendente y rama ascendente. En el `.txt` (solo dos columnas) se buscan el máximo y el mínimo de H.

La masa no está en el archivo (`Mass` vacío): la ingresa el usuario.

## 2. Normalización y correcciones

1. Polvo: M = m / masa. Pastilla: M = m / V, con V = π (d/2)² t. Sin masa ni medidas: M = m (emu).
2. Si se pide, **deriva en el tiempo**: δ = M al final del ciclo − M al principio (los dos en +Hmáx,
   promedio de 5 puntos en cada punta). Con el orden de los puntos como medida del tiempo (barrido a
   velocidad constante) se resta una recta: M_k → M_k − δ·(k − a)/(c − a), con a = primer punto de la
   rama descendente y c = último de la ascendente. El final del ciclo queda igual al principio. Cambia M
   en todos los cálculos; apagada por defecto. Casilla en Ciclos y en «Campo de irreversibilidad».
3. Si se pide, **pendiente de alto campo**: con los puntos |H| ≥ H_corte se ajusta por cuadrados mínimos
   M = Ms_alto · signo(H) + χ_alto · H (una recta por rama, misma pendiente) y se resta χ_alto · H.

## 3. Pastilla: campo interno, B, Hc y (BH)máx

El equipo mide el **campo aplicado**: el campo interno no se midió y el campo desmagnetizante queda por
estimar. Por eso B, Hc (B = 0), (BH)máx y dB/dH usan el campo aplicado. El campo interno estimado (con el N de
abajo) solo se usa en los gráficos y cálculos de M(H) de la pastilla.


- Factor desmagnetizante del cilindro (aproximación del notebook `PoderMagnetico_02`, **a verificar**):
  α = t/d; N_OP = 1 − α/√(α² + 1); N_IP = (1 − N_OP)/2 (porque N_x + N_y + N_z = 1). Supone M uniforme.
- Campo interno estimado H_int = H − 4π N M. B = H + 4π M, con H el campo aplicado (CGS; en SI, B = μ₀(H + M)).
- Hc: H donde B = 0 (interpolación lineal entre los dos puntos vecinos), promedio de |H| de las ramas.
- (BH)máx: máximo de −B·H en el 2.º cuadrante de la rama descendente (−Hc ≤ H ≤ 0), con B interpolado en
  2001 puntos. En G·Oe; × 10⁻⁶ = MGOe (1 MGOe ≈ 7,96 kJ/m³).
- Hci no cambia con la corrección: donde M = 0, el campo interno es igual al aplicado.

## 4. Mr y Hci

En cada rama, `interseccion(x, y, n)` busca el primer cambio de signo de x y ajusta una recta y = a + b·x a los n
puntos de alrededor; el valor en la intersección es a. Promedia el ruido solo ahí, sin suavizar el resto del
ciclo (con n = 2 es interpolación lineal).

- Mr: x = H, y = M. Mr = (Mr_desc − Mr_asc)/2. Corrimiento vertical = (Mr_desc + Mr_asc)/2.
- Hci: x = M, y = H. Hci = (|H_desc| + |H_asc|)/2. Corrimiento horizontal = (H_desc + H_asc)/2.

## 5. M a campo máximo

M(Hmáx) = (M en el punto de H más alto − M en el más bajo)/2. No se extrapola.
En «¿Cómo se hizo?», como «Nota:» aparte del cálculo: Mr/M(Hmáx) de Stoner–Wohlfarth (partículas
monodominio, sin interacción, ejes al azar): 0,5 uniaxial; ≈ 0,83 cúbica K₁ > 0; ≈ 0,87 cúbica K₁ < 0.

## 6. Campo de irreversibilidad

Las dos ramas se interpolan en una grilla común de 20001 puntos; ΔM = M_desc − M_asc. H_irr± es el |H| más
alto, en cada sentido, donde las ramas todavía se separan según el criterio; H_irr = (H_irr+ − H_irr−)/2.
Dos criterios (se elige uno en la pestaña; ese da el H_irr de la tabla de parámetros). Ninguno depende de
que ΔM llegue a 0 en el campo máximo, y en las 10 copias de prueba casi no cambian con la corrección de deriva:
- ΔM constante respecto de su valor en campo alto (el predeterminado): valor de campo alto de cada lado = mediana de ΔM en los
  últimos ventana_irr_alto Oe (200). ΔM se aparta de ese valor más de tol_irr_alto % de M(Hmáx) (0,5 %).
  No depende de que ΔM llegue a 0 en el campo máximo (no le afecta un corrimiento constante). Si ΔM no se
  mantiene dentro de la tolerancia al menos en esa ventana, no está definido.
- Pendientes de las dos ramas iguales: dM/dH de cada rama suavizada (Savitzky–Golay, el mismo ajuste de la
  sección dM/dH), sin las puntas (|H| > 95 % del máximo), interpoladas en una grilla común de 4001 puntos.
  |(dM/dH)_desc − (dM/dH)_asc| supera tol_irr_pendiente % del máximo de |dM/dH| (1 %). Tampoco depende de que
  ΔM llegue a 0. Es sensible a la tolerancia y al suavizado.

Dependencia de la tolerancia: Resultados muestra también H_irr con la tolerancia del criterio elegido a la
mitad y al doble (`h_irr_con_limite`).

Apertura del ciclo (diagnóstico de deriva): ΔM medio entre el 90 y el 98 % del campo máximo, de cada lado,
en % de M(Hmáx). Un ciclo es simétrico ante (H, M) → (−H, −M): la apertura de los dos lados es la misma.
Una deriva en el tiempo abre más el lado de +Hmáx, donde están el primer y el último punto del ciclo.

## 7. S\*

S\* = 1 − Mr / (Hci · pendiente en Hci). La pendiente dM/dH en Hci sale de la recta local de Hci
(H = a + b·M, así que dM/dH = 1/b), promedio de las dos ramas. La tangente en −Hci llega a M = Mr en
H = −S\*·Hci. Es la definición del equipo (SStar), hallada comparando con sus resultados.

## 8. dH3 y SFD3

En la rama descendente, H donde M = +Mr/2 y donde M = −Mr/2 (recta local). dH3 = diferencia.
SFD3 = 1 − dH3/Hci: 0 si el tramo es recto de (0, Mr) a (−Hci, 0); → 1 si todo se invierte de golpe.
Definición hallada comparando con el equipo. SFD1 = 1 − dH1/Hci y SFD2 = dH2/Hci también coinciden, pero no
se sabe qué son dH1 y dH2: solo se muestran como datos del equipo.

## 9. dM/dH

Cada rama se ordena por H. Se quitan los puntos con |H| > 95 % de Hmáx (el campo da la vuelta y la derivada
se dispara) y los que están a menos de un cuarto del paso típico del anterior. Derivada con diferencias
centradas (`np.gradient`) sobre M cruda y sobre M suavizada con **Savitzky–Golay** (en cada punto ajusta un
polinomio de grado 2 a los 11 puntos centrados ahí; equivale a un promedio ponderado de esos puntos). El 95 %, la ventana y el grado se cambian en la pestaña
dM/dH. Pico = máximo de la suavizada. Dos anchos a media altura, interpolando los bordes:
- **Desde 0**: a la altura pico/2.
- **Desde la base**: a la altura base + (pico − base)/2. Base (prominencia, `peak_prominences`): desde el
  pico se recorre la curva a cada lado hasta el borde (o un punto más alto); en cada lado, el mínimo; la base
  es el mayor de los dos (`peak_widths`). Si dM/dH no baja a 0 lejos del pico (parte reversible), difieren.

Picos = máximos con prominencia ≥ 20 % del mayor (`find_peaks`; el % se cambia en la pestaña).
d²M/dH²: diferencias centradas de la dM/dH suavizada (sin otro suavizado: necesita una ventana mayor).

Ajuste del pico (optativo, pestaña dM/dH): a la dM/dH de los datos (sin suavizar), `curve_fit`, con A = altura
sobre el fondo, H₀ = centro, w = ancho a media altura, c = fondo:
- Gaussiana: A·exp(−4 ln2 (H − H₀)²/w²) + c.
- Lorentziana: A / (1 + 4 (H − H₀)²/w²) + c.
- Pseudo-Voigt: η·Lorentziana + (1 − η)·Gaussiana (misma A, H₀, w; 0 ≤ η ≤ 1).
- Log-normal: A·exp(−(ln x − μ)²/(2σ²)) + c con x = |H|, solo del lado del pico; H₀ = e^μ. En estos ciclos
  el pico sigue del otro lado de H = 0, y la log-normal no lo describe.

## 10. Área del ciclo

Total: fórmula del polígono (shoelace) sobre el ciclo cerrado, A = ½ |Σ (H_i M_{i+1} − H_{i+1} M_i)|.
Por cuadrante: ∫ (M_desc − M_asc) dH en la grilla común, separando M > 0 y M < 0 y H > 0 y H < 0
(trapecio). En emu·Oe = erg (o erg/g, erg/cm³). Solo histéresis casi estática: piso de la pérdida real.

## 11. Susceptibilidad inicial

Recta M = a + χᵢ H por los n primeros puntos del tramo inicial. Solo es χᵢ si la muestra estaba
desmagnetizada: se informan M₀, H₀ y M₀/Mr (≈ 0: curva virgen; ≈ ±1: la muestra ya venía imanada).

## 12. Ley de aproximación a la saturación

Con |H| ≥ H_mín (los puntos con H < 0 se dan vuelta), `curve_fit`:
- Modelo A: M = Ms (1 − b/H²) + χ H.
- Modelo B: M = Ms (1 − a/H − b/H²) + χ H.

Ms: magnetización de saturación; a (Oe): coeficiente de inhomogeneidad; b (Oe²): coeficiente de anisotropía;
χ: susceptibilidad de alto campo.

Campo de anisotropía de un policristal con ejes al azar: HA = √(15 b) uniaxial, √(52,5 b) cúbico. «Nota:» en
«¿Cómo se hizo?»: es una anisotropía efectiva, para comparar muestras.

## Qué hace cada función

Entre paréntesis, los datos que recibe. Las que empiezan con `_` son pasos internos de otra. «Datos» es un
conjunto de valores con nombre, no un cálculo.

### `vsm_core.py`

Cálculos del ciclo. Funciones puras, sin ventana.

| Función | Qué hace |
|---|---|
| `Medicion` (datos) | Un archivo del VSM, tal como viene. |
| `_numero(texto)` | El texto como número, o None si no lo es. |
| `leer_dat(ruta)` | Archivo madre del VSM (.dat): secciones Units, Setup, Experiment Data y Results. |
| `leer_txt(ruta)` | Archivo de texto del VSM: cabecera, «***DATA***», y columnas Field(G) y Moment(emu). |
| `leer(ruta)` | .dat (archivo madre) o, si no, el .txt. |
| `Tramos` (datos) | Índices de cada parte de la medición. |
| `tramos(med)` | Parte la medición en tramo inicial y ramas, con los vértices del Setup o, si no hay, buscando el máximo y el mínimo del campo. |
| `Muestra` (datos) | Lo que el usuario dice de la muestra. |
| `Ajustes` (datos) | Parámetros de los cálculos (iguales para todas las muestras de una pestaña). |
| `volumen_cm3(diametro_mm, espesor_mm)` | Volumen del cilindro, V = π (d/2)² t, en cm³ (d y t en mm). |
| `factor_desmagnetizante(diametro_mm, espesor_mm, direccion)` | Factor desmagnetizante N del cilindro (0 ≤ N ≤ 1), aproximación del notebook PoderMagnetico_02. |
| `recta_alto_campo(H, M, h_corte)` | (Ms_alto, χ_alto): ajuste M = Ms_alto · signo(H) + χ_alto · H con los puntos \|H\| ≥ h_corte. |
| `Curvas` (datos) | Una medición lista para calcular: normalizada y corregida. |
| `preparar(med, mu)` | Normaliza el momento y aplica las correcciones pedidas, en este orden: |
| `Interseccion` (datos) | Valor de y donde x pasa por 0, con un ajuste lineal local y = a + b·x. |
| `interseccion(x, y, n)` | Ajusta una recta y = a + b·x a los n puntos alrededor del primer cambio de signo de x. |
| `intersecciones(c, n)` | Los ajustes locales de Mr y Hci de cada rama y los de M = ±Mr/2 (rama descendente). |
| `_rama(c, cual)` | (H, M) de la rama "descendente" o "ascendente". |
| `_en_grilla(c, puntos)` | Las dos ramas interpoladas en la misma grilla de campo: (H, M_desc, M_asc). |
| `m_hmax(c)` | (M(Hmáx), Hmáx, Hmín): promedio de \|M\| en el punto de campo más alto y en el más bajo. |
| `deriva_temporal(M, tr)` | M al final del ciclo − M al principio (los dos en +Hmáx), promedio de 5 puntos en cada punta. |
| `corregir_deriva(M, tr)` | Resta una deriva que crece en línea recta con el orden de los puntos; el final del ciclo queda igual al principio. |
| `campo_apartamiento(H, y, referencia, tolerancia, h_min)` | (H+, H−): el \|H\| más alto, en cada sentido, donde y se aparta de la referencia de ese lado más que la tolerancia. |
| `irreversibilidad(c, aj, m_max)` | ΔM = M_desc − M_asc en una grilla común, apertura del ciclo en cada punta y H_irr con los dos criterios. |
| `areas(c)` | Área encerrada por el ciclo, ∮ H dM, total y por cuadrante (unidad · Oe; emu·Oe = erg). |
| `susceptibilidad_inicial(c, n)` | (χ_i, M₀, H₀, índices): pendiente de la recta M = M₀' + χ_i · H por los n primeros puntos. |
| `Derivada` (datos) | dM/dH de una rama. |
| `_ancho_medio(x, y, i)` | Bordes del ancho a media altura alrededor del máximo y[i], medido desde y = 0, interpolando linealmente. |
| `_ancho_desde_base(x, y, i)` | Base del pico (prominencia) y bordes del ancho a la mitad entre la base y el pico (`peak_prominences`, `peak_widths`). |
| `derivada(c, cual, aj)` | dM/dH de la rama: diferencias centradas (np.gradient) sobre M cruda y sobre M suavizada; pico, los dos anchos, picos y d²M/dH². |
| `_ley_a(H, ms, b, chi)` | Modelo A: M = Ms (1 − b/H²) + χ H. |
| `_ley_b(H, ms, a, b, chi)` | Modelo B: M = Ms (1 − a/H − b/H²) + χ H. |
| `LeyAproximacion` (datos) | Ajuste de la ley de aproximación a la saturación. |
| `ley_aproximacion(c, h_min, modelo)` | Ajusta M(H) en \|H\| ≥ h_min con el modelo A o B (mínimos cuadrados no lineales, curve_fit). |
| `producto_energia(c)` | Pastilla: (Hc, (BH)máx, H y B del punto) con el campo aplicado (el medido). |
| `parametros(c, mu, aj)` | Todos los parámetros de una muestra. Clave → valor (nan si no se pudo calcular). |
| `unidad_de(clave, unidad_M)` | Unidad de un parámetro para una magnetización en `unidad_M`. |
| `texto_metadatos(med)` | Lo que trae el archivo medido además de la curva (Units, Setup, Results), como texto «clave = valor», para `metadatos.txt`. |
| `Estilo` (datos) | Todo lo que se puede cambiar del aspecto de los gráficos. |
| `Serie` (datos) | Una muestra para dibujar. |
| `_ejes_bonitos(ax, e)` | Ticks hacia adentro en los cuatro bordes, grosores y relación de aspecto del estilo. |
| `_trazo(ax, x, y, color, e, kw)` | Una curva con la línea y el símbolo del estilo. |
| `dibujar_paneles(fig, series, vista, e, …, extras)` | Dibuja las series en sus paneles (grilla de `e.columnas` columnas). Devuelve los ejes. En Derivadas, `extras`: "mh" (M(H) arriba de cada panel) y "d2" (d²M/dH² a la derecha, con el factor 10^k en el título del eje). |
| `margenes_ajustados(fig, rect)` | Márgenes con `tight_layout`; si nada de lo que ocupa lugar cambió, reusa los de la vez anterior (es lo más lento de un redibujo). |
| `_rectangulo(h, b, color)` | Rectángulo del (BH)máx: de (0, 0) a (H, B). |
| `tamano_figura(series, e, tabla, doble_alto)` | Tamaño en pulgadas de la imagen guardada (`doble_alto`: M(H) sobre dM/dH). |
| `guardar_figura(ruta, series, vista, e, limites)` | Guarda el gráfico; `limites` = [(xlim, ylim) por panel] para guardar la zona con zoom. |
| `dibujar_indicador(fig, contenido, e, colores, anotaciones, vista, tabla)` | Gráfico de una pestaña de indicador: `contenido` dibuja las curvas; después se aplican el aspecto del estilo, los colores elegidos, la tabla y las anotaciones. |
| `tamano_indicador(e, tabla)` | Tamaño en pulgadas del gráfico de un indicador y su tabla. |
| `_alinear_titulo_comun(fig, ejes)` | Pone el título vertical común de los residuos en la misma vertical que el del panel de arriba. |
| `elementos(fig)` | Elementos que se pueden recolorear: nombre → color actual. |
| `nombre_elemento(a)`, `color_de(a)`, `poner_color(a, color)` | Nombre (gid o leyenda), color actual y cambio de color de un elemento del gráfico. |
| `a_mathtext(texto)` | De la marca de subíndices (x_[abc]) a notación de matplotlib ($x_{abc}$), para la tabla de la imagen. |
| `_uno(fig, xl, yl)` | Figura con un solo panel, títulos de los ejes y rectas H = 0 y M = 0. |
| `_lazo(c)` | (H, M) del ciclo: rama descendente y ascendente seguidas. |
| `dibujar_intersecciones(fig, c, aj)` | Ciclo con los puntos usados en cada ajuste local de Mr y Hci. |
| `dibujar_mr_hci(fig, c, p, aj)` | Pestaña Mr y Hci: puntos de cada ajuste local, valores en las intersecciones, tangente en −Hci y M = ±Mr/2. |
| `dibujar_bh_muestra(fig, c)` | Pestaña B(H) y (BH)máx: B contra el campo aplicado y el rectángulo del (BH)máx. |
| `imagen_figura(fig, ppp)` | Una figura como imagen (PIL) a la resolución pedida. |
| `combinar_imagenes(imagenes, filas, columnas, letras, ppp)` | Figura combinada: grilla de filas × columnas; cada columna con el ancho de su imagen más ancha y cada fila con el alto de la más alta; letras (a), (b)… en una franja arriba. |
| `dibujar_s_estrella(fig, c, p)` | Rama descendente, la tangente en −Hci y la recta de (0, Mr) a (−Hci, 0). |
| `dibujar_sfd3(fig, c, p)` | Rama descendente con los campos donde M = +Mr/2 y M = −Mr/2. |
| `dibujar_area(fig, c, p)` | El ciclo con el área encerrada pintada por cuadrante. |
| `PuntoComparacion` (datos) | Una muestra en «Otras comparaciones»: serie (pestaña), muestra, unidad de M, x y sus parámetros. |
| `paneles_comparacion(claves_y, dos_por_panel)` | Qué parámetros van en cada panel: uno por panel o de a dos (el segundo en el eje derecho). |
| `rango_h_irr(p)` | (mínimo, máximo) de H_irr con la tolerancia a la mitad y al doble (barras de error). |
| `tabla_comparacion(puntos, claves_y, x_titulo, barras_irr)` | Los datos del gráfico de «Otras comparaciones» como columnas, para un .csv. |
| `dibujar_comparacion(fig, puntos, claves_y, …)` | Parámetros contra el eje horizontal: una serie por pestaña, eje derecho optativo, segundo eje horizontal x' = a·x + b, barras de H_irr. |
| `dibujar_irreversibilidad(fig, c, p, aj)` | Arriba, lo que usa el criterio elegido (ΔM con su umbral o banda, o la diferencia de pendientes con su tolerancia); abajo, en escala logarítmica, cuánto se separan las ramas según el criterio y el límite; H_irr− y H_irr+ en los dos. |
| `_distancia_al_cierre(ax, ir, aj, unidad)` | Panel de abajo: \|ΔM\|, \|ΔM − ΔM_alto\| o \|Δ(dM/dH)\| en escala logarítmica, con el límite del criterio. |
| `dibujar_chi(fig, c, aj)` | Tramo inicial con la recta de los primeros puntos. |
| `dibujar_derivada(fig, c, aj)` | dM/dH de las dos ramas, cruda y suavizada, con el pico y su ancho a media altura. |
| `ajuste_pico(d, funcion)` | Ajusta gaussiana, lorentziana, pseudo-Voigt o log-normal (FUNCIONES_PICO) a la dM/dH de los datos de una rama (`curve_fit`): centro, ancho a media altura, altura, fondo (y η o μ, σ) con su error, y el residuo rms. |
| `_gauss`, `_lorentz`, `_pseudo_voigt`, `_log_normal` | Las funciones del ajuste del pico (fórmulas en su docstring y en «¿Cómo se hizo?»). |
| `formato_grupo(e, p, color)` | Estilo de la dM/dH de los datos ("dat") o de la suavizada ("sua"); `dibujar_indicador` lo aplica también en la pestaña dM/dH. |
| `dibujar_pico_dmdh(fig, c, aj)` | Pestaña dM/dH: un panel por rama con la cruda, la suavizada, el pico, los dos anchos, la base y los demás picos. |
| `dibujar_ley(fig, c, aj)` | Puntos de alto campo y los dos ajustes; abajo, los residuos. |
| `filas_parametros(nombres, ps, unidades)` | Tabla de parámetros: una fila por muestra. |
| `tablas_muestra(c, p, aj)` | Curvas calculadas de una muestra para la carpeta del análisis: ciclo, dM/dH de cada rama, ΔM, diferencia de pendientes, ley de aproximación (modelo y residuo). |
| `h_irr_con_limite(c, aj, m_max, factor)` | H_irr con el criterio elegido y su tolerancia (`LIMITE_IRR`) multiplicado por `factor` (0,5 y 2 en Resultados). |
| `texto_curvas(c)` | Datos corregidos en columnas, separados por tabulación. |

### `metodologia.py`

Textos y gráficos de «¿Cómo se hizo?», con los valores de cada muestra.

| Función | Qué hace |
|---|---|
| `n(v, dec)` | Número con coma decimal; «—» si no se pudo calcular. |
| `_dibujar_lectura(fig, med)` | Momento medido contra campo, con cada tramo de otro color. |
| `_dibujar_correcciones(fig, c)` | Ciclo con el campo aplicado y, si se corrigió, con el campo interno. |
| `_dibujar_bh(fig, c)` | B(H) con el rectángulo del (BH)máx. |
| `pasos_vsm(nombre, med, mu, c, p, aj)` | Lista de pasos [(qué, cómo, funciones, dibujar)] de una muestra. |

### Interfaz (`vsm_gui.py`) y textos de las pestañas (`metodologia.py`)

| Función | Qué hace |
|---|---|
| `Grafico` (vsm_gui) | Gráfico de una pestaña de la sección (Ciclos y cada indicador): barra Aspecto… / Anotaciones… / Guardar gráfico…, tamaño real con escala de visualización, zoom y anotaciones con el mouse. Cada pestaña tiene el suyo, con su estilo, anotaciones, colores y tabla. |
| `PestanaIndicador` (vsm_gui) | Pestaña de un indicador: su `Grafico`, ajustes del cálculo, resultados y método. |
| `VentanaAspecto`, `VentanaAnotaciones`, `VentanaGuardarGrafico` (vsm_gui) | Ventanas de los botones de la barra; actúan sobre el `Grafico` de una sola pestaña. |
| `valores_indicador(clave, c, p, aj, mu)` (vsm_gui) | Filas (parámetro, valor, unidad) de cada pestaña de indicador. |
| `metodo_pestana(clave, c, p, aj)` (metodologia) | Texto del método de cada pestaña de indicador, con los valores de la muestra. |
| `_Paso` (vsm_core) | Marcas cada «Intervalo entre marcas»; si en la vista entran menos de 2 o más de 30, las automáticas. |
