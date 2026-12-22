# Revisión del prototipo (18/12/2026)

Comentarios del usuario al prototipo. Se resuelven **de a poco**, por tipo de gráfico: primero M(H),
después las derivadas, después M(T), etc. Marcar cada punto al resolverlo.

## Criterios generales

- Porte profesional y escalable: cada rótulo usa el término establecido en software científico, como
  frase completa y precisa (no «Entero en la ventana», sino «Ajustar a la ventana»).
- Textos claros para alguien que no leyó el chat: sin términos ni símbolos inventados en la charla.
- Sin textos largos tipo charla. Frases cortas y efectivas.
- Decir **qué se calcula y cómo**, con los valores. **Nunca qué significa físicamente**: eso es del usuario.
- La información no va en avalancha: el usuario elige qué ver.
- Que el usuario sea consciente del método de cada cálculo.
- Símbolos compactos, con subíndices y superíndices (Ms, Mr, H_irr como subíndice).
- Aplicación compartible: flexible, que no restrinja el análisis, y escalable (agregar funciones).
- Interfaz lo más flexible posible para graficar: es el dato que más procesa.

## Puntos

- [x] **Inicio**: los botones solo dicen Polvo / Pastilla. No enumerar lo que hace cada pestaña.
- [x] **Metadata**: me gusta. Agregar una columna con la unidad de cada dato.
- [x] **Datos de la muestra**: me gusta.
  - [x] «Valor para comparar»: se explicó (21/12); al usuario le sirve, queda así.
  - [x] «Restar pendiente de alto campo»: no va ahí. Es un ajuste del cálculo, no un dato de la muestra,
        y nadie debería modificar sus datos sin saber qué hace.
  - [x] Campo para la etiqueta de cada muestra en el gráfico (no siempre es el nombre del archivo).
        Hecho: «Etiqueta en el gráfico».
- [x] **Gráficos M(H)**:
  - [x] Ver en pantalla la relación de aspecto real (hoy recién se ve al guardar).
        Ahora la pantalla muestra la imagen guardada achicada; abajo dice el tamaño en cm y la escala.
  - [x] Elegir libremente qué muestras van en cada panel (p. ej. 4 muestras: 2 en un panel y 2 en otro).
        Los paneles múltiples se mantienen. (Hoy ya se puede con el campo «Panel» de cada muestra,
        pero no se descubre: hay que hacerlo visible.)
        Hecho: selección múltiple en la lista y «Mover al panel» (botón y clic derecho), con
        panel existente o nuevo; los paneles se renumeran 1, 2, 3… y las anotaciones los siguen.
  - [x] No repetir títulos de ejes si los paneles los comparten (ver figuras de ejemplo del usuario).
        Depende de la disposición: paneles uno arriba del otro que comparten el eje horizontal → pegados
        y con un solo título de H abajo; uno al lado del otro que comparten el eje vertical → pegados y
        un solo título de M a la izquierda. Opcional (puede haber escalas muy distintas): en «Aspecto…»,
        «Eje horizontal común en cada columna» y «Eje vertical común en cada fila».
  - [x] Intervalo entre marcas de cada eje (en «Aspecto…»).
  - [x] Interfaz algo lenta: cada redibujo tarda ~0,5 s (márgenes + dibujo). Ya no se redibuja en cada
        paso al cambiar el tamaño de la ventana. Revisar si hace falta más.
  - [x] Doble eje vertical en un panel (p. ej. Mr y Ms contra T) y doble eje horizontal (p. ej. T en °C
        y en K). Se usa más al graficar parámetros: todavía no se sabe dónde va.
  - [x] M(H) y dM/dH en paneles lado a lado. Puede ser lío: quizás un botón en la sección de la derivada.
  - [x] Agregar sobre el gráfico etiquetas, flechas y formas.
        Botón «Anotaciones…»: texto, flecha, rectángulo, elipse y línea, con el mouse; se editan y
        eliminan en esa ventana, se guardan en el análisis y en la imagen. Pendiente: moverlas arrastrando.
  - [x] Opción de guardar el gráfico con una tabla de parámetros abajo.
        «Guardar gráfico…» pregunta antes si va la tabla y con qué parámetros (recuerda la elección).
        «Exportar (carpeta)…» usa la última elección.
  - [x] Tramo inicial igual al resto por defecto.
  - [x] Controlar color, símbolo y grosor de línea por tramo (inicial, bajada, subida).
        En «Aspecto…»: «Curva inicial», «Rama descendente» y «Rama ascendente», cada una con
        «Usar estilo propio». La vista dM/dH todavía dibuja la rama ascendente discontinua: se ve con la derivada.
- [x] **Indicadores** (botones y ventanas):
  - [x] Quitar «Abruptez en Hc» y «De +Mr/2 a −Mr/2»: S* y SFD3 pasan a ser datos de M(H) o de la derivada.
  - [x] Gráfico estático no editable: no sirve. Guardar una imagen sin etiquetas ni valores no tiene sentido.
  - [x] Sin interpretación física. Decir qué se hizo y los valores (p. ej. área total y por cuadrante).
        Las interpretaciones que quedan (Stoner–Wohlfarth, anisotropía efectiva) van como «Nota: …», aparte
        del cálculo. Ley de aproximación: a, b y χ con su nombre en Resultados.
  - [x] Mostrar el nombre de la muestra dado en el programa, no el del archivo.
  - [x] Revisar si van como botón, ventana desplegable o ventana de trabajo propia. Hecho: pestañas.
- [x] **Campo de irreversibilidad**: no se charló el método. Definirlo antes de usarlo.
- [x] **Comparar con el equipo**: revisar si conviene (archivos sin metadata, cantidades que no se
      pueden relacionar). La metadata ya muestra los valores del equipo.
- [x] **Tabla de parámetros** abajo: me gusta.
- [x] **Panel izquierdo** para moverse entre muestras: me gusta.
- [x] **«Comparar muestras»**: me gusta y tiene potencial. Rediseñada el 21/12 (revisión 9).
  - [x] Buscar otro nombre: «Otras comparaciones».
  - [x] Falta dinamismo en el aspecto del gráfico: la misma barra que las otras pestañas.
  - [x] «Valor propio»: poco claro. Ahora «Nombre del valor para comparar», con ayuda.
  - [x] Que el gráfico aparezca al elegir el parámetro en la lista, sin botón «Graficar».
  - [ ] Revisar qué parámetros y con qué nombres, a medida que se avance.
- Figuras de ejemplo del usuario (estilos que usa): paneles apilados con eje compartido, eje vertical
  doble (Mr y Ms contra temperatura), barras de error, parámetro contra muestra (A1, A2…), zoom de una
  zona del ciclo, etiquetas y flechas sobre el gráfico (Mr ~ 55 emu/g, Hc ~ 1300 Oe), texto en el panel
  («Ferrita de Ba – Cara y»), dM/dT debajo de M(T).

## Revisión 2 (18/12/2026, tarde)

- [x] Al cambiar el aspecto (p. ej. tipo de línea) se perdía el zoom. Ahora se mantiene.
- [x] Al abrir una medición, el nombre es el del archivo completo.
- [x] La masa no se saca del nombre (su estructura no siempre es la misma): la ingresa el usuario.
      Tampoco la dirección IP/OP: se elige.
- [x] **Orden de trabajo**: terminar todo M(H) antes de pasar a la derivada.
- [x] **Secciones**: cada tipo de gráfico (M(H), dM/dH, M(T)…) es una sección propia (el selector de
      arriba), con su propia botonera de indicadores. Un indicador de la derivada no va en M(H) si la
      derivada tiene su sección.
- [x] **Derivada segunda**: también da información; posible sección propia. Por ahora, casilla en Derivadas.
- [x] **Indicadores**: en vez de una ventana emergente estática, una ventana paralela y activa donde se
      puedan editar los cálculos (p. ej. la susceptibilidad inicial parece sobreestimada con la cantidad
      de puntos usada: poder cambiarla ahí y ver el resultado).
- [x] **Guardar imágenes**: cuando cada sección esté lista, definir el guardado: cada sección sola o
      combinando secciones, en general comparando las mismas muestras. Hecho: «Guardar gráfico…» y la figura combinada.

## Revisión 3 (18/12/2026)

- [x] IP/OP: mostrar «In plane (IP)» y «Out of plane (OP)».
- [x] Con mucho zoom, la escala y las marcas no se ajustan. Pasaba con «Intervalo entre marcas» fijo: ahora,
      si en la vista entran menos de 2 o más de 30 marcas, se usan las automáticas.
- [x] Cada cambio en «Aspecto…» vuelve a la vista por defecto (revisado: el zoom se mantiene).
- [x] La barra «Cálculo» no va: cada ajuste del cálculo va en la pestaña de su indicador.
- [x] Indicadores como **pestañas dentro de la sección** (M(H) o la que corresponda), no ventanas emergentes.
- [x] Falta **B(H)** (pastilla), importante (notebooks PoderMagnetico).
- [x] Botones duplicados: quitar «Una por panel» y «Todas en un panel» (la distribución se hace con
      «Mover al panel» y con filas/columnas de «Aspecto…»), y «Ver todo» (puede arruinar la vista armada).
- [x] Quitar «Comparar con el equipo» (la metadata ya muestra los valores del equipo). Sigue como un paso de
      «¿Cómo se hizo?»: falta decidir si también se quita de ahí.
- Criterio: si dos funciones se superponen, queda la más flexible (los ajustes manuales).
- Pestañas de M(H) hechas: Mr y Hci (con S*, ΔH₃, SFD3), Alto campo, Área del ciclo, Susceptibilidad inicial,
  B(H) y (BH)máx (pastilla). Quedan afuera hasta su sección: dM/dH (sección dM/dH, con su suavizado) y el
  campo de irreversibilidad (falta definir el método).

## Revisión 4 (18/12/2026)

- [x] «Cruce» → «intersección» en textos, funciones (`interseccion`, `intersecciones`) y ajustes
      (`puntos_interseccion`; los análisis guardados con `puntos_cruce` se siguen abriendo).
- [x] Método de Mr y Hci: por qué la pendiente en Hci es 1/b (la recta local es H = a + b·M) y de qué es
      la pendiente de S* (del ciclo en H = −Hci), con su definición geométrica.
- [x] La lista de muestras muestra el nombre del archivo; la etiqueta queda solo para el gráfico.
- [x] Ley de aproximación: qué es Ms, a, b y χ.
- [x] Divisores que se arrastran con el mouse: lista | gráfico, gráfico | tabla de abajo y, en cada pestaña de
      indicador, gráfico | columna derecha y resultados | método. Letra del método más grande.
- [x] «Ms teórica» como entrada del usuario: se sacó (21/12). Si hace falta, se retoma.
- [x] Campo de irreversibilidad: pestaña con los dos umbrales (% de M(Hmáx) y k·σ, σ medido en la zona de
      campo alto), selector del criterio que va a la tabla, ΔM completo y ampliado.
- [x] Alto campo: residuos en un panel por ajuste, con título, unidad y rms; datos con H > 0 (○) y con H < 0
      dados vuelta (×) distinguidos.
- [x] «Modelo A/B» → «Ajuste con b/H²» y «Ajuste con a/H + b/H²», con la fórmula en la leyenda.
- [x] Alto campo: leyenda «Modelo A: M = …», «Modelo B: M = …»; en los paneles de residuo solo «Modelo A/B».
- [x] H_irr: el criterio se elige con botones de opción, cada uno con sus valores debajo; sin «(elegido)», sin σ
      en los textos («ruido de ΔM», que se calcula); un solo gráfico (el zoom lo hace el usuario) con el umbral y
      H_irr± del criterio usado; resultados solo del criterio usado.
- [x] Colores de cada curva en cada pestaña de indicador («Colores…»), guardados en el análisis.
- [x] El ruido de ΔM incluye el corrimiento de ΔM en campo alto (si ΔM no vuelve a 0): decidir si se resta. Ya no hay criterio del ruido.

## Revisión 5 (18/12/2026)

- [x] Notación matemática: mathtext en los gráficos de las pestañas; subíndices y superíndices reales en
      resultados y método (marca x_[…] / x^[…], `pantalla_como.escribir`; en los .txt queda x_abc).
- [x] «Aspecto…», «Anotaciones…» y «Guardar gráfico…» deben valer para cada pestaña de la sección (el objetivo de
      las pestañas es también descargar esos gráficos). Hecho en la revisión 7.
- [x] H_irr: ΔM no vuelve a 0 en +H_máx en todas las muestras (0,3–1,9 % de M en las copias de prueba; en −H_máx
      las ramas comparten el punto). Los dos puntos de +H_máx son el primero y el último del ciclo: compatible
      con una deriva en el tiempo. Opciones: corrección de deriva (cierre del ciclo) y/o criterio por pendientes.
- [x] `pantalla_como.py` cambió (subíndices): copiar a los otros programas que lo comparten. Copiado el 21/12.

## Revisión 6 (18/12/2026)

- [x] Todos los gráficos de la sección con el mismo aspecto general por defecto (misma estructura), cada uno con
      sus detalles propios; Aspecto/Anotaciones/Guardar sobre la pestaña a la vista. Hecho en la revisión 7.
- [x] Corrección de deriva: no automática. Mostrar un diagnóstico (asimetría ante (H, M) → (−H, −M)) y que el
      usuario decida con una casilla.
- [x] Criterio de la herramienta del grupo («Hs»: ΔM constante dentro de 0,5 % de M respecto de la mediana de
      ΔM en los últimos 200 Oe) como criterio más de H_irr. Detalle en METODOS.md (sección 6).

## Revisión 7 (21/12/2026)

- [x] Cada pestaña de la sección (Ciclos y cada indicador) tiene su propio «Aspecto…», independiente, con los
      mismos valores por defecto: cambiar el de Alto campo no cambia el de Ciclos.
- [x] Misma barra, mismo lugar y misma lógica en todas las pestañas: Aspecto…, Anotaciones…, Guardar gráfico…
      arriba del gráfico; Escala de visualización y tamaño de la imagen abajo. Cada botón actúa solo sobre su
      pestaña. El grupo «Gráfico» de la barra superior se quitó.
- [x] Los colores de los indicadores pasan a «Aspecto…» (se quitó el botón «Colores…»).
- [x] Indicadores a tamaño real (WYSIWYG) como Ciclos; anotaciones por pestaña; «Guardar gráfico…» por pestaña
      con el zoom que tenga y tabla optativa = resultados de esa pestaña.
- [x] Alto campo: título común de los residuos alineado con el de M; sin números encimados en los paneles pegados.
- [x] `.anavsm`: cada pestaña guarda su gráfico; los análisis anteriores se abren (el aspecto viejo va a Ciclos y
      los colores a cada indicador).

## Revisión 8 (21/12/2026)

- [x] Alto campo: título de los residuos «M − M_A/B».
- [x] Corrección de la deriva en el tiempo: casilla (apagada) en Ciclos y en «Campo de irreversibilidad»; vale
      para todo el análisis. Diagnóstico: apertura del ciclo cerca de +Hmáx y de −Hmáx.
- [x] Criterio «ΔM constante respecto de su valor en campo alto» (tolerancia 0,5 % de M(Hmáx), zona de 200 Oe).
- [x] Criterio «Pendientes de las dos ramas iguales» (tolerancia 1 % del máximo de |dM/dH|, suavizado de dM/dH).
      El notebook Hiir-vs-tetra compara ΔM (% de Ms) con Δ(dM/dH) (% del máximo), solo con H > 0; no se copió igual.
- [x] «Cálculo» de las pestañas de indicadores: panel con divisor y barra de desplazamiento.
- [x] «Campo de irreversibilidad»: panel de abajo con la separación de las ramas según el criterio en escala
      logarítmica y el límite: se ve que desde H_irr queda por debajo hasta el campo máximo.
- [x] Ejes con la derivada como fracción: $\dfrac{dM}{dH}$ (dM/dH y H_irr por pendientes).
- [x] Sensibilidad al límite: H_irr con el límite del criterio (umbral, factor o tolerancia) a la mitad y al
      doble, en Resultados (como la barra de error del notebook).
- [x] Guardar análisis: carpeta del análisis con el .anavsm y una carpeta por muestra (nombre del archivo) con
      parametros.csv, las curvas calculadas en .csv (coma, punto decimal) y metodologia.txt.
- [x] Resolución del equipo como criterio de H_irr: no. El manual 7400 (v2.5) no la da por rango; solo pide
      ruido RMS < 5 µemu en el rango más bajo al instalar. Las medidas usan el rango de 1 emu.
- [x] Quedan dos criterios de H_irr: «ΔM constante respecto de su valor en campo alto» (predeterminado) y
      «Pendientes de las dos ramas iguales». Se sacaron «Proporcional a M(Hmáx)» y «Proporcional al ruido
      de ΔM»: dependían de la deriva (con el ruido, la corrección empeoraba el resultado). En las 10 copias,
      los dos que quedan casi no cambian con la corrección; el de pendientes da más alto en las pastillas y
      se mueve más con la tolerancia. Un análisis guardado con un criterio sacado se abre con el predeterminado.
- [x] Se sacó la comparación con el equipo de «¿Cómo se hizo?». En su lugar, metadatos.txt en la carpeta de
      cada muestra (Units, Setup y Results del equipo).
- [ ] Comparar los dos criterios con otras muestras (lo hace el usuario).

## Revisión 9 (21/12/2026): «Otras comparaciones»

- [x] Nombre: «Otras comparaciones» (más adelante, también curvas entre sí: B contra M, M contra T…).
- [x] El gráfico se actualiza al elegir; la misma barra que las demás pestañas (Aspecto, Anotaciones, Guardar
      gráfico); polvo y pastilla como series distintas.
- [x] Dos parámetros por panel (eje derecho), segundo eje horizontal x' = a·x + b, barras de error de H_irr.
- [x] Cada variante se guarda en imagen (Guardar gráfico…) y en datos (Guardar datos del gráfico, .csv).
- [x] «Comentario (no es parte del cálculo)» → «Nota:».
- [ ] Con nombres de archivo largos, el eje del orden queda apretado: usar «Etiqueta en el gráfico».
- [ ] M(T): sección propia (como M(H) y dM/dH), para medidas en función de la temperatura.
- [ ] Curvas entre sí (B contra M y otras) en «Otras comparaciones», con los archivos ya cargados.
      No es una sección propia.

## Revisión 10 (21/12/2026): lentitud y sección dM/dH

- [x] Lentitud: los pedidos de redibujo seguidos se juntan en uno, y los márgenes se reusan si nada cambió.
      Cambiar un ajuste en una pestaña de indicador: 1,4 s → 0,7 s; en Ciclos: 0,75 s → 0,6 s. El resto es el
      dibujo de matplotlib.
- [x] Pestaña «dM/dH» (sección dM/dH): las dos ramas; pico, ancho a media altura desde 0 y desde la base,
      cada uno / Hci; picos. Ajustes: suavizado, campo máximo usado, prominencia mínima.
- [x] Derivadas: casillas «M(H) arriba» y «d²M/dH²».
- [x] S* y SFD3 quedan en «Mr y Hci» (se definen sobre M(H)).
- [ ] d²M/dH² es muy ruidosa con la ventana de 11 puntos: ver si hace falta un suavizado propio.
- [x] Zoom con el mouse en ejes logarítmicos (H_irr): se calcula en log(valor), sin límites ≤ 0.
- [x] Suavizado: se queda (es un promedio ponderado de los vecinos; dicho en «¿Cómo se hizo?»).
- [x] Aspecto: dM/dH de los datos y suavizada con estilos propios (mostrar, línea o no, símbolo, color).
- [x] Ajuste del pico de dM/dH: gaussiana, lorentziana, pseudo-Voigt, log-normal. En las copias: pseudo-Voigt
      (η ≈ 0,9) y lorentziana ajustan mejor (rms ≈ 2–3 % del pico); gaussiana ≈ 4 %; log-normal no sirve acá.

## Revisión 11 (21/12/2026): sección B(H), ventanas propias y figura combinada

- [x] Sección **B(H)** (pastilla): Ciclos de B y la pestaña «B(H) y (BH)máx» (se mudó de M(H)).
- [x] B = H + 4πM con el **campo aplicado**. Hc (B = 0), (BH)máx y dB/dH, igual.
- [x] M(H) y todo lo que sale de ahí, siempre con el campo aplicado, también en la pastilla. Se quitó la casilla.
- [ ] Campo desmagnetizante: estimación aparte, más adelante.
- [x] dM/dH: d²M/dH² en su propia ventana (sin casilla); en la pastilla, «Derivadas de B» y pestaña «dB/dH».
- [x] Cada gráfico de todas las muestras es una ventana propia, con su aspecto, anotaciones y zoom.
- [x] **Figura combinada…**: paneles de cualquier ventana o sección, en filas × columnas, con su aspecto.
- [x] dB/dH = 1 + 4π dM/dH: solo el ancho desde la base (revisión 12).
- [ ] M(T): pendiente hasta nuevo aviso.

## Revisión 12 (22/12/2026): diagnóstico, punto por punto

- [x] 1. dM/dH suavizada: se suavizan H y M (antes solo M). Cambian el pico, los anchos, d²M/dH², dB/dH y H_irr por
      pendientes. En un ciclo de derivada conocida, el error baja de 0,45 a 0,02 % sin ruido de M y de 1,89 a 1,83 %
      con ruido alto.
- [x] 2. dB/dH: los picos se cuentan con el % de la altura sobre la base, y se quitó el ancho desde 0.
- [x] Aspecto…: rango de los ejes (mínimo y máximo de cada uno), en todas las ventanas.
- [x] 3. B(H) y dB/dH de una pastilla sin diámetro o espesor: no se dibuja y el panel lo indica.
- [x] 4. Figura combinada: cada indicador se ofrece para cada muestra y se dibuja la del rótulo.
- [x] Aspecto… de los indicadores: casilla «Mostrar el nombre de la muestra».
- [x] 5. El color de la dM/dH (o dB/dH) de los datos y de la suavizada se elige solo en su grupo de Aspecto.
- [x] 6 y 14. Se sacó «Exportar (carpeta)…»: «Guardar análisis», «Guardar tabla completa (CSV)…» y «Guardar gráfico…»
      guardan lo mismo.
- [x] 7. Cambiar de sección o marcar «Mostrar M(H)» mantiene el zoom de cada ventana.
- [x] 8. ¿Cómo se hizo?: lo que no es el cálculo va solo como «Nota: …» (área, S*, SFD3, χᵢ).
- [x] 9. Textos: solo lo que es (sin «no se sabe», «no depende de», «sin corrección»…).
- [x] 10. Símbolos: con subíndices en ¿Cómo se hizo?; en palabras en pestañas, casillas y encabezados; M_r, H_ci… en los .csv.
- [x] 11. S*: «Cuadratura de la coercitividad»; ΔH₃: «Ancho entre M = +Mᵣ/2 y −Mᵣ/2»; «Área del ciclo».
- [x] 12. Carpeta de cada muestra: dB/dH y la función ajustada al pico, por rama.
- [x] 13. Suavizado en Derivadas, d²M/dH² y Derivadas de B; casillas «Mostrar M(H)» y «Mostrar B(H)», una por ventana.
- [x] 15. Barras de error de H_irr: desde H_irr a cada valor calculado; flecha del lado que no se pudo calcular.
- [x] 16. Documentación al día: README, METODOS (verificación y tabla de funciones), PLAN y archivos generales.
- [x] Extraer metadatos: pasó a un programa propio, Extractor-de-Metadatos.
- [x] 17. PDF de la figura combinada: se sacó (era una imagen); se guarda en .png o .tif.
- [x] Metadatos dentro de los .png guardados; se leen con Extractor-de-Metadatos.
- [x] «Guardar gráfico…» guarda también un .pdf vectorial, para LaTeX.
