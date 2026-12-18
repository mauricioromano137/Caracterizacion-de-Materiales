# Generador de figuras TEM-EDS: cómo se hace cada cosa

Para usar el programa, ver [README.md](README.md). Acá está qué se hace con los datos y, al final, qué hace cada
función. Con los números de una figura concreta, lo mismo está en el botón **¿Cómo se hizo?** y en el archivo
`_metodologia.txt` que se guarda al lado de la figura.

**Nada supuesto**: al abrir, la figura solo lleva datos de los archivos: el nombre de la imagen, los elementos y la
tabla del `.txt` (o los elementos marcados en el `.spc`), el método de cuantificación y la escala. Lo demás lo agrega
quien la usa.

## 1. Imagen TEM

- **Escala** (nm por píxel): se lee del archivo, o se escribe.
- **Barra de escala**: el largo redondo (1, 2 o 5, por 10, 100…) más grande que no pase de un octavo del ancho.
- **Contraste**: el 0,5 % de píxeles más oscuros va a negro y el 0,5 % más claro a blanco; entre los dos, el gris es
  proporcional. Se cambia en «Aspecto…». No modifica el archivo.

## 2. Espectro EDS

    E = canal · ancho del canal / 1000        E en keV, ancho en eV

- El ancho del canal sale del `.spc`; para un `.csv`, del `.spc` del mismo nombre.
- **Suavizado**: promedio de canales vecinos, solo para el dibujo. De entrada es 1: los datos tal cual. No cambia la
  cuantificación ni qué picos se reconocen.

## 3. Rótulos de los picos

Las energías de cada elemento están en una tabla (base xraydb, en `lineas.py`). El programa **no busca elementos**: mira si
los de la lista tienen un pico en sus energías.

K, L o M: capa del átomo donde quedó el hueco. α y β: desde dónde vino el electrón que lo llenó; la α es la más intensa.

Con «Rotular solo los picos que se ven»:

1. **Línea principal** (Kα). Se promedian las cuentas en el centro y a los dos costados:

       sobresale = centro − promedio de los costados
       ruido = √( centro / n + (izquierda + derecha) / (2 · n costados) )

   `n`: cantidad de canales promediados. Se rotula si sobresale más de **4 veces el ruido**. El ruido viene de que, al
   contar N rayos X, el azar es √N.
2. Si está, las demás líneas se rotulan cuando superan el fondo de la zona, también por 4 veces su ruido. Se les pide
   menos porque suelen caer al costado de otro pico.
3. Si la Kα pasa de 12 keV puede faltar, por el voltaje o el detector: se prueba con la Lα, y después con la M.

Ancho que se supone para un pico, en eV: `√(133² + 2500 · (E − 5,895))`, con E en keV (un detector de 133 eV en el
manganeso).

Las L de elementos casi juntas van en un rótulo («Fe/Co L»). Si dos se pisan, queda el de la línea más fuerte. Los
elementos sin un pico claro se avisan; eso no prueba que no estén.

**Un pico puede coincidir con la energía de un elemento y ser de otro**: el rótulo no lo identifica.

## 4. Cuantificación

La tabla es la del programa del equipo (EDAX), **sin recalcular**.

    % atómico = (% en peso / M) / Σ (% en peso / M) · 100        M: masa atómica

**Relación atómica** (opcional): compara solo los elementos elegidos.

    parte de cada uno = 100 · % atómico / suma de los % atómicos elegidos

---

## Qué hace cada función

Entre paréntesis, los datos que recibe. Las que empiezan con `_` son pasos internos de otra. «Datos» es un
conjunto de valores con nombre, no un cálculo. El código de las que calculan también se puede ver
desde el programa, en **¿Cómo se hizo?**.

### `eds_core.py`

Lectura del EDS y armado de la figura TEM + EDS (funciones puras, sin ventana).

| Función | Qué hace |
|---|---|
| `Espectro` (datos) | Un espectro EDS. |
| `Cuantificacion` (datos) | La tabla de composición del equipo. |
| `_leer_spc(ruta)` | Espectro .spc de EDAX (binario). |
| `_numeros(linea)` | Números de una línea de texto, o None si no los tiene. |
| `_leer_texto(ruta)` | Dos columnas: canal o energía, y cuentas. Lo que no sea un par de números se saltea. |
| `leer_espectro(ruta)` | Abre un .spc o un archivo de texto. |
| `leer_cuantificacion(ruta)` | Tabla «Element Weight % Atomic %» del .txt de EDAX. |
| `Contenido` (datos) | Lo que se puede elegir de esta figura en particular. |
| `Estilo` (datos) | Aspecto, común a todas las figuras. |
| `energia(e)` | En keV. |
| `suavizar(cuentas, n)` | Promedio móvil de n canales (1 = sin suavizar). |
| `leer_elementos(texto)` | (elementos, lo que no se entendió) de un texto como «fe, co o». |
| `vista_inicial(e)` | Rango de energía que se muestra al abrir: hasta 10 keV. |
| `nota_de(c)` | Solo lo que dice el archivo: el método de cuantificación. |
| `relacion_atomica(c, elementos)` | Relación entre los % atómicos de esos elementos, llevada a 100. |
| `contenido_inicial(e, c, titulo)` | Punto de partida para un espectro recién abierto: solo datos de los archivos. |
| `acercar(lim, centro, factor, tope)` | Zoom horizontal alrededor de `centro`, sin salirse del espectro. |
| `correr(lim, paso, tope)` | Corre los límites sin cambiar el ancho ni salirse de [0, tope]. |
| `Rotulo` (datos) | Un rótulo: texto, energía y altura. |
| `ancho_pico(e)` | Ancho típico (keV, a media altura) de un pico en un detector de ~133 eV en el Mn. |
| `SobreCostados` (datos) | Cuánto se destaca una línea de sus dos costados, en cuentas por canal. |
| `_media(E, cuentas, a, b)` | (promedio de las cuentas entre a y b keV, cantidad de canales). |
| `medir_sobre_costados(E, cuentas, e)` | Promedio en el centro de la línea (± un cuarto de su ancho) y a un ancho a cada lado. |
| `supera_fondo(E, cuentas, e)` | True si la línea supera el fondo de la zona. |
| `lineas_visibles(E, cuentas, elemento)` | {línea: energía} de un elemento que se distinguen en el espectro. |
| `rotulos(esp, c, lo, hi, solo_visibles)` | Rótulos que entran entre lo y hi keV, sin que se pisen. |
| `sin_pico(esp, elementos)` | Elementos pedidos que no tienen ningún pico claro. |
| `Dibujo` (datos) | Lo que la ventana necesita para responder al mouse. |
| `_curva(ax, E, y, lo, hi, est)` | Dibuja el espectro entre dos energías. |
| `_rotular(ax, lista, alto_pt, fuente, maximo, alto)` | Fija la escala vertical y escribe los rótulos. |
| `_lugar_libre(ax, E, y, lista, alto_pt, fuente, margen, ancho)` | Posición horizontal donde el inset tapa menos. |
| `dibujar_espectro(fig, marco, esp, c, est)` | El espectro y su inset, en el marco (x, y, ancho, alto) de la figura. |
| `dibujar(fig, img, esp, cuant, c, est, limites)` | Arma la figura completa. Las medidas salen del tamaño de las letras. |
| `imagen_reducida(img, ancho, alto)` | Copia con los píxeles justos para verla en ese tamaño (vista previa más rápida). |

### `imagen.py`

Lectura de imágenes de microscopía, barra de escala y huella del archivo.

| Función | Qué hace |
|---|---|
| `Imagen` (datos) | Imagen cargada: datos 2D y tamaño de píxel. |
| `_leer_dm(ruta)` | Lee un .dm3/.dm4 y su tamaño de píxel (pasado a nm si se puede). |
| `_leer_raster(ruta)` | Lee un .tif/.png/... en escala de grises, con su calibración si la trae. |
| `_a_nm(valor, unidad)` | Pasa una longitud a nm; None si la unidad no se reconoce. |
| `calibracion_tiff(ruta)` | Tamaño de píxel en nm leído del TIFF, o None si no lo trae. |
| `a_2d(datos)` | Devuelve un array 2D: si es una pila, toma el primer cuadro. |
| `cargar_imagen(ruta)` | Carga una imagen de microscopía con su calibración, si la tiene. |
| `limites_contraste(datos, percentiles)` | Valores (vmin, vmax) para mostrar una imagen con buen contraste. |
| `_contorno(ancho)` | Borde negro para que un texto o una línea blanca se vean sobre la imagen. |
| `largo_redondo(objetivo)` | Mayor valor 1, 2 o 5 x 10^n que no supera `objetivo`. |
| `dibujar_barra_escala(ax, img, tam)` | Barra de escala (nm o µm) abajo a la izquierda de la imagen original. |
| `huella(ruta)` | Tamaño y código SHA-1 de un archivo, para reconocerlo aunque se mueva. |
| `es_la_imagen(ruta, imagen)` | True si el archivo existe y es el mismo que se analizó. |
| `buscar_imagen(imagen, ruta_analisis)` | La imagen original: donde estaba, junto al análisis o una carpeta más arriba. |

### `lineas.py`

Energía (keV) de las líneas de rayos X de cada elemento: Kα1, Kβ1, Lα1, Lβ1 y Mα.

| Función | Qué hace |
|---|---|

### `metodologia.py`

Qué se hizo y cómo: explicación de cada paso de la figura, con los valores de este análisis.

| Función | Qué hace |
|---|---|
| `_n(x, cifras)` | Número con coma decimal y `cifras` significativas. |
| `_imagen(img, est)` | Escala, barra y contraste de la imagen TEM. |
| `_espectro(esp, c)` | De canales a energía, y el suavizado. |
| `_rotulado(solo_visibles)` | El criterio general para poner un rótulo. |
| `_principal(E, cuentas, elemento)` | (nombre, energía) de la línea que decide si el elemento se rotula. |
| `_elemento(esp, elemento, solo_visibles)` | La prueba de un elemento, con sus números. |
| `dibujar_elemento(fig, esp, elemento)` | El espectro alrededor de la línea principal, con las zonas que se promedian. |
| `_tabla(cuant)` | De dónde sale la tabla y cómo se relacionan sus dos columnas. |
| `_relacion(cuant, nota)` | La cuenta de cada relación atómica escrita en los comentarios. |
| `_relaciones(cuant, nota)` | Los elementos de cada relación atómica que sigue en los comentarios tal como se calculó. |
| `pasos_figura(img, esp, cuant, c, est)` | Los pasos de la figura, en orden. Vacío si no hay nada abierto. |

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

### `eds_gui.py`

Ventana para armar una figura con una imagen TEM y su EDS, cargados por separado.

| Función | Qué hace |
|---|---|
| `Ayuda` (clase) | Texto que aparece al dejar el mouse sobre un control. |
| `numero(texto, lo, hi)` | El número escrito, con coma o punto; None si no es válido. |
| `App` (clase) | La ventana principal. |
| `VentanaAspecto` (clase) | Edita el aspecto de la figura; los cambios se ven al instante. |
