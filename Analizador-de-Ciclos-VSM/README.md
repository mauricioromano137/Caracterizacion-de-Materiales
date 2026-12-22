# Analizador de ciclos VSM

Programa con ventana para ciclos de histéresis M(H) medidos con el VSM Lake Shore (software IDEAS).
Sirve para evaluar si un material es un **imán duro** o un **material blando**, en **polvo** o en
**pastilla**.

**Estado: en uso y revisión** (22/12/2026). Lo pendiente está al final.

**Cómo se calcula cada cosa y qué hace cada función: [METODOS.md](METODOS.md).**

## Cómo abrirlo

Doble clic en `Abrir_VSM.bat`. La primera vez uv instala las librerías en
`%LOCALAPPDATA%\uv-envs\analizador-de-ciclos-vsm`. Desde una terminal, con esa ruta en
`UV_PROJECT_ENVIRONMENT`: `uv run vsm_gui.py archivo.dat` o `uv run vsm_gui.py analisis.anavsm`.

## Uso

Cada `.png` guardado lleva adentro sus metadatos: qué gráfico es, la fecha y, de cada muestra, el nombre del archivo,
la masa y las dimensiones, los parámetros calculados y los ajustes del cálculo. Para leerlos, o para ver los de una
medición sin analizarla: [Extractor-de-Metadatos](../Extractor-de-Metadatos/README.md).

1. **Inicio**: elegí **Polvo** o **Pastilla**. Cada elección abre su pestaña; podés tener las dos.
2. **Abrir mediciones (.dat / .txt)…**: una o varias. El `.dat` es el archivo madre: trae el Setup y los
   resultados del equipo. El `.txt` solo trae campo y momento.
3. **Datos de la muestra elegida** (a la izquierda):
   - **Masa (mg)**: la ingresa el usuario. Sin masa, M queda en emu.
   - **Pastilla**: diámetro y espesor (mm) y dirección del campo: **Out of plane (OP)**, perpendicular a
     las caras; **In plane (IP)**, paralelo a las caras.
   - **Panel**: en qué panel se dibuja (también **Mover al panel** y el clic derecho en la lista).
     **Valor para comparar**: valor numérico de cada muestra (temperatura del tratamiento, tiempo…) para graficar los
     parámetros contra él.
   - **Aplicar** (o Enter). En la pastilla, **Copiar a todas**: diámetro y espesor (no la masa).
4. **Datos de la medición**: Units, Setup y, plegado, el bloque Results del equipo (incluidos SFD1/2/3,
   dH1/2/3 y SStar).
5. **Sección**: **M(H)**, **B(H)** (solo pastilla) o **dM/dH**. H es siempre el campo aplicado. Cada sección tiene sus pestañas; cada
   gráfico tiene su propio Aspecto, anotaciones y zoom:
   - M(H): **Ciclos** (todas las muestras, en los paneles elegidos).
     **Corregir la deriva en el tiempo** (apagada): resta una deriva lineal en el tiempo para que el final
     del ciclo coincida con el principio; vale para todo el análisis. El diagnóstico (apertura del ciclo en
     cada punta) está en «Campo de irreversibilidad».
   - B(H): **Ciclos** (B = H + 4πM contra H) y la pestaña
     **B(H) y (BH)_máx**.
   - dM/dH: **Derivadas**, **d²M/dH²** y, en la pastilla, **Derivadas de B** (dB/dH). Las tres tienen abajo la
     ventana y el grado del suavizado (un solo valor: al cambiarlo en una, cambia en todas). **Mostrar M(H)**, en
     Derivadas, y **Mostrar B(H)**, en Derivadas de B, ponen esa curva sobre cada panel, con el mismo eje H.
   - Pestañas de indicadores de M(H), de la muestra elegida en la lista: **Remanencia y coercitividad** (con S\*, ΔH₃ y
     SFD3), **Alto campo** (M(H_máx), contribución lineal y ley de aproximación), **Campo de
     irreversibilidad**, **Área del ciclo**,
     **Susceptibilidad inicial**. Cada una tiene su gráfico, los
     ajustes de su cálculo (se aplican al cambiarlos y valen para todas las muestras de la pestaña), los
     resultados y el método.
   - Pestañas de indicadores de dM/dH: **dM/dH** y, en la pastilla, **dB/dH** (lo mismo con B, sin el ancho desde 0), con las dos ramas: pico, ancho a media altura medido
     desde 0 y desde la base del pico (los dos, y cada uno dividido por H_ci), cantidad de picos y dónde están.
     Ajustes: suavizado, campo máximo usado y prominencia mínima de un pico. **Ajuste del pico** optativo
     (gaussiana, lorentziana, pseudo-Voigt o log-normal) a la dM/dH de los datos, con sus parámetros ± error
     y el residuo.
   - En Derivadas y en la pestaña dM/dH, **Aspecto…** tiene dos grupos más: **dM/dH de los datos** y
     **dM/dH suavizada**, cada uno con Mostrar, color, tipo de línea («sin línea»: solo símbolos), grosor,
     símbolo y tamaño.
   - Todas las pestañas tienen la misma barra, arriba del gráfico, y cada botón actúa solo sobre esa
     pestaña (el aspecto de una no cambia el de otra; todas empiezan con los mismos valores):
     - **Aspecto…**: letras, marcas, marco, intervalo entre marcas, títulos de los ejes, **rango de los ejes**, leyenda,
       relación alto/ancho y tamaño de la imagen guardada. En «Ciclos», además, líneas, símbolos,
       estilo de cada rama y filas y columnas de paneles; en los indicadores, el color de
       cada elemento y **Mostrar el nombre de la muestra** (arriba del gráfico).
     - **Rango de los ejes** (en Aspecto…): mínimo y máximo de cada eje; vacío = automático. Es la vista completa
       del gráfico: el doble clic vuelve a él y se guarda con el análisis. El horizontal vale para todos los paneles de
       la pestaña; el vertical, para los que muestran la misma magnitud que el primero.
     - **Anotaciones…**: texto, flechas, rectángulos, elipses y líneas.
     - **Guardar gráfico…**: guarda un `.png` y, con el mismo nombre, un `.pdf` vectorial para LaTeX
       (`\includegraphics{nombre.pdf}`; sin `width` mantiene el tamaño en cm y de las letras elegido en Aspecto).
       Los dos con lo que se ve (con zoom, esa zona) y tabla optativa debajo: en
       «Ciclos», los parámetros elegidos de todas las muestras; en un indicador, sus resultados.
   - El gráfico se ve con el tamaño de la imagen guardada; **Escala de visualización** elige cómo se
     muestra en pantalla.
   - Rueda: zoom en los dos ejes. Ctrl + rueda: solo vertical. Mayús + rueda: solo horizontal.
     Arrastrar: mover. Doble clic: vista completa de ese panel.
6. **Resultados**:
   - **¿Cómo se hizo?**: cada paso con los valores de la muestra elegida, su gráfico y links al código.
   - **Figura combinada…**: elegís paneles de cualquier gráfico o sección (por ejemplo
     Ciclos M(H) panel 1, Ciclos B(H) panel 1, Derivadas panel 1, la pestaña dM/dH), los ordenás y elegís filas ×
     columnas y resolución. Cada panel conserva el aspecto, las anotaciones y el zoom de su ventana. Los indicadores se ofrecen
     para cada muestra; el zoom se aplica a la que se ve en la pestaña. Letras
     (a), (b)… optativas. Se guarda en .png o .tif.
7. **Otras comparaciones**: tabla con todos los parámetros de todas las muestras abiertas y un gráfico que
   se actualiza al elegir:
   - **Eje horizontal**: orden de las muestras, el **Valor para comparar** de cada muestra (su nombre, que
     es el título del eje, se escribe en **Nombre del valor para comparar**) u otro parámetro.
   - **Eje vertical**: uno o más parámetros (Ctrl + clic), uno por panel. Polvo y pastilla son series
     distintas (colores).
   - **Dos parámetros por panel**: el segundo va en el eje vertical derecho.
   - **Barras de error del campo de irreversibilidad**: entre H_irr con la tolerancia al doble y a la mitad. Una flecha indica
     el lado que no se pudo calcular (celda vacía en el `.csv`).
   - **Segundo eje horizontal (arriba)**: título y conversión x' = a·x + b (por ejemplo K = °C + 273,15).
   - La misma barra que las otras pestañas: **Aspecto…**, **Anotaciones…**, **Guardar gráfico…**.
     **Guardar datos del gráfico (CSV)…**: lo graficado. **Guardar tabla completa (CSV)…**: todo.
8. **Guardar análisis** (Ctrl+S): una carpeta de análisis con el `.anavsm` (todo lo cargado, incluidas
    copias de los archivos medidos, para retomarlo con **Abrir análisis…**) y una carpeta por muestra, con
    el nombre del archivo medido:
    - `parametros.csv`: los parámetros de Ciclos y los resultados de cada pestaña de indicador.
    - `ciclo.csv`: cada punto con su tramo, H, M corregida y B (pastilla).
    - `dMdH_descendente.csv`, `dMdH_ascendente.csv`: dM/dH de los datos y suavizada, y d²M/dH².
    - `dBdH_descendente.csv`, `dBdH_ascendente.csv` (pastilla con diámetro y espesor): dB/dH de los datos y suavizada.
    - `ajuste_pico_dMdH_….csv` y `ajuste_pico_dBdH_….csv`, uno por rama, si hay una función elegida en «Ajuste del
      pico»: puntos ajustados, función y residuo.
    - `irreversibilidad_deltaM.csv`, `irreversibilidad_pendientes.csv`: ΔM(H) y la diferencia de pendientes.
    - `alto_campo_modelo_A.csv`, `alto_campo_modelo_B.csv`: puntos ajustados, modelo y residuo.
    - `metodologia.txt`: el «¿Cómo se hizo?» de la muestra y de cada pestaña.
    - `metadatos.txt`: lo que trae el archivo medido además de la curva (Units, Setup y los Results del
      equipo), una línea «clave = valor» por dato.

    Los `.csv` van con coma como separador y punto decimal (Origin, Python). Las carpetas de las muestras
    se vuelven a escribir en cada guardado.

## Qué calcula

| Parámetro | Polvo | Pastilla |
|---|---|---|
| M a campo máximo, M(H_máx) | ✓ | ✓ |
| M_r, H_ci (M = 0), M_r/M(H_máx), corrimientos del ciclo | ✓ | ✓ |
| Campo de irreversibilidad | ✓ | ✓ |
| S\*, ΔH₃/SFD3, pendiente en H_ci | ✓ | ✓ |
| dM/dH: pico, ancho a media altura (desde 0 y desde la base), ancho/H_ci, cantidad de picos | ✓ | ✓ |
| Área del ciclo (total y por cuadrante) | ✓ | ✓ |
| Susceptibilidad inicial, con M₀, H₀ y M₀/M_r | ✓ | ✓ |
| Ley de aproximación a la saturación (dos modelos) | ✓ | ✓ |
| Factor desmagnetizante, B, Hc (B = 0), (BH)_máx, densidad | — | ✓ |

## Pendiente

- Factor desmagnetizante del cilindro: verificar la fórmula con una referencia.
- Campo desmagnetizante: estimación aparte de los datos medidos.
- M(T): sección propia.
