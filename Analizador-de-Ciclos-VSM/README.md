# Analizador de ciclos VSM

Programa con ventana para ciclos de histéresis M(H) medidos con el VSM Lake Shore (software IDEAS).
Sirve para evaluar si un material es un **imán duro** o un **material blando**, en **polvo** o en
**pastilla**. Calcula sus propios parámetros y los compara con los que da el equipo, como control.

**Estado: prototipo** (18/12/2026). Lo pendiente de decidir está al final.

**Cómo se calcula cada cosa y qué hace cada función: [METODOS.md](METODOS.md).**

## Cómo abrirlo

Doble clic en `Abrir_VSM.bat`. La primera vez uv instala las librerías en
`%LOCALAPPDATA%\uv-envs\analizador-de-ciclos-vsm`. Desde una terminal, con esa ruta en
`UV_PROJECT_ENVIRONMENT`: `uv run vsm_gui.py archivo.dat` o `uv run vsm_gui.py analisis.anavsm`.

## Uso

1. **Inicio**: elegí **Polvo** o **Pastilla**. Cada elección abre su pestaña; podés tener las dos.
2. **Abrir mediciones (.dat / .txt)…**: una o varias. El `.dat` es el archivo madre: trae el Setup y los
   resultados del equipo. El `.txt` solo trae campo y momento.
3. **Datos de la muestra elegida** (a la izquierda):
   - **Masa (mg)**: la ingresa el usuario (el archivo del equipo no la trae). Sin masa, M queda en emu.
   - **Pastilla**: diámetro y espesor (mm) y dirección del campo: **Out of plane (OP)**, perpendicular a
     las caras; **In plane (IP)**, paralelo a las caras.
   - **Panel**: en qué panel se dibuja (también **Mover al panel** y el clic derecho en la lista).
     **Valor para comparar**: un número tuyo (temperatura del tratamiento, tiempo…) para graficar los
     parámetros contra él.
   - **Aplicar** (o Enter). En la pastilla, **Copiar a todas**: diámetro y espesor (no la masa).
4. **Datos de la medición**: Units, Setup y, plegado, el bloque Results del equipo (incluidos SFD1/2/3,
   dH1/2/3 y SStar).
5. **Sección**: **M(H)**, **B(H)** (solo pastilla) o **dM/dH**. Cada sección tiene sus pestañas; cada
   gráfico tiene su propio Aspecto, anotaciones y zoom:
   - M(H): **Ciclos** (todas las muestras, en los paneles elegidos). En la pastilla, la casilla **Graficar
     contra el campo aplicado (sin corregir)**.
   - B(H): **Ciclos** (B = H + 4πM contra el campo aplicado, que es el que mide el equipo) y la pestaña
     **B(H) y (BH)máx**.
   - dM/dH: **Derivadas** (con la ventana y el grado del suavizado y la casilla **M(H) arriba**: cada M(H)
     pegado sobre su dM/dH, mismo eje H), **d²M/dH²** y, en la pastilla, **Derivadas de B** (dB/dH).
     **Corregir la deriva en el tiempo** (apagada): resta una deriva lineal en el tiempo para que el final
     del ciclo coincida con el principio; vale para todo el análisis. El diagnóstico (apertura del ciclo en
     cada punta) está en «Campo de irreversibilidad».
   - Pestañas de indicadores de M(H), de la muestra elegida en la lista: **Mr y Hci** (con S\*, ΔH₃ y
     SFD3), **Alto campo** (M(Hmáx), contribución lineal y ley de aproximación), **Campo de
     irreversibilidad**, **Área del ciclo**,
     **Susceptibilidad inicial**. Cada una tiene su gráfico, los
     ajustes de su cálculo (se aplican al cambiarlos y valen para todas las muestras de la pestaña), los
     resultados y el método.
   - Pestañas de indicadores de dM/dH: **dM/dH** y, en la pastilla, **dB/dH** (lo mismo con B), con las dos ramas: pico, ancho a media altura medido
     desde 0 y desde la base del pico (los dos, y cada uno dividido por Hci), cantidad de picos y dónde están.
     Ajustes: suavizado, campo máximo usado y prominencia mínima de un pico. **Ajuste del pico** optativo
     (gaussiana, lorentziana, pseudo-Voigt o log-normal) a la dM/dH de los datos, con sus parámetros ± error
     y el residuo.
   - En Derivadas y en la pestaña dM/dH, **Aspecto…** tiene dos grupos más: **dM/dH de los datos** y
     **dM/dH suavizada**, cada uno con Mostrar, color, tipo de línea («sin línea»: solo símbolos), grosor,
     símbolo y tamaño.
   - Todas las pestañas tienen la misma barra, arriba del gráfico, y cada botón actúa solo sobre esa
     pestaña (el aspecto de una no cambia el de otra; todas empiezan con los mismos valores):
     - **Aspecto…**: letras, marcas, marco, intervalo entre marcas, títulos de los ejes, leyenda,
       relación alto/ancho y tamaño de la imagen guardada. En «Ciclos», además, líneas, símbolos,
       estilo de cada rama y filas y columnas de paneles; en los indicadores, el color de cada elemento.
     - **Anotaciones…**: texto, flechas, rectángulos, elipses y líneas.
     - **Guardar gráfico…**: PNG con lo que se ve (con zoom, esa zona) y tabla optativa debajo: en
       «Ciclos», los parámetros elegidos de todas las muestras; en un indicador, sus resultados.
   - El gráfico se ve con el tamaño de la imagen guardada; **Escala de visualización** elige cómo se
     muestra en pantalla.
   - Rueda: zoom en los dos ejes. Ctrl + rueda: solo vertical. Mayús + rueda: solo horizontal.
     Arrastrar: mover. Doble clic: vista completa de ese panel.
6. **Resultados**:
   - **¿Cómo se hizo?**: cada paso con los valores de la muestra elegida, su gráfico y links al código.
   - **Exportar (carpeta)…**: `parametros.csv`, los datos corregidos de cada muestra, los gráficos y
     `metodologia.txt`.
   - **Figura combinada…**: elegís paneles de cualquier gráfico o sección (por ejemplo
     Ciclos M(H) panel 1, Ciclos B(H) panel 1, Derivadas panel 1, la pestaña dM/dH), los ordenás y elegís filas ×
     columnas y resolución. Cada panel conserva el aspecto, las anotaciones y el zoom de su ventana. Letras
     (a), (b)… optativas. Se guarda en .png, .tif o .pdf.
7. **Otras comparaciones**: tabla con todos los parámetros de todas las muestras abiertas y un gráfico que
   se actualiza al elegir:
   - **Eje horizontal**: orden de las muestras, el **Valor para comparar** de cada muestra (su nombre, que
     es el título del eje, se escribe en **Nombre del valor para comparar**) u otro parámetro.
   - **Eje vertical**: uno o más parámetros (Ctrl + clic), uno por panel. Polvo y pastilla son series
     distintas (colores).
   - **Dos parámetros por panel**: el segundo va en el eje vertical derecho.
   - **Barras de error de H_irr**: entre H_irr con la tolerancia al doble y a la mitad.
   - **Segundo eje horizontal (arriba)**: título y conversión x' = a·x + b (por ejemplo K = °C + 273,15).
   - La misma barra que las otras pestañas: **Aspecto…**, **Anotaciones…**, **Guardar gráfico…**.
     **Guardar datos del gráfico (CSV)…**: lo graficado. **Guardar tabla completa (CSV)…**: todo.
8. **Guardar análisis** (Ctrl+S): una carpeta de análisis con el `.anavsm` (todo lo cargado, incluidas
    copias de los archivos medidos, para retomarlo con **Abrir análisis…**) y una carpeta por muestra, con
    el nombre del archivo medido:
    - `parametros.csv`: los parámetros de Ciclos y los resultados de cada pestaña de indicador.
    - `ciclo.csv`: cada punto con su tramo, H aplicado, H usado, M corregida y B (pastilla).
    - `dMdH_descendente.csv`, `dMdH_ascendente.csv`: dM/dH cruda y suavizada, y d²M/dH².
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
| M a campo máximo, M(Hmáx) | ✓ | ✓ |
| Mr, Hci (M = 0), Mr/M(Hmáx), corrimientos del ciclo | ✓ | ✓ |
| Campo de irreversibilidad | ✓ | ✓ |
| S\*, dH3/SFD3, pendiente en Hci | ✓ | ✓ |
| dM/dH: pico, ancho a media altura (desde 0 y desde la base), ancho/Hci, cantidad de picos | ✓ | ✓ |
| Área del ciclo (total y por cuadrante) | ✓ | ✓ |
| Susceptibilidad inicial, con M₀, H₀ y M₀/Mr | ✓ | ✓ |
| Ley de aproximación a la saturación (dos modelos) | ✓ | ✓ |
| Factor desmagnetizante, campo interno, B, Hc (B = 0), (BH)máx, densidad | — | ✓ |

## Control hecho contra el equipo al programarlo (10 archivos de prueba, sin correcciones)

El programa ya no hace esta comparación: los resultados del equipo quedan en `metadatos.txt` de cada muestra.

Coinciden en menos de 0,5 % (casi siempre menos de 0,2 %): Hci, Mr, M(Hmáx), Mr/M(Hmáx), dH3, área
total y por cuadrante. InitialSlope: exacto (es la pendiente entre los dos primeros puntos). SlopeAtHc
difiere 1–20 % y por eso S\* difiere más (no se sabe cómo calcula la pendiente el equipo). SFD3 difiere
cuando S\* o dH3 difieren.

## Pendiente (a decidir con el usuario)

- Método del suavizado de dM/dH (hoy Savitzky–Golay de 11 puntos, con la curva cruda siempre a la vista).
- Factor desmagnetizante del cilindro: verificar la aproximación con una referencia.
- Puntos de cada recta local (hoy 6) y umbral del campo de irreversibilidad (hoy 1 %).
- Ajuste opcional de picos de dM/dH (sin función elegida).
