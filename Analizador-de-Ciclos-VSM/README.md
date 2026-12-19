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
   - **Ms teórica (emu/g)**: para comparar con M(Hmáx), que es lo que hoy se usa como Ms.
   - **Panel**: en qué panel se dibuja (también **Mover al panel** y el clic derecho en la lista).
     **Valor para comparar**: un número tuyo (temperatura del tratamiento, tiempo…) para graficar los
     parámetros contra él.
   - **Aplicar** (o Enter). **Copiar a todas**: diámetro, espesor y Ms teórica (no la masa).
4. **Datos de la medición**: Units, Setup y, plegado, el bloque Results del equipo (incluidos SFD1/2/3,
   dH1/2/3 y SStar).
5. **Sección**: **M(H)** o **dM/dH**. Cada sección tiene sus pestañas:
   - **Ciclos** (o **Derivadas**): todas las muestras, en los paneles elegidos. En la pastilla, la casilla
     **Graficar contra el campo aplicado (sin corregir)**. En dM/dH, la ventana y el grado del suavizado.
   - Pestañas de indicadores de M(H), de la muestra elegida en la lista: **Mr y Hci** (con S\*, ΔH₃ y
     SFD3), **Alto campo** (M(Hmáx), contribución lineal y ley de aproximación), **Campo de
     irreversibilidad**, **Área del ciclo**,
     **Susceptibilidad inicial** y, en la pastilla, **B(H) y (BH)máx**. Cada una tiene su gráfico, los
     ajustes de su cálculo (se aplican al cambiarlos y valen para todas las muestras de la pestaña), los
     resultados y el método. **Colores…**: color de cada curva del gráfico de esa pestaña.
   - Rueda: zoom en los dos ejes. Ctrl + rueda: solo vertical. Mayús + rueda: solo horizontal.
     Arrastrar: mover. Doble clic: vista completa de ese panel.
6. **Gráfico**: **Aspecto…** (letras, líneas, símbolos, estilo de cada rama, filas y columnas de paneles,
   ejes comunes, intervalo entre marcas, relación alto/ancho, tamaño de la imagen guardada),
   **Anotaciones…** y **Guardar gráfico…** (con tabla de parámetros optativa).
7. **Resultados**:
   - **¿Cómo se hizo?**: cada paso con los valores de la muestra elegida, su gráfico y links al código.
   - **Exportar (carpeta)…**: `parametros.csv`, los datos corregidos de cada muestra, el gráfico y
     `metodologia.txt`.
8. **Comparar muestras**: tabla con todos los parámetros de todas las muestras abiertas. Elegí el eje
   horizontal (orden de las muestras, tu valor propio u otro parámetro) y uno o más parámetros
   verticales (uno por panel). **Exportar tabla (CSV)…**.
9. **Guardar análisis** (Ctrl+S): un `.anavsm` con todo (incluidas copias de los archivos medidos), para
    retomarlo con **Abrir análisis…**.

## Qué calcula

| Parámetro | Polvo | Pastilla |
|---|---|---|
| M a campo máximo, M(Hmáx), y M(Hmáx)/Ms teórica | ✓ | ✓ |
| Mr, Hci (M = 0), Mr/M(Hmáx), corrimientos del ciclo | ✓ | ✓ |
| Campo de irreversibilidad | ✓ | ✓ |
| S\*, dH3/SFD3, pendiente en Hci | ✓ | ✓ |
| dM/dH: pico, ancho a media altura, ancho/Hci, cantidad de picos | ✓ | ✓ |
| Área del ciclo (total y por cuadrante) | ✓ | ✓ |
| Susceptibilidad inicial, con M₀, H₀ y M₀/Mr | ✓ | ✓ |
| Ley de aproximación a la saturación (dos modelos) | ✓ | ✓ |
| Factor desmagnetizante, campo interno, B, Hc (B = 0), (BH)máx, densidad | — | ✓ |

## Control contra el equipo (10 archivos de prueba, sin correcciones)

Coinciden en menos de 0,5 % (casi siempre menos de 0,2 %): Hci, Mr, M(Hmáx), Mr/M(Hmáx), dH3, área
total y por cuadrante. InitialSlope: exacto (es la pendiente entre los dos primeros puntos). SlopeAtHc
difiere 1–20 % y por eso S\* difiere más (no se sabe cómo calcula la pendiente el equipo). SFD3 difiere
cuando S\* o dH3 difieren.

## Pendiente (a decidir con el usuario)

- Método del suavizado de dM/dH (hoy Savitzky–Golay de 11 puntos, con la curva cruda siempre a la vista).
- Factor desmagnetizante del cilindro: verificar la aproximación con una referencia.
- Puntos de cada recta local (hoy 6) y umbral del campo de irreversibilidad (hoy 1 %).
- Ajuste opcional de picos de dM/dH (sin función elegida).
