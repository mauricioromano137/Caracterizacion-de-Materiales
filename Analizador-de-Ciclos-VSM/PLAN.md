# Plan: Analizador de Ciclos VSM (ciclos de histéresis M(H))

**Plan original.** Lo vigente está en `README.md` (uso) y `METODOS.md` (cálculo).

Estado: **prototipo armado** (18/12/2026) con las etapas 1 a 6 juntas, para revisar. Uso: `README.md`;
cálculo: `METODOS.md`. Lo que sigue abierto está al final del README.

> Decidido el 18/12 (cambia lo de abajo): polvo/pastilla los elige el usuario con botones y cada uno abre
> su pestaña. Paneles libres: todas en uno, una por panel o un número de panel por muestra. Pestaña
> «Comparar muestras» (hoy «Otras comparaciones»): parámetros contra el orden, contra otro parámetro o contra un valor propio de cada
> muestra. Ms: se usa **M(Hmáx)** (hoy, M a 1 T). (La «Ms teórica» se sacó el 21/12.)
> Densidad teórica del polvo: **no** (difícil de asignar; un polvo prensado no llega): sin (BH)máx en
> polvo. Nuevo parámetro: **campo de irreversibilidad**.

## Objetivo

Evaluar cada síntesis como **imán duro** o **material blando** a partir del ciclo M(H) del VSM (Lake
Shore 7400, software IDEAS). Dos modos:

- **Polvo**: emu/g, Ms, Mr, Hci, Mr/Ms, y lo que sale del ciclo (ver abajo). (BH)max solo como
  **estimación** con densidad teórica.
- **Pastilla**: además diámetro, espesor y dirección (IP/OP) → volumen (emu/cm³), corrección del campo
  por el factor desmagnetizante, B = H + 4πM, Hc (B = 0) y (BH)max.

Cada modo muestra solo lo que tiene sentido para esa forma; lo que no aplica, no aparece.

## Forma de trabajo

- Estilo funcional: cálculo puro en `vsm_core.py`; la ventana en `vsm_gui.py`.
- Sin cajas negras: cada símbolo nombrado; pantalla «¿Cómo se hizo?» (`metodologia.py` +
  `pantalla_como.py`), `README.md` (uso) y `METODOS.md` (cálculo y tabla «Qué hace cada función»).
- Antes de programar cada cálculo numérico (suavizado, ajustes, extrapolación) se discute el método.
- Pruebas sobre copias en una carpeta temporal.
- Funciones **propias** para todo; los «Results» del equipo se muestran como metadata y sirven de
  **control** (no siempre van a estar).

## Archivos

| Archivo | Contenido |
|---|---|
| `vsm_core.py` | lectura, masa, correcciones, parámetros, derivada, áreas, ajustes, figuras, CSV |
| `vsm_gui.py` | ventana tk |
| `metodologia.py`, `pantalla_como.py`, `guardado.py` | como en los otros programas (los dos últimos, iguales) |
| `Abrir_VSM.bat` | lanzador uv (entorno en `%LOCALAPPDATA%\uv-envs\analizador-de-ciclos-vsm`) |
| `README.md`, `METODOS.md` | uso; cálculo |

Librerías: numpy, scipy, matplotlib, tkinter. Análisis guardado: `.anavsm`; carpeta de salida `_VSM`.

---

## Datos de entrada (lo que traen los archivos)

Por medición hay `.txt` (cabecera + Field (G), Moment (emu)), `.dat` (archivo madre) y `.oc2` (binario
del gráfico; no se usa). Se lee el `.dat`; el `.txt` como alternativa.

**`.dat`** (texto, `Version 1.25`):
- **Units**: `System CGS`, `MomentUnit emu`, `AppliedFieldUnit G` (en CGS, G = Oe para H aplicado).
- **Setup**: `Experiment FullLoop`, `MaxField`, `FieldIncrement`, `Points`, `RampRate`, `AverageTime`,
  `SaturationField`, vértices del ciclo (`VertexPts` 0/400/1200/2000, `VertexField` 0/+10000/−10000/+10000).
  O sea: primer tramo 0 → +Hmax, rama descendente, rama ascendente.
- **Datos**: bloques de `DataPoints` valores: `MomentX Data`, `MomentY Data`, `Field Data`, `Time Data`,
  `Temperature Data`, `Angle Data`, `Bx Data`, `Hint Data`, `Torque Data`.
- **Results** (calculados por IDEAS): ver tabla de verificación abajo. `Mass`, `Volume`, `Density`,
  `Demagnetization` vacíos; `LinearBackgroundCorrection Off`; `BHMax`, `BCoercivity`… = 0.

**Masa**: solo en el nombre. Formatos vistos: `4p8mg`, `_7p0mg_`, `4p8mgMdeH…` (sin separador),
`9p8m` (sin la g); las pastillas `P4_…_IP/OP` no la tienen. Se lee con una expresión `(\d+)p(\d+)\s*mg?`,
se muestra y se puede corregir. Sin masa: todo queda en emu.

**Metadata**: panel como en el DRX con Units, Setup y Results.

## Verificación de los «Results» del equipo (hecha sobre copias de 3 `.dat`)

| Equipo | Definición | Coincide |
|---|---|---|
| `TotalArea` | área encerrada por el ciclo, ∮H dM (emu·Oe = erg) | 0,002 % |
| `AreaFirstQuad`… | parte del área encerrada en cada cuadrante | ~1 % (falta interpolar los cruces con los ejes) |
| `SStar` | S\* = 1 − Mr / (Hc · SlopeAtHc) | exacto |
| `dH3`, `SFD3` | dH3 = H(+Mr/2) − H(−Mr/2) en la rama descendente; SFD3 = 1 − dH3/Hc | exacto |
| `SFD1` | 1 − dH1/Hc | exacto, pero **no se sabe qué es dH1** (≈ Hc/2) |
| `SFD2` | dH2/Hc | exacto, pero **no se sabe qué es dH2** (errático: 113, 8, 4,5 Oe) |
| `InitialSlope` | (M₁ − M₀)/(H₁ − H₀): pendiente entre los 2 primeros puntos | exacto |
| `Magnetization` | M a campo máximo (no extrapolada) | sin verificar |
| `Coercivity`, `Retentivity`, `Squareness` | Hci, Mr, Mr/Ms | sin verificar (etapa 2) |

No hay manual del software IDEAS (el `7400_v2-5.pdf` es el del equipo). Ojo: SFD1/SFD3 son «1 − ancho/Hc»:
**alto = inversión abrupta**, al revés que un ΔH/Hc.

---

## Etapa 1: leer, mostrar, graficar

- Lector del `.dat` (bloques y Results) y del `.txt`.
- Masa del nombre, editable; modo polvo/pastilla.
- Gráfico M(H) en emu, emu/g o emu/cm³; tramos (inicial, descendente, ascendente) distinguibles.
- Gráficos con la misma estructura de los otros programas: control de estética, zoom manual y relación
  de aspecto. Individual o varios superpuestos.
- Exportar CSV.

## Etapa 2: parámetros básicos

- **Hci**: H donde M = 0 en cada rama; Hci = promedio de |H₊| y |H₋|; se informa también el corrimiento
  (H₊ + H₋)/2.
- **Mr**: M en H = 0 en cada rama; promedio de |M₊| y |M₋|.
- **Ms**: a decidir. Opciones: M a campo máximo (como el equipo); ordenada al origen del ajuste lineal de
  alto campo; extrapolada con la ley de aproximación (etapa 6).
- **Corrección de pendiente de alto campo** (opcional): ajuste lineal M = Ms + χ_hf·H en |H| > H_corte en
  las dos ramas; se resta χ_hf·H. Se muestra la recta y el rango.
- **Método para los cruces**: ajuste local de pocos puntos (N elegible) alrededor de cada cruce, **sin
  suavizar** el ciclo entero. A comparar en pruebas con interpolación lineal entre los dos puntos vecinos.
- **Mr/Ms** con las referencias de Stoner–Wohlfarth (partículas monodominio, sin interacción, ejes al
  azar): 0,5 uniaxial; ≈ 0,83 cúbica K₁ > 0; ≈ 0,87 cúbica K₁ < 0. Aclarando qué Ms se usó.
- Comparación lado a lado con los Results del equipo.

## Etapa 3: modo pastilla

- Entradas: diámetro d, espesor t, dirección IP/OP, masa.
- Volumen V = π(d/2)²t; M en emu/cm³ = momento / V.
- Factor desmagnetizante del cilindro (aproximación del notebook `PoderMagnetico_02`):
  N_OP = 1 − α/√(α² + 1), con α = t/d (alto / diámetro); N_IP = (1 − N_OP)/2. **A verificar** con una
  referencia (p. ej. Chen, Brug y Goldfarb 1991, factores para cilindros) antes de programar: la
  aproximación supone magnetización uniforme.
- Todo se grafica y se calcula con el campo aplicado H. El campo desmagnetizante (4π·N·M) se estima aparte,
  más adelante.
- B = H + 4πM (G); **Hc** donde B = 0; **(BH)max** = máximo de −B·H en el 2.º cuadrante (MGOe).
- Polvo: (BH)max solo como estimación, con M_vol = σ·ρ_teórica (ρ de la fase; podría salir de un `.cif`
  de la base de fases).
- Errores del notebook ya avisados: `mu_0 = 4π·10e-7` (va 1e-7), `nfactor *= 4+np.pi` (va 4*np.pi),
  arctan vs tanh, «r = 2a, t = 2c», «N_c = (1 = 2N_a)».

## Etapa 4: distribución de campos de inversión (dM/dH) — el principal de los extra

- Derivada numérica de cada rama. Gráfico de dM/dH con la curva cruda y, si se elige, la suavizada
  (método a decidir con pruebas sobre ciclos simulados, como se hizo con los picos del DRX; candidato:
  Savitzky–Golay, con ventana visible).
- Medir directo: posición del pico, FWHM, ΔH/Hc. Dos picos o un hombro → dos fases desacopladas.
- El "piso" lejos del pico ≈ susceptibilidad reversible (estimación gruesa).
- Ajuste de picos: **solo opcional**, y con una función elegida con referencia concreta.

## Etapa 5: otros indicadores del ciclo (cada uno en su botón, con gráfico y números)

Nombres claros en los botones, por ejemplo:
- «Qué tan abrupta es la inversión en Hc (S\*)»: dibuja la tangente en Hc y la recta (0, Mr)–(−Hc, 0).
- «Campo para invertir de +Mr/2 a −Mr/2 (dH3, SFD3)»: marca los dos puntos.
- «Área del ciclo (pérdida por histéresis)»: ∮H dM por trapecio, total y por cuadrante (interpolando los
  cruces). Unidades erg/g o erg/cm³. Es solo histéresis casi estática: piso de la pérdida real a
  frecuencia de trabajo (no incluye corrientes de Foucault).
- «Susceptibilidad inicial»: ajuste lineal de los N primeros puntos (N elegible, recta dibujada). No se
  decide solo si hay curva virgen: se muestran M₀, H₀ y M₀/Mr (en los ejemplos M₀ ≈ ±Mr: la muestra ya
  estaba imanada).

## Etapa 6 (secundaria): ley de aproximación a la saturación

Pestaña aparte, no es el foco. Rango de ajuste elegible (alto campo).
- Modelo A: M = Ms(1 − b/H²) + χH.
- Modelo B: M = Ms(1 − a/H − b/H²) + χH.
- Muestra parámetros, errores y gráfico. HA = √(15b) (uniaxial) o √(52,5b) (cúbica); K = HA·Ms/2 necesita
  Ms en emu/cm³. Se presenta como **anisotropía efectiva comparativa** (incluye tensiones, forma,
  interacciones).

## Fuera por ahora

IRM/DCD (gráficos de Henkel), M(T), ciclos menores: necesitan otras mediciones. El modelado de ciclos
con un compañero es otro proyecto.

## Preguntas abiertas

1. Ms: ¿cuál por defecto?
2. ¿Cómo se carga la geometría de la pastilla (dentro del programa, o en el nombre como la masa)?
3. Densidad teórica para el polvo: ¿a mano o desde un `.cif`?
4. ¿El modo (polvo/pastilla) se elige por archivo o por sesión?
