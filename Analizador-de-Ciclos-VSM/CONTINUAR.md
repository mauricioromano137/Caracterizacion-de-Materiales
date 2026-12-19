# Para continuar: estado del Analizador de Ciclos VSM (18/12/2026)

Hoja de traspaso para retomar en otra computadora o en otra sesión sin volver a explicar el contexto.
Leer primero esto, después `REVISION.md` (lista de pedidos, hechos y pendientes) y el `CLAUDE.md` de la
raíz del repositorio (reglas generales).

## Qué es

Programa propio para analizar ciclos de histéresis M(H) medidos en el VSM Lake Shore 7400 (archivos
`.dat` del software IDEAS y `.txt`). Las muestras se evalúan como imanes duros o blandos, medidas como
**polvo** y como **pastilla** (cilindro: factor desmagnetizante, campo interno, B(H), (BH)máx).

- Python con uv; tkinter + matplotlib. Cálculo puro en `vsm_core.py`, ventana en `vsm_gui.py`.
- `metodologia.py`: textos de «¿Cómo se hizo?» y del método de cada pestaña de indicador.
- `pantalla_como.py` y `guardado.py`: compartidos con los otros programas del repositorio (un cambio acá
  hay que copiarlo allá). **`pantalla_como.py` cambió en esta etapa** (subíndices: `escribir`,
  `preparar_indices`, `sin_formato`): falta copiarlo a los otros dos programas.
- `README.md` (uso), `METODOS.md` (método y tabla «Qué hace cada función»), `PLAN.md` (plan original),
  `REVISION.md` (rondas de revisión del usuario, con casillas).
- Se abre con `Abrir_VSM.bat`. Entorno uv en `%LOCALAPPDATA%\uv-envs\analizador-de-ciclos-vsm`, caché en
  `%LOCALAPPDATA%\pycache\analizador-de-ciclos-vsm`. Nunca `.venv` ni `__pycache__` en el repositorio.
  Para correr a mano: `UV_PROJECT_ENVIRONMENT` y `PYTHONPYCACHEPREFIX` con esas rutas, y `uv run python …`.

## Reglas de trabajo (pedidas por el usuario)

- Mensajes muy cortos, en castellano rioplatense; avanzar de a un paso; planificar antes de programar.
- Hacer solo lo pedido. No modificar datos originales: probar sobre copias. No analizar datos del usuario
  si no lo pide. Commit solo cuando lo pide (commits en español; push solo si lo pide).
- Sin cajas negras: cada símbolo se nombra; se puede llegar al código desde «¿Cómo se hizo?».
- **Textos de la interfaz**: porte profesional y escalable; frases completas y precisas con el término
  estándar (nada de «Una por panel», «Valor propio», «Múltiplo k de σ», «(elegido)»). Yo propongo el
  término, **el usuario decide**. Decir qué se calcula y cómo (con valores), nunca la interpretación
  física. Nada de avalanchas de información: el usuario elige qué ver. No repetir información en una
  misma etiqueta.
- **Notación matemática en todo**: $H_{irr}$, $M_r$, $H_{ci}$, $M_s$… con subíndices reales. En los
  gráficos, mathtext. En los textos de Tk, marca `x_[…]` / `x^[…]` que `pantalla_como.escribir` dibuja
  como subíndice/superíndice (en los .txt queda `x_abc`). Los widgets de Tk (botones, pestañas, listas)
  no admiten subíndices. No usar un símbolo sin definirlo en palabras («ruido de ΔM», no σ). Lo que sale
  de una cuenta «se calcula», no «se mide».
- Si dos funciones se superponen, queda la más flexible (los ajustes manuales).
- Terminar todo M(H) antes de pasar a la derivada, después M(T), etc.

## Cómo está la ventana hoy

- Inicio: botones Polvo / Pastilla (cada uno abre su pestaña). Pestaña «Comparar muestras» (falta
  rediseñarla).
- Izquierda, con divisores que se arrastran: lista de archivos (muestra el **nombre del archivo**; la
  etiqueta es solo para el gráfico), ▲ ▼ Quitar, «Mover al panel», datos de la muestra (masa la pone el
  usuario; pastilla: diámetro, espesor, dirección «Out of plane (OP)» / «In plane (IP)»), metadatos del
  archivo con unidades.
- Derecha: «Sección» = M(H) o dM/dH; grupo «Gráfico» (Aspecto…, Anotaciones…, Guardar gráfico…);
  «Resultados» (¿Cómo se hizo?, Exportar). Abajo, tabla de parámetros de todas las muestras.
- Sección M(H), pestañas:
  - **Ciclos**: todas las muestras en paneles (filas/columnas, ejes comunes, aspecto WYSIWYG en cm).
  - **Mr y Hci** (con S*, ΔH₃, SFD3), **Alto campo** (M(Hmáx), resta lineal optativa, ley de
    aproximación: Modelo A y B), **Campo de irreversibilidad**, **Área del ciclo**, **Susceptibilidad
    inicial**, y en pastilla **B(H) y (BH)máx**.
  - Cada pestaña de indicador: gráfico de la muestra elegida (zoom con rueda, arrastrar, doble clic),
    «Colores…» (color de cada curva, se guarda en el `.anavsm`), ajustes de su cálculo (se aplican al
    cambiarlos, valen para todas las muestras), resultados y método con subíndices.
- Sección dM/dH: solo las derivadas con ventana y grado de Savitzky–Golay (la sección se arma después).
- Guardar análisis: `.anavsm` con todo (incluye copias de los archivos medidos).

## Decisiones pendientes y próximos pasos (en orden)

1. **Aspecto en todas las pestañas** (decidido 18/12): «Aspecto…», «Anotaciones…» y «Guardar gráfico…»
   tienen que actuar sobre la pestaña que está a la vista; el objetivo de las pestañas es también
   **descargar** esos gráficos. Todos los gráficos comparten **el mismo aspecto general por defecto**
   (misma estructura: letra, marcos, marcas, tamaño en cm, ppp), y cada uno tiene sus detalles propios.
   Hoy esos botones actúan solo sobre «Ciclos». Plan sugerido: que las funciones `dibujar_*` de las
   pestañas reciban el `Estilo` común (letra, ancho del marco, marcas, tamaño) y agregar a cada pestaña
   su «Guardar gráfico…» con el mismo tamaño/ppp; consultar con el usuario si cada pestaña puede
   sobrescribir el aspecto común.
2. **H_irr y el ciclo que no cierra**. En las 10 copias de prueba ΔM = M_desc − M_asc queda abierto en
   +Hmáx (0,3–1,9 % de M; una con signo negativo). Los dos puntos de +Hmáx son el primero y el último
   del ciclo (los más separados en el tiempo); en −Hmáx las ramas comparten el vértice. El usuario dice
   que pasa en todas sus muestras y no cree que sea del material.
   - El usuario **no quiere** una corrección automática si el no-cierre puede ser propiedad de la
     muestra. Pregunta abierta: ¿la corrección de deriva puede detectar si no es deriva? Respuesta a
     dar y discutir: puede dar un **diagnóstico**, no decidir sola. Un ciclo del material es simétrico
     ante (H, M) → (−H, −M); una deriva en el tiempo rompe esa simetría (abre solo el extremo que se
     mide al principio y al final). El programa puede mostrar esa asimetría y el usuario decide con
     una casilla optativa, visible, como la resta lineal de alto campo.
   - **Herramienta del grupo** (respuesta que pegó el usuario; ellos lo llaman Hs, «campo de
     saturación»): por lado (+ y −), interpola la rama ascendente sobre los puntos de la descendente,
     calcula ΔM; toma como referencia la **mediana de ΔM en los últimos 200 Oe** de ese lado; desde el
     campo más alto hacia abajo busca hasta dónde ΔM se mantiene constante dentro de 0,5 % de M (la
     «región saturada»: ramas paralelas); Hs de ese lado = campo más bajo de esa región; Hs = promedio
     de |Hs| de los dos lados; si no hay al menos 200 Oe de ΔM constante, no está definido. Es decir:
     mide el cierre **respecto del ΔM de campo alto**, no respecto de 0 (así no le afecta el
     corrimiento). Propuesta: sumarlo como tercer criterio («ΔM constante respecto de su valor en campo
     alto», con tolerancia en % de M y ancho de la ventana de referencia en Oe), para poder comparar con
     el grupo.
   - Otras ideas del usuario: criterio por pendientes (campo donde dM/dH de las dos ramas se iguala);
     tiene un script viejo. Y la pregunta de antes: restar o no el corrimiento al calcular el ruido de ΔM.
   - Criterios que ya están: umbral proporcional a M(Hmáx) (1 %) o al ruido de ΔM (3 × raíz del valor
     cuadrático medio de ΔM en |H| ≥ 80 % de Hmáx).
3. «Ms teórica»: explicar por qué es una entrada (valor de referencia de bibliografía para comparar con
   M(Hmáx); no sale de la medición). Opciones: renombrar «Ms de referencia (bibliografía)», sacarla, o
   calcularla de la composición. Decide el usuario.
4. ¿Sacar también el paso «Comparar con el equipo» de «¿Cómo se hizo?»? (el botón ya se sacó).
5. Después de M(H): sección dM/dH (indicadores de la derivada, M(H) al lado de dM/dH), segunda
   derivada, M(T); guardar imágenes por sección o combinando secciones; rediseño de «Comparar
   muestras»; «Valor para comparar»; doble eje vertical/horizontal (para gráficos de parámetros);
   lentitud (~0,5 s por redibujo).

## Pruebas

La prueba automática de toda la ventana (`prueba_gui.py`) y las copias de los datos estaban en una
carpeta temporal de la otra computadora: **no están en el repositorio**. Si hace falta, rehacerla con
copias de datos (nunca sobre los originales). La última corrida pasó sin errores.

## Git

Al 18/12/2026 toda la carpeta `Analizador-de-Ciclos-VSM/` está **sin commitear**. Para retomar en otra
computadora hay que commitear y subir a GitHub (solo si el usuario lo pide).
