# Geometric Control of Superconducting Vortices

Proyecto de **Superconductive and Magnetic Materials with Applications on Nanotechnology (MMSN)** centrado en una pregunta bastante simple de formular y bastante menos simple de simular:

> **¿hasta qué punto podemos usar la geometría para controlar dónde aparecen los vórtices superconductores y cómo se mueven después?**

El repositorio está dividido en dos partes porque en realidad estamos respondiendo a dos problemas físicos distintos.

- Si el vórtice **ya existe**, seguimos su dinámica como una partícula sobreamortiguada → [Parte MD](./Parte%20MD/README.md).
- Si queremos estudiar **dónde se debilita el superconductor y puede aparecer el primer evento**, usamos TDGL → [Parte pyTDGL](./Parte%20pyTDGL/README.md).

Esa distinción es prácticamente el hilo conductor de todo el trabajo.

---

## Estructura del proyecto

```text
.
├── Parte MD/
│   ├── Integrador.py
│   ├── Dos vórtices.py
│   ├── Un vórtice y un pin.py
│   ├── Pocos vórtices.py
│   ├── Vortices mas drive.py
│   ├── Interaccion total Beta.py
│   ├── Interaccion total Alpha.py
│   ├── Interaccion total Alpha PBC.py
│   ├── patrones_de_anclaje.py
│   ├── D_Nearest.py
│   ├── R4_exploratorio_POSTER.py
│   └── README.md
│
└── Parte pyTDGL/
    ├── tira_con _ sin_constriccion.txt
    ├── tira_constriccion_rombos.txt
    └── README.md
```

Los códigos se han dejado bastante cercanos a cómo fueron creciendo durante el proyecto. Hay comentarios que parecen apuntes porque, básicamente, lo son: preferimos recordar por qué hicimos una prueba antes que tener un código muy elegante que seis días después no sabemos interpretar.

---

## R1 · Modelo MD: interacción, pinning y drive

La primera parte construye el modelo desde cero.

Partimos de dinámica sobreamortiguada,

\[
\eta\mathbf v_i=
\mathbf F_i^{vv}+
\mathbf F_i^{pin}+
\mathbf F_D,
\]

y vamos añadiendo ingredientes poco a poco:

1. partícula libre;
2. dos vórtices que se repelen;
3. un vórtice atrapado por un pin;
4. varios vórtices;
5. interacción + pinning + drive.

Aquí también comprobamos el integrador frente a casos que conocemos de antemano. La idea era no empezar haciendo una simulación enorme y descubrir después que el problema estaba en Euler o en una fuerza mal escrita.

Todo el recorrido, incluidos timestep, convergencia, pin parabólico/gaussiano y los errores que fuimos encontrando, está explicado en el [README de la Parte MD](./Parte%20MD/README.md).

---

## R2 · Depinning colectivo y paisajes de pinning

Una vez funciona el modelo básico, pasamos al problema colectivo.

Comparamos principalmente paisajes **aleatorios y periódicos** manteniendo el resto de parámetros iguales y estudiamos:

- `⟨v_parallel⟩(F_D)`;
- depinning colectivo;
- transición progresiva o brusca;
- trayectorias y canales preferentes;
- posible flujo plástico;
- recuperación de la respuesta aproximadamente libre a drive alto.

La idea importante aquí es que el umbral de un vórtice aislado no tiene por qué coincidir con el depinning de muchos vórtices interactuando.

Los scripts de esta parte están dentro de [Parte MD](./Parte%20MD/README.md).

---

## R3 · pyTDGL: current crowding y nucleación

Aquí cambiamos de modelo porque la pregunta cambia.

MD puede seguir vórtices que ya existen, pero no describe bien cómo nace uno. Para eso usamos `pyTDGL` y seguimos directamente el estado superconductor mediante el parámetro de orden `psi`.

Comparamos una tira recta con geometrías constriñidas y observamos:

- distribución de corriente `J(x,y)`;
- *current crowding*;
- parámetro de orden `|psi|`;
- dinámica de potencial y fase entre sondas;
- evolución temporal mediante GIF;
- localización de las regiones donde la superconductividad empieza a debilitarse.

La parte completa y los dos códigos de Inés están explicados en el [README de la Parte pyTDGL](./Parte%20pyTDGL/README.md).

---

## R4 · Filling fraction, matching y geometría

R4 intenta responder una pregunta distinta a R2:

> **¿cómo cambia la eficacia del pinning cuando varían a la vez la densidad de vórtices y la geometría del paisaje?**

Usamos

\[
f=\frac{N_v}{N_p}
\]

como filling fraction y hacemos barridos en filling y drive.

Antes de estudiar la movilidad, caracterizamos la geometría de los paisajes con [D_Nearest.py](./Parte%20MD/D_Nearest.py). El código compara las redes aleatoria, periódica y conforme con el mismo número de centros de pinning y la misma área, coloreando cada centro según la distancia a su vecino más próximo, $d_{\mathrm{nearest}}$. Esta magnitud permite visualizar las diferencias de escala local y el gradiente de densidad de la red conforme, complementando el estudio dinámico de R4.

Esta parte fue también donde más tuvimos que revisar el código antes de creernos las gráficas. Primero los vórtices podían abandonar la muestra; después vimos que algunas aparentes firmas de matching eran sensibles al tiempo de transitorio; y el barrido completo empezó a tardar una barbaridad.

La versión final del exploratorio incorpora:

- condiciones periódicas de contorno (PBC);
- *minimum image*;
- varios drives;
- más resolución alrededor de `Nv/Np ≈ 1`;
- varias semillas para el paisaje aleatorio;
- comparación aleatorio / periódico / conforme;
- ventanas de relajación y medida más largas;
- aceleración del cálculo de `K1` para que el barrido sea viable.

El script principal es [R4_exploratorio_POSTER.py](./Parte%20MD/R4_exploratorio_POSTER.py) y toda la historia de qué falló, qué corregimos y por qué está recogida en el [README de MD](./Parte%20MD/README.md#r4--filling-drive-y-matching).

La conclusión que intentamos mantener durante todo el trabajo es sencilla: **no forzar matching porque “debería estar ahí”**. Si aparece, tiene que sobrevivir a transitorios razonables, distintas realizaciones y cambios de drive.

---

## Dos modelos, una misma historia

Las dos ramas se complementan bastante bien:

```text
¿El vórtice ya existe?
        │
   ┌────┴────┐
   │         │
  Sí        No
   │         │
  MD       TDGL
   │         │
movimiento  nucleación
pinning     current crowding
depinning   caída de |psi|
matching    primer evento
```

MD nos permite estudiar sistemas con muchos vórtices de forma relativamente eficiente. TDGL es más costoso, pero nos deja estudiar directamente el estado superconductor y fenómenos que el modelo de partículas no contiene.

No intentamos hacer que uno sustituya al otro: usamos cada modelo para la pregunta que sabe responder.

---

## Cosas que aprendimos a base de equivocarnos un poco

No hace falta leer esta parte para ejecutar nada, pero resume bastante bien cómo fue creciendo el proyecto.

- Un `for` que cambia `Fd` no sirve de mucho si dentro sigues aplicando siempre `Fmag = 1`.
- Medir `vx` y etiquetarlo como `v_parallel` funciona... hasta que el drive deja de estar en x.
- El test de un pin gaussiano debe llamar al simulador gaussiano. Parece obvio una vez lo encuentras.
- Con muchos vórtices, guardar todas las trayectorias de todos los drives es una manera muy eficaz de gastar memoria.
- Para filling y matching, dejar que los vórtices salgan de la caja hace que `Nv/Np` pierda bastante sentido: de ahí las PBC.
- Una señal bonita que desaparece al aumentar el transitorio probablemente era un transitorio, no una nueva fase de la materia.
- En pyTDGL, mirar solo el último estado puede esconder eventos intermedios; por eso también generamos animaciones.

Los detalles están en los README específicos de [MD](./Parte%20MD/README.md) y [pyTDGL](./Parte%20pyTDGL/README.md).

---

## Dependencias

### Parte MD

```bash
pip install numpy scipy matplotlib
```

El exploratorio de R4 utiliza además `numba`:

```bash
pip install numba
```

### Parte pyTDGL

Necesita `pyTDGL` (`tdgl`) y las librerías usadas para representación y animación, principalmente NumPy, Matplotlib y Pillow.

Consulta el [README de pyTDGL](./Parte%20pyTDGL/README.md) para ver qué genera cada script y cómo está planteada la geometría.

---

## Por dónde empezar

Si quieres entender el repositorio en el mismo orden en el que lo fuimos entendiendo nosotros:

1. [Parte MD](./Parte%20MD/README.md) → partícula libre, dos vórtices y pinning elemental.
2. Sigue con la dinámica colectiva y los paisajes dentro de la misma carpeta.
3. [Parte pyTDGL](./Parte%20pyTDGL/README.md) → corriente, parámetro de orden y nucleación.
4. [D_Nearest.py](./Parte%20MD/D_Nearest.py) → caracterización geométrica de los paisajes; [R4_exploratorio_POSTER.py](./Parte%20MD/R4_exploratorio_POSTER.py) → filling × drive × geometría.

Si solo quieres saber qué hace cada mitad del proyecto: **MD = movimiento de vórtices existentes; pyTDGL = estado superconductor y nucleación**.

---

## Nota final

Este repositorio no pretende ser una librería general de simulación de superconductividad. Es el recorrido de un proyecto: empezamos comprobando una partícula y terminamos comparando geometrías, depinning, current crowding y matching.

Precisamente por eso hemos mantenido bastantes comentarios y pruebas intermedias. Nos interesa que se pueda seguir **cómo llegamos al resultado**, incluidos los apaños y errores que hubo por el camino, y no únicamente enseñar la gráfica final cuando ya todo parece obvio.
