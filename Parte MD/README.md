# Parte MD · Dinámica de vórtices, pinning y matching

Esta carpeta contiene toda la parte de **dinámica molecular (MD)** del proyecto.

La pregunta aquí es bastante concreta: si el vórtice **ya existe**, ¿cómo se mueve cuando interactúa con otros vórtices, con centros de pinning y con una fuerza externa?

El modelo que usamos durante toda esta parte es

\[
\eta\,\mathbf v_i=
\mathbf F_i^{vv}+
\mathbf F_i^{pin}+
\mathbf F_D.
\]

Como trabajamos en régimen sobreamortiguado, no metemos una ecuación de Newton con aceleraciones: la fuerza total fija directamente la velocidad.

Esta carpeta cubre principalmente **R1, R2 y R4** del trabajo.  
La parte en la que estudiamos cómo se redistribuye la corriente y dónde puede nucleárse un vórtice está separada en [Parte pyTDGL](../Parte%20pyTDGL/README.md).

---

## Qué hay en esta carpeta

```text
Parte MD/
├── Integrador.py
├── Dos vórtices.py
├── Pocos vórtices.py
├── Un vórtice y un pin.py
├── Vortices mas drive.py
├── Interaccion total Beta.py
├── Interaccion total Alpha.py
├── Interaccion total Alpha PBC.py
├── patrones_de_anclaje.py
├── D_Nearest.py
├── R4_exploratorio_POSTER.py
├── requirements.txt
└── README.md
```

Los códigos están bastante cerca de cómo fueron creciendo durante el proyecto. Hemos limpiado errores y optimizado donde merecía la pena, pero no queríamos convertirlos en una librería imposible de seguir después de haberlos ido anotando paso a paso.

---

# R1 · Construcción y validación del modelo MD

## `Integrador.py`

Es el caso más simple de todos.

Todavía no hay vórtices ni pinning: solo una partícula sobreamortiguada sometida a una fuerza constante. Sirve para comprobar que Euler reproduce

\[
\eta v=F
\]

y que la posición evoluciona linealmente con el tiempo.

La idea era empezar por algo que sepamos cómo tiene que salir antes de meter más física encima.

---

## `Dos vórtices.py`

Aquí aparece por primera vez la interacción vórtice-vórtice.

En unidades reducidas usamos

\[
\mathbf F_{ij}^{vv}
=
f_0K_1(r_{ij}/\lambda)\,\hat{\mathbf r}_{ij},
\]

donde \(K_1\) es la función de Bessel modificada de segunda especie.

Si colocamos dos vórtices de forma simétrica, su separación cumple

\[
\frac{dr}{dt}
=
\frac{2K_1(r)}{\eta}.
\]

Eso nos permite comparar nuestro Euler con una referencia independiente calculada mediante `solve_ivp`.

También es el script que usamos para comprobar la convergencia temporal: al reducir \(\Delta t\), el error cae aproximadamente de forma lineal, como corresponde a un Euler explícito.

Esta parte fue bastante útil para cambiar el criterio de “la gráfica parece razonable” por algo un poco más serio.

---

## `Pocos vórtices.py`

Aquí tenemos cuatro vórtices interactuando entre ellos, todavía sin drive y sin pinning.

Es deliberadamente sencillo. Solo queremos comprobar que un sistema pequeño se relaja de forma razonable antes de pasar al caso colectivo grande.

No lo hemos optimizado de forma agresiva porque con cuatro vórtices no merece la pena hacer el código menos legible por ahorrar milésimas.

---

## `Un vórtice y un pin.py`

Aislamos el otro ingrediente importante del modelo: el pinning.

Para un pozo parabólico truncado,

\[
\mathbf F^{pin}=-k_p\mathbf d,
\qquad |\mathbf d|<r_p,
\]

la fuerza máxima del pin es

\[
F_{dep}=k_pr_p.
\]

Con los parámetros activos del archivo,

\[
k_p=2,\qquad r_p=1.2,
\]

por lo que

\[
F_{dep}=2.4.
\]

El archivo conserva bastantes pruebas comentadas porque nos siguen siendo útiles como apuntes: trayectorias, \(x(t)\), barridos de drive, búsqueda numérica del umbral y tiempos de ejecución.

También incluye una extensión con un pozo gaussiano. En ese caso,

\[
F_{dep}^{Gauss}
=
\frac{k_pr_p}{\sqrt e}.
\]

Durante una versión del código cometimos un fallo bastante absurdo: calculábamos el umbral gaussiano, pero el test seguía llamando al simulador parabólico. Está corregido en la versión actual.

---

# R2 · Dinámica colectiva y depinning

## `Vortices mas drive.py`

Es el puente entre los casos pequeños y el sistema completo.

Primero relajamos unos pocos vórtices y después hacemos un barrido de drive. Aquí aparece ya el protocolo que mantenemos después:

1. preparar la configuración;
2. relajar sin drive;
3. aplicar \(F_D\);
4. descartar un transitorio;
5. medir.

Este código también conserva una de las confusiones que nos sirvió para aprender bastante: en una versión anterior recorríamos `Fd` con un `for`, pero dentro habíamos dejado una amplitud fija. Es decir, aparentemente estábamos haciendo un barrido... pero el drive real no cambiaba.

La versión definitiva ya usa correctamente `Fd`.

---

## `Interaccion total Beta.py`

Es el sistema completo, pero todavía pequeño:

- interacción vórtice-vórtice;
- centros de pinning;
- drive;
- relajación;
- transitorio;
- medida;
- trayectorias.

Aquí preferimos mantener bucles explícitos porque con cuatro vórtices es más útil poder seguir qué está pasando que ahorrar unas décimas.

También corregimos aquí otra confusión importante: no es lo mismo medir

\[
\langle v_x\rangle
\]

que

\[
\langle v_\parallel\rangle
\]

si el drive no apunta exactamente en \(x\).

El observable que usamos finalmente es la velocidad proyectada sobre la dirección del drive:

\[
v_\parallel
=
\mathbf v\cdot\hat{\mathbf F}_D.
\]

---

## `Interaccion total Alpha.py`

Es la versión colectiva grande.

Aquí sí merece la pena optimizar porque el coste de las interacciones crece rápido cuando subimos el número de vórtices.

La física sigue siendo la misma, pero las fuerzas vórtice-vórtice y vórtice-pin están vectorizadas con NumPy en vez de calcular cada pareja mediante bucles Python anidados.

Los bucles temporales se mantienen porque forman parte del propio integrador de Euler.

Además, en esta versión dejamos de guardar trayectorias completas para todos los drives si después solo vamos a representar una. Con pocos vórtices esto da igual; con muchos empieza a ser una forma bastante efectiva de gastar memoria porque sí.

`Alpha.py` sigue siendo útil como versión colectiva **sin condiciones periódicas**, es decir, como referencia del modelo abierto que fuimos construyendo primero.

---

# Condiciones periódicas de contorno

## `Interaccion total Alpha PBC.py`

Cuando empezamos a mirar densidades y filling apareció un problema que en las primeras gráficas era bastante fácil de pasar por alto:

**los vórtices podían salir de la muestra.**

Si aplicamos drive durante suficiente tiempo y no tenemos condiciones de contorno, algunos vórtices abandonan la región donde están los pins.

Para mirar trayectorias puede ser simplemente una característica de un modelo abierto. Para estudiar

\[
f=\frac{N_v}{N_p}
\]

es bastante peor, porque la densidad efectiva deja de ser la que creemos tener.

Por eso creamos una versión específica con **condiciones periódicas de contorno (PBC)**.

Para envolver posiciones usamos:

```python
def aplicar_pbc(r):
    return r % L
```

y para calcular la distancia a la imagen periódica más cercana:

```python
def minimum_image(d):
    return d - L * np.rint(d / L)
```

Así, por ejemplo, un vórtice en \(x=9.9\) y otro en \(x=0.1\) se consideran separados \(0.2\), no \(9.8\).

La corrección se aplica tanto a la interacción vórtice-vórtice como a la distancia vórtice-pin.

También tuvimos que arreglar solo la parte visual: cuando un vórtice cruza de \(x\simeq L\) a \(x\simeq0\), Matplotlib puede unir los dos puntos con una línea atravesando toda la muestra. En las gráficas se corta ese salto y, para \(x(t)\) e \(y(t)\), se reconstruye una trayectoria continua.

La dinámica no cambia por ese último apaño; solo evita que el dibujo cuente una historia que no ha ocurrido.

---

# Paisajes de pinning

## `patrones_de_anclaje.py`

Este archivo genera tres familias de paisajes:

- **aleatorio**;
- **periódico**;
- **conforme**.

La comparación solo tiene sentido si mantenemos el mismo número de centros y la misma área. Si cambiamos geometría, número de pins y fuerza al mismo tiempo, luego es bastante difícil saber qué estamos comparando.

La red conforme parte de una red triangular y aplica

\[
w=\frac{e^{\alpha z}}{\alpha},
\]

generando un gradiente de densidad manteniendo cierto orden local.

El archivo tiene protegido el bloque de figuras mediante

```python
if __name__ == "__main__":
```

porque antes importar las funciones desde otro script también abría gráficas e imprimía estadísticas. No era grave, pero sí bastante pesado.

---

# R4 · Filling, drive y matching

## `D_Nearest.py` · Caracterización geométrica de los paisajes

Este código complementa el exploratorio de R4 comparando la distribución espacial de los centros de pinning antes de estudiar la dinámica de los vórtices. Genera tres paisajes —aleatorio, periódico y conforme— con 36 centros en una región cuadrada de lado 10 (en unidades reducidas).

Para cada centro de pinning $i$ calcula la distancia euclídea al vecino más próximo:

$$
d_{\mathrm{nearest}}(i)=\min_{j\ne i}\left\lVert\mathbf r_i-\mathbf r_j\right\rVert.
$$

Cada centro se representa con un color según su distancia, utilizando una escala común para los tres paisajes:

- **Aleatorio:** separaciones locales variables, sin orden espacial regular.
- **Periódico:** una escala de separación característica asociada a la regularidad de la red.
- **Conforme:** distintas escalas de separación y un gradiente espacial de densidad, a partir de una red triangular transformada.

Valores menores de $d_{\mathrm{nearest}}$ indican centros más próximos entre sí. Esta magnitud es un indicador geométrico local, no una medida directa de la densidad ni de la eficacia del pinning. El cálculo utiliza distancias euclídeas en la muestra representada, sin aplicar las PBC del exploratorio dinámico.

Para generar las figuras, desde `Parte MD/`:

```bash
python D_Nearest.py
```

El script necesita NumPy y Matplotlib y guarda `R4_paisajes_dnearest.pdf` y `R4_paisajes_dnearest.png` junto al propio código. Esta comparación permite interpretar por qué una red periódica puede favorecer condiciones concretas de matching, mientras que la red conforme introduce escalas geométricas que podrían favorecer el anclaje en un intervalo más amplio de campos. La respuesta dinámica se comprueba por separado con el exploratorio.

---

## `R4_exploratorio_POSTER.py`

R4 nació porque una única curva de movilidad frente a filling se nos quedó corta.

La pregunta que acabamos usando es:

> **¿Cómo cambia la eficacia del pinning cuando varían a la vez la densidad de vórtices, el drive y la geometría del paisaje?**

Usamos

\[
f=\frac{N_v}{N_p}
\]

como fracción de llenado.

El script final incorpora:

- PBC;
- *minimum image*;
- \(N_p=36\);
- varios fillings;
- varios drives;
- paisaje aleatorio, periódico y conforme;
- tres semillas para el paisaje aleatorio;
- ventanas largas de relajación, transitorio y medida;
- un barrido más fino alrededor de \(f=1\).

Los tiempos usados actualmente son:

```python
steps_relax = 3000
steps_transitorio = 2500
steps_medida = 5000
```

Esto no es un detalle menor. En pruebas anteriores aparecieron estructuras muy bonitas cerca de \(f=1\) que cambiaban bastante cuando dejábamos al sistema evolucionar durante más tiempo. Básicamente estábamos midiendo parte del transitorio.

---

## Los fillings y drives del exploratorio

Para el mapa 2D se usa una malla relativamente compacta:

```python
fill_map_obj = [
    0.25, 0.50, 2/3, 0.80,
    1.00, 1.20, 1.50, 1.75, 2.00
]

drives_map = [
    0.00, 0.12, 0.20, 0.28,
    0.36, 0.46, 0.70
]
```

Y alrededor de \(f=1\) hacemos un barrido algo más fino:

```python
fill_match_obj = [
    0.25, 1/3, 0.50, 2/3,
    0.80, 0.90, 1.00, 1.10,
    1.20, 4/3, 1.50, 1.75, 2.00
]

drives_match = [0.12, 0.28]
```

Para el paisaje aleatorio se usan tres realizaciones:

```python
semillas_random = [3, 17, 41]
```

Así no concluimos algo a partir de una única distribución que casualmente haya salido favorable o desfavorable.

---

## Optimización específica de R4

El barrido completo empezó a tardar demasiado porque \(K_1(r)\) tenía que evaluarse millones de veces.

En vez de cambiar el modelo físico, tabulamos \(K_1\) en una malla fina y usamos interpolación dentro de las rutinas compiladas con `numba`.

Seguimos simulando

\[
F^{vv}\propto K_1(r),
\]

pero evitamos repetir continuamente cálculos muy parecidos.

El script además guarda los resultados en

```text
R4_exploratorio_FINAL_datos.npz
```

y tiene:

```python
RECALCULAR = False
```

Si el archivo de datos ya existe, se pueden regenerar o retocar las figuras sin repetir todo el barrido.

Si no existe, el propio script vuelve a calcularlo.

---

## Qué figuras genera R4

Al ejecutar el script se generan varias figuras, entre ellas:

```text
R4_diagrama_dinamico_A1_FINAL.pdf
R4_matching_drive_A1_FINAL.pdf
R4_RESULTADOS_POSTER_A1_EMBED.pdf
```

La última es la versión compacta preparada para el bloque del póster.

El mapa utiliza una movilidad reducida,

\[
\frac{\langle v_\parallel\rangle}{F_D/\eta},
\]

de forma que aproximadamente:

\[
0 \rightarrow \text{pinneado},
\]

\[
1 \rightarrow \text{respuesta libre}.
\]

Esto permite comparar mejor distintos drives en una misma figura.

---

## Qué conclusión sacamos de R4

La conclusión final no es “el periódico siempre es mejor” ni “si \(N_v=N_p\) tiene que aparecer matching sí o sí”.

Lo que vemos es más dependiente del régimen.

A drive bajo, el paisaje periódico puede desarrollar una ventana de movilidad muy reducida alrededor de

\[
N_v/N_p\simeq1,
\]

compatible con un efecto de conmensurabilidad.

Al aumentar el drive, esa ventaja se va reduciendo y las diferencias entre paisajes se suavizan.

Nuestra lectura final es:

> **el matching no depende únicamente de la filling fraction; aparece dentro de determinadas regiones del espacio filling-drive y puede desaparecer cuando la fuerza externa domina la dinámica.**

El paisaje conforme se mantiene dentro del mismo exploratorio para comparar una geometría con gradiente de densidad frente al orden periódico y al desorden aleatorio.

No damos por hecho cuál tiene que ser mejor: los datos deciden el régimen en el que cada uno resulta más eficaz.

---

# Cosas que nos han dado guerra

Algunas merecen quedarse aquí porque explican bastante bien por qué el código final tiene la forma que tiene:

- hicimos un barrido de `Fd` que durante una versión no cambiaba realmente el drive;
- confundimos \(\langle v_x\rangle\) y \(\langle v_\parallel\rangle\);
- un test gaussiano acabó llamando al simulador parabólico;
- quedaron comentarios con parámetros antiguos después de cambiar los valores;
- llegamos a tener escrito “4×4 = 16 vórtices” en un código que ya estaba usando `Nv_side = 12`;
- importar el archivo de paisajes abría figuras sin pedir permiso;
- guardábamos trayectorias enormes que luego ni usábamos;
- los vórtices podían salir de la muestra antes de introducir PBC;
- y algunos mínimos que parecían matching no sobrevivieron al aumentar el tiempo de transitorio.

Probablemente la lección más repetida fue esta:

> **si una gráfica parece demasiado bonita, merece la pena comprobar que no sea un bug o un transitorio antes de enseñársela a nadie.**

---

# Dependencias

Los códigos básicos necesitan:

```bash
pip install numpy scipy matplotlib
```

`R4_exploratorio_POSTER.py` usa además:

```bash
pip install numba
```

**Nota:** el `requirements.txt` actual del repositorio contiene `numpy`, `scipy` y `matplotlib`, pero todavía no incluye `numba`. Para ejecutar R4 hay que instalarlo aparte o añadirlo al archivo.

---

# Por dónde empezar

Si quieres seguir el mismo recorrido que nosotros:

1. [`Integrador.py`](./Integrador.py)
2. [`Dos vórtices.py`](./Dos%20v%C3%B3rtices.py)
3. [`Pocos vórtices.py`](./Pocos%20v%C3%B3rtices.py)
4. [`Un vórtice y un pin.py`](./Un%20v%C3%B3rtice%20y%20un%20pin.py)
5. [`Vortices mas drive.py`](./Vortices%20mas%20drive.py)
6. [`Interaccion total Beta.py`](./Interaccion%20total%20Beta.py)
7. [`Interaccion total Alpha.py`](./Interaccion%20total%20Alpha.py)
8. [`Interaccion total Alpha PBC.py`](./Interaccion%20total%20Alpha%20PBC.py)
9. [`patrones_de_anclaje.py`](./patrones_de_anclaje.py)
10. [`D_Nearest.py`](./D_Nearest.py) → caracterización geométrica de los paisajes.
11. [`R4_exploratorio_POSTER.py`](./R4_exploratorio_POSTER.py)

Si solo quieres ir al resultado final de R4, puedes saltar directamente al último, pero el resto explica bastante bien de dónde sale cada ingrediente.

---

# Cómo encaja con el resto del proyecto

Esta carpeta responde principalmente a:

> **¿qué hace un vórtice una vez ya existe?**

Para la otra mitad de la historia —cómo la geometría redistribuye la corriente y dónde puede empezar a debilitarse el estado superconductor— está la carpeta:

[**Parte pyTDGL**](../Parte%20pyTDGL/README.md)

Las dos ramas se complementan:

```text
vórtice ya existente  →  MD  →  movimiento, pinning, depinning, matching

estado superconductor → TDGL → corriente, |psi|, current crowding, nucleación
```

---

## En una frase

Empezamos comprobando una partícula libre y terminamos explorando un espacio de parámetros **filling × drive × geometría**.

Hemos intentado conservar ese recorrido en el repositorio porque, para nosotros, una parte importante del trabajo no fue solo obtener la figura final, sino entender **qué había que comprobar antes para poder creérnosla**.
