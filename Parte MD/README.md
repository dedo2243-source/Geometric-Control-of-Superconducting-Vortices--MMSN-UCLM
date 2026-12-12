# Control geométrico de vórtices superconductores — bloque MD

Este repositorio contiene la parte de **dinámica molecular (MD)** del proyecto de control geométrico de vórtices en superconductores tipo II.

La idea general es bastante simple de contar y bastante menos simple de simular: tratamos los vórtices ya nucleados como partículas sobreamortiguadas y estudiamos qué pasa cuando combinamos

- repulsión vórtice–vórtice,
- centros de pinning,
- una fuerza externa (*drive*),
- y distintas geometrías de anclaje.

El modelo que usamos es

\[
\eta\,\mathbf v_i = \mathbf F_i^{vv} + \mathbf F_i^{pin} + \mathbf F_D.
\]

No hemos intentado convertir el código en una caja negra ultracompacta. Justo al revés: queríamos que siguiera siendo reconocible respecto a los scripts con los que fuimos aprendiendo y tomando apuntes. Por eso los casos pequeños conservan prácticamente la misma estructura y los mismos bucles. La optimización fuerte solo entra donde de verdad hacía falta: cuando el número de vórtices empieza a ser considerable.

---

## Orden recomendado para leer los códigos

### `Integrador.py`

El punto cero. Una partícula sobreamortiguada con fuerza constante.

Aquí comprobamos que

\[
\eta v = F
\]

y que el integrador de Euler reproduce el movimiento lineal esperado. No hay todavía física de vórtices: sirve para comprobar que la base numérica no está haciendo cosas raras.

### `Dos vórtices.py`

Primer caso físico de verdad. Dos vórtices se repelen mediante una interacción proporcional a \(K_1(r/\lambda)\).

Por simetría, la separación cumple

\[
\frac{dr}{dt}=\frac{2K_1(r)}{\eta}.
\]

Usamos `solve_ivp` como referencia independiente y la comparamos con Euler. También se hace el estudio de convergencia con varios `dt`.

Este script fue importante porque aquí dejamos de confiar en “la gráfica parece razonable” y empezamos a comprobar que el resultado numérico converge de verdad.

### `Pocos vórtices.py`

Cuatro vórtices interactuando entre sí, todavía sin pinning ni drive.

No tiene mucho misterio, pero es un paso que nos vino bien: antes de meter defectos, paisajes y barridos, queríamos ver que un sistema pequeño se relajaba como debía.

### `Vortices mas drive.py`

Mismo sistema pequeño, ahora con un drive externo.

Primero relajamos la configuración y luego hacemos un barrido de \(F_D\). Este archivo es básicamente el puente entre “unos pocos vórtices” y el sistema completo.

### `Un vórtice y un pin.py`

Aquí aislamos el pinning.

Para un pin parabólico truncado,

\[
F_{dep}=k_pr_p.
\]

También dejamos implementada la extensión a un pin gaussiano, cuyo umbral es

\[
F_{dep}=\frac{k_pr_p}{\sqrt e}.
\]

Hay bastantes bloques comentados a propósito. No son basura: son las pruebas que fuimos haciendo —trayectorias, \(x(t)\), velocidad media, búsqueda numérica del umbral, tiempos de ejecución...— y preferimos conservarlas porque forman parte del camino y siguen siendo útiles para volver a comprobar algo rápido.

### `patrones_de_anclaje.py`

Genera tres paisajes con el mismo número de centros y la misma área:

- aleatorio,
- periódico triangular,
- conforme.

La red conforme se obtiene a partir de una red triangular mediante

\[
w=\frac{e^{\alpha z}}{\alpha}.
\]

Importante: este archivo **no decide qué paisaje ancla mejor**. Eso depende del régimen dinámico, densidad de vórtices, fuerza de pinning, drive, etc. La geometría se compara con el resto de parámetros fijados.

### `Interaccion total Beta.py`

Sistema completo pequeño: vórtices + pinning + drive.

Lo hemos dejado deliberadamente muy parecido a nuestra versión original porque con cuatro vórtices no tiene sentido sacrificar legibilidad por una microoptimización que no cambia nada en la práctica.

Sirve muy bien para entender el flujo completo:

1. configuración inicial,
2. relajación con pinning,
3. barrido de drive,
4. descarte del transitorio,
5. medida de \(\langle v_\parallel\rangle\),
6. trayectorias y evolución temporal.

### `Interaccion total Alpha.py`

Aquí ya entramos en el sistema grande. En la configuración actual usamos `Nv_side = 12`, es decir, **144 vórtices**, y 36 centros de pinning.

Este era el código que empezaba a hacerse eterno. La razón principal no era Euler, sino que en cada paso temporal estábamos haciendo en Python todos los pares vórtice–vórtice y todas las parejas vórtice–pin.

En esta versión:

- mantenemos los bucles temporales de Euler;
- vectorizamos las fuerzas con NumPy;
- dejamos de guardar trayectorias completas para todos los drives cuando luego solo visualizamos una;
- acumulamos directamente la velocidad media en vez de crear listas innecesarias.

En una prueba local con 144 vórtices, la evaluación de la fuerza vórtice–vórtice pasó aproximadamente de **39 ms a 1.8 ms**, y la fuerza de pinning de **10.6 ms a 0.3 ms**. El resultado numérico de las fuerzas coincide hasta precisión de máquina.

El tiempo total depende, obviamente, de cuántos pasos y drives se pidan, pero aquí es donde estaba el cuello de botella de verdad.

---

## Cosas que nos han dado guerra (y que hemos ido arreglando)

Esta parte la dejamos escrita porque, sinceramente, es más útil que fingir que el código salió perfecto a la primera.

### 1. Hacer un “barrido” que no barría nada

En una versión de `Vortices mas drive.py` teníamos dentro del bucle

```python
Fmag = 1
Fdrive = Fmag * ...
```

mientras `Fd` iba cambiando. Resultado: imprimíamos un barrido de `Fd`, pero la fuerza aplicada seguía siendo siempre la misma. Muy bonito el `for`, bastante menos bonito el experimento.

Ahora el drive es realmente

```python
Fdrive = Fd * direction
```

como tenía que ser.

### 2. Medir una cosa y etiquetar otra

En `Interaccion total Beta.py` calculábamos la velocidad paralela al drive, pero al final guardábamos `vx_mean` y la gráfica aparecía etiquetada como \(\langle v_\parallel\rangle\).

Eso solo coincide cuando el drive está exactamente en x. Como el drive de Beta es oblicuo, era una inconsistencia real. Ahora medimos y guardamos directamente

\[
v_\parallel = \mathbf v\cdot\hat{\mathbf F}_D.
\]

### 3. El pin gaussiano que en realidad seguía siendo parabólico

En `Un vórtice y un pin.py` dedujimos correctamente

\[
F_{dep}^{Gauss}=\frac{k_pr_p}{\sqrt e},
\]

pero el test numérico terminaba llamando a `simulate_depinning`, que usaba el pin parabólico, en lugar de `simulate_depinning_gauss`.

Es de esos fallos que parecen una tontería cuando los ves, pero te pueden hacer perder bastante tiempo pensando que la teoría está mal. Corregido.

### 4. Parámetros escritos en el comentario que ya no eran los del código

El archivo de un vórtice y un pin conservaba del starter la frase `kp=1`, `rp=0.2`, mientras los parámetros activos ya eran `kp=2`, `rp=1.2`.

No afectaba a Python, pero sí a nosotros leyendo el código, que al final es casi peor. Los comentarios ahora describen los parámetros que realmente se ejecutan.

### 5. “4 x 4 = 16”... con `Nv_side = 12`

En `Interaccion total Alpha.py` el comentario original decía 4x4, pero el código tenía `Nv_side = 12`, o sea 144 vórtices.

Cuando estamos hablando de `Nv/Np`, matching y tiempos de ejecución, equivocarnos por un factor 9 en el número de vórtices no es precisamente un detalle. El código mantiene `Nv_side = 12`; lo que hemos corregido es el comentario.

### 6. Importar los paisajes y que de repente aparecieran figuras

`patrones_de_anclaje.py` ejecutaba sus gráficas y estadísticas incluso cuando solo lo importábamos para usar `red_periodica()` o `red_aleatoria()`.

Ahora esa parte está dentro de

```python
if __name__ == "__main__":
```

Así, importar funciones significa importar funciones. Si ejecutamos el archivo directamente, entonces sí genera las figuras y estadísticas.

### 7. El eje temporal del integrador

En el primer integrador construíamos `t` con `range(int(dt*steps))`, que daba muy pocos puntos y además mezclaba índice con tiempo físico.

Ahora `t = np.arange(steps)*dt`. Parece una corrección pequeña, pero es justo el tipo de cosa que luego hace que una gráfica “no cuadre” y uno se ponga a revisar la física cuando el fallo era el eje.

### 8. Guardar absolutamente todo porque sí

En el sistema grande guardábamos una trayectoria completa para cada valor del drive. Con pocos vórtices da igual; con 144 empieza a ser una forma bastante eficiente de gastar memoria.

Para las medidas solo necesitamos el estado actual y la media de velocidad. Así que ahora conservamos historia completa únicamente para el `Fd` que luego queremos representar.

### Condiciones periódicas de contorno (PBC)

Una de las cosas que nos dio bastante guerra cuando empezamos a meter muchos vórtices fue un problema bastante tonto de ver una vez sabes que está ahí: **los vórtices se podían salir de la muestra**.

En las primeras versiones simplemente actualizábamos la posición con Euler,

```python
r += v * dt
```

pero no había ninguna condición de contorno. El resultado era que, cuando aplicábamos un drive durante suficiente tiempo, algunos vórtices acababan fuera de la región donde estaban definidos los centros de pinning.

Para visualizar trayectorias podía pasar desapercibido al principio, pero para estudiar cosas como `Nv/Np`, matching o comparar paisajes de pinning es un problema serio: si empiezas con 144 vórtices pero varios se van de la muestra, la densidad que crees estar estudiando deja de ser realmente la que tienes.

La solución que usamos fue introducir **condiciones periódicas de contorno (PBC)**. La idea es sencilla: nuestra caja de tamaño `L x L` se interpreta como una celda que se repite periódicamente. Si un vórtice sale por la derecha, vuelve a entrar por la izquierda; si sale por arriba, reaparece por abajo.

Para mantener las posiciones dentro de la celda usamos:

```python
def aplicar_pbc(r):
    return r % L
```

Después de cada paso de Euler hacemos:

```python
r += v * dt
r = aplicar_pbc(r)
```

Pero envolver solamente las posiciones no basta. También hay que calcular correctamente las distancias cerca de los bordes. Por ejemplo, un vórtice en `x = 9.9` y otro en `x = 0.1` no deberían verse separados una distancia `9.8`, sino solamente `0.2`.

Para eso usamos la convención de **minimum image**:

```python
def minimum_image(d):
    return d - L * np.rint(d / L)
```

y calculamos así tanto la interacción vórtice–vórtice como la distancia entre un vórtice y un pin.

Esto nos arregló una de las limitaciones más claras que tenían las primeras simulaciones colectivas y, sobre todo, hizo que los barridos de densidad y filling fraction tuviesen mucho más sentido físico.

Un detalle extra: al representar trayectorias con PBC, un vórtice puede pasar de `x ≈ 10` a `x ≈ 0` de un paso al siguiente. Si se dibujan esos puntos directamente, Matplotlib mete una línea atravesando toda la caja que en realidad no existe. Por eso en las figuras `xy` cortamos únicamente la línea en esos cruces, y para `x(t)` e `y(t)` reconstruimos una trayectoria continua.

No cambia la física del integrador ni las fuerzas que ya teníamos; simplemente dejamos de tener una muestra con vórtices que se nos iban de excursión y no volvían.

---

## Una limitación importante que NO hemos escondido

Los scripts colectivos originales no usan condiciones periódicas de contorno.

Eso significa que, con drives largos, los vórtices pueden salir de la región donde están los centros de pinning. Para estudiar una curva de respuesta básica puede servir como modelo abierto, pero para hacer un estudio serio de **filling fraction / matching** hay que tener cuidado: si los vórtices abandonan la muestra, la interpretación de \(N_v/N_p\) deja de ser tan limpia.

No hemos activado PBC silenciosamente en estos archivos optimizados porque eso **sí cambia el modelo físico**, no es solo una mejora de rendimiento. Para el exploratorio de R4 conviene hacer una versión específica con *minimum image* + wrapping periódico y compararla con esta base.

---

## Sobre el timestep y los tiempos eternos

Reducir `dt` mejora el error de Euler, pero también aumenta el número de pasos. Después de cierto punto, bajar `dt` diez veces puede significar multiplicar el tiempo de cálculo por diez para obtener una diferencia que ya no cambia la conclusión física.

Por eso nuestra idea no es “usar el `dt` más pequeño posible”, sino comprobar convergencia y elegir uno suficientemente pequeño.

El script `Dos vórtices.py` es el que usamos para justificar esto de forma limpia: comparamos contra una referencia independiente y vemos el comportamiento de primer orden de Euler.

---

## Dependencias

Solo hacen falta paquetes bastante estándar:

```bash
pip install numpy scipy matplotlib
```

También dejamos un `requirements.txt` por comodidad.

---

## Qué queda por hacer / siguiente paso

La siguiente ampliación natural es el estudio exploratorio de R4:

- varios valores de \(N_v/N_p\), con más resolución cerca de \(f=1\);
- varios drives, especialmente cerca del depinning;
- varias semillas para el paisaje aleatorio;
- comparación aleatorio / periódico y, en una segunda fase, conforme;
- condiciones periódicas de contorno para que la densidad de vórtices esté bien controlada;
- observables como \(\langle v_\parallel\rangle\), fracción móvil/pinneada y, una vez definido bien el criterio, \(F_{dep}\).

La idea es no buscar “un mínimo bonito” a la fuerza. Si aparece matching, genial. Si bajo nuestros parámetros no aparece una resonancia clara en \(f=1\), eso también es un resultado y hay que decirlo tal cual.

---

## Nota final

Este código ha ido creciendo con el proyecto: primero una partícula, luego dos vórtices, luego pinning, luego drive, luego sistemas colectivos y, finalmente, geometrías distintas. Hay comentarios que son deliberadamente algo informales porque nos ayudan a recordar **por qué** hicimos cada prueba, no solo qué hace cada línea.

Si algo hemos aprendido con esto es que una simulación puede generar una gráfica perfectamente convincente mientras el código está midiendo otra cosa. Así que la filosofía del repositorio es bastante simple: **primero comprobar lo sencillo, luego complicarlo**.
