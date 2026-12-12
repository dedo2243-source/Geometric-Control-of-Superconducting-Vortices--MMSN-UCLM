# Parte pyTDGL — R3 · Current crowding y nucleación

Esta parte del proyecto cambia bastante la pregunta respecto a dinámica molecular.

En MD suponemos que el vórtice **ya existe** y seguimos su movimiento. Aquí usamos `pyTDGL` para mirar directamente el estado superconductor y estudiar qué ocurre **antes**: cómo se reparte la corriente, dónde se debilita el parámetro de orden y en qué zonas puede aparecer primero un evento disipativo o un vórtice.

La idea general es comparar geometrías sencillas y ver qué cambia cuando obligamos a la corriente a pasar por zonas más estrechas o alrededor de obstáculos.

---

## Qué estamos simulando

Los dos códigos usan una película superconductora de tipo II con:

```text
xi = 0.5 um
lambda = 2.0 um
d = 0.1 um
```

Con estos valores,

\[
\kappa=\frac{\lambda}{\xi}=4>\frac{1}{\sqrt{2}},
\]

así que estamos en el régimen tipo II que nos interesa para trabajar con vórtices.

La tira tiene aproximadamente:

```text
width  = 5 um
length = 20 um
```

La corriente entra por el terminal superior (`source`) y sale por el inferior (`drain`). Además colocamos dos `probe_points` dentro de la muestra, que hacen un poco de “sondas virtuales”: nos permiten seguir diferencias de potencial y de fase durante la simulación.

---

## Los dos archivos de esta parte

### `tira_con _ sin_constriccion.txt`

Es el código más explicado y el que usamos como base para entender qué está haciendo `pyTDGL`.

Dentro están preparadas dos geometrías:

- **tira recta**, que funciona como referencia;
- **tira con constricción suave**, donde la anchura disminuye en el centro mediante una gaussiana.

Para cambiar de una a otra simplemente se activa el bloque correspondiente y se comenta el otro. Lo dejamos así porque durante las pruebas nos resultaba más cómodo comparar exactamente los mismos parámetros cambiando solo la geometría.

La constricción se controla principalmente con:

```python
neck_width = 2.0
sigma = 2.0
```

`neck_width` fija la anchura mínima y `sigma` cuánto se extiende suavemente la constricción.

### `tira_constriccion_rombos.txt`

Es una extensión de la geometría anterior. Además de la constricción se introducen dos huecos con forma de rombo, uno arriba y otro abajo del centro.

Aquí queríamos forzar todavía más la redistribución de corriente y tener una geometría donde resulte fácil localizar visualmente zonas de concentración de corriente.

Los rombos se crean rotando cuadrados 45 grados y se pasan al dispositivo como `holes`.

---

## La malla: una parte que al principio parece secundaria y luego no lo es tanto

`pyTDGL` resuelve ecuaciones diferenciales sobre la geometría, así que primero discretiza la película con una **malla triangular**.

En nuestros códigos usamos:

```python
device.make_mesh(max_edge_length=xi / 2, smooth=100)
```

Es decir, relacionamos el tamaño máximo de los elementos con la longitud de coherencia. Esto importa porque no tendría mucho sentido intentar estudiar variaciones espaciales de `|psi|` usando una malla demasiado basta para resolverlas.

También hay una parte bastante práctica: cuanto más fina hacemos la malla, mejor resolución espacial tenemos, pero más tarda la simulación. Aquí vuelve a aparecer el mismo equilibrio que vimos en MD con el timestep: más resolución no siempre compensa si la conclusión física ya no cambia.

---

## Qué miramos después de resolver

Una vez termina `tdgl.solve`, no nos interesa simplemente saber que “ha corrido”. Miramos varias cosas.

### 1. Densidad de corriente

```python
solution.plot_currents()
```

Esto nos permite ver **por dónde circula la corriente y cómo se redistribuye**.

Es especialmente importante al comparar tira recta y constricción. En una región más estrecha la corriente tiene menos espacio disponible y puede aparecer *current crowding*: una concentración local de densidad de corriente.

### 2. Parámetro de orden

```python
solution.plot_order_parameter()
```

Aquí observamos dónde la superconductividad permanece fuerte y dónde empieza a debilitarse.

Lo que nos interesa especialmente es relacionar zonas de corriente elevada con una caída local de `|psi|`. Esa conexión es la que nos permite pasar de “la corriente se concentra aquí” a “esta zona puede ser más susceptible de nucleación o disipación”.

### 3. Dinámica entre las sondas

```python
solution.dynamics.plot()
```

Con esto podemos seguir la diferencia de potencial y la diferencia de fase entre los dos `probe_points`.

Es útil porque una imagen final puede esconder bastante información temporal.

### 4. GIF de la evolución

Por eso añadimos también una animación con:

```python
create_animation(..., quantities=("order_parameter", "phase"))
```

El GIF nos permite ver la evolución completa de `|psi|` y de la fase, y detectar eventos que podrían aparecer y desaparecer antes del último frame.

Esto nos pasó conceptualmente igual que en MD con las trayectorias: mirar solo el estado final puede hacer que te pierdas justo la parte interesante de la dinámica.

---

## Qué queremos comparar en R3

La idea de esta rama no es simplemente hacer una simulación bonita de `pyTDGL`.

Queremos comparar, manteniendo el resto lo más controlado posible:

- tira recta vs constricción;
- distribución de `J(x,y)`;
- dónde aparece el máximo local de corriente;
- evolución del mínimo de `|psi|` al aumentar la corriente;
- localización del primer evento;
- corriente umbral en cada geometría.

La cadena física que buscamos es aproximadamente:

\[
\text{geometría}
\rightarrow
J_{\rm local}\uparrow
\rightarrow
|\psi|\downarrow
\rightarrow
\text{nucleación / disipación}.
\]

Eso es lo que conecta R3 con el resto del trabajo: la geometría no solo puede decidir **cómo se mueve** un vórtice, sino también **dónde empieza a debilitarse el estado superconductor**.

---

## Cosas prácticas que conviene recordar

- Los resultados se guardan en la carpeta `pytdgl_output/`.
- Los dos scripts usan actualmente el nombre `straight-strip-zero-field.h5` para la salida. Si se ejecutan en la misma carpeta, conviene acordarse de guardar o renombrar el resultado que queramos conservar antes de lanzar el siguiente.
- Algo parecido ocurre con `constriccion.gif`: el último que se genere puede sustituir al anterior.
- Una imagen de `plot_order_parameter()` representa un estado concreto; para estudiar eventos transitorios es mejor mirar también el GIF y la dinámica.
- Si cambiamos geometría, corriente o malla, intentamos cambiar **una cosa cada vez**. Si no, luego cuesta bastante saber qué ha provocado realmente la diferencia.

---

## Dependencias

Esta parte necesita principalmente:

```text
pyTDGL / tdgl
numpy
matplotlib
Pillow
```

La documentación y el artículo de `pyTDGL` están incluidos en la bibliografía general del proyecto.

---

## En una frase

En esta parte dejamos de preguntar “¿cómo se mueve un vórtice que ya está ahí?” y pasamos a preguntar:

> **¿cómo modifica la geometría la corriente local y dónde empieza a fallar antes el estado superconductor?**

Ese es el papel de R3 dentro del proyecto.
