# -*- coding: utf-8 -*-
# -*- coding: utf-8 -*-
"""
DINÁMICA COLECTIVA DE VÓRTICES
VÓRTICES + PINNING + DRIVE

Modelo:

    eta * v_i = F_i^vv + F_i^pin + F_D

Primera prueba:
    Nv = 16 vórtices
    Np = 36 centros de anclaje
    L = 10

Se hace:

1. Generación de los vórtices.
2. Generación del paisaje de pinning.
3. Relajación CON pinning pero SIN drive.
4. Barrido del módulo F_D.
5. Para cada F_D se descarta el transitorio.
6. Se mide <v_parallel>.
7. Se representan:
       - <v_parallel>(F_D)
       - configuración inicial y relajada
       - trayectorias xy
       - x(t), y(t)
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.special import k1
import time

from patrones_de_anclaje import (
    red_aleatoria,
    red_periodica,
    red_conforme
)


# 1. PARÁMETROS GENERALES
eta = 1.0
dt = 2e-3

# Corte de la interacción K1
cutoff = 6.0

# Tamaño de la muestra
L = 10.0


# 2. TIEMPOS DE SIMULACIÓN

steps_relax = 3000

steps_transitorio = 1000

steps_medida = 2000


# 3. PARÁMETROS DEL PINNING

rp = 0.35
kp = 1.0


# 4. ELEGIR GEOMETRÍA DE PINNING

tipo_pinning = "periodica"

if tipo_pinning == "periodica":

    # 6 x 6 = 36 pins
    pin_centers = red_periodica(n=6)

elif tipo_pinning == "aleatoria":

    # 36 pins aleatorios
    pin_centers = red_aleatoria(n=36)

elif tipo_pinning == "conforme":

    # 6 x 6 = 36 pins transformados
    pin_centers = red_conforme(n=6)

else:

    raise ValueError("Tipo de pinning no reconocido")


Np = len(pin_centers)


# 5. CONFIGURACIÓN INICIAL DE VÓRTICES

rng = np.random.default_rng(1)

# 4 x 4 = 16 vórtices
Nv_side = 12

xv = np.linspace(0.5, 9.5, Nv_side)
yv = np.linspace(0.5, 9.5, Nv_side)

Xv, Yv = np.meshgrid(xv, yv)

r0 = np.c_[
    Xv.ravel(),
    Yv.ravel()
]

# Pequeña perturbación para romper la simetría
r0 += 0.05 * rng.normal(size=r0.shape)

# Por si la perturbación deja algún punto justo fuera, lo devolvemos a la caja.
# Con PBC, salir por un lado equivale a entrar por el opuesto.
r0 = r0 % L

Nv = len(r0)
Np = len(pin_centers)


print("Número de vórtices =", Nv)
print("Número de pins     =", Np)
print("Nv/Np              =", Nv/Np)



# 5B. CONDICIONES PERIÓDICAS DE CONTORNO

def aplicar_pbc(r):
    # Mantiene todas las posiciones dentro de [0, L).
    # Es el apaño sencillo que necesitábamos para que no "se escapen" vórtices.
    return r % L


def minimum_image(d):
    # Entre dos puntos usamos siempre la imagen periódica más cercana.
    # Así un vórtice en x=9.9 puede interactuar con otro en x=0.1
    # como vecinos separados 0.2, no como si estuvieran a 9.8.
    return d - L * np.rint(d / L)


# 6. INTERACCIÓN VÓRTICE-VÓRTICE

def vv_forces(r):

    n = len(r)

    F = np.zeros_like(r)

    for i in range(n):

        for j in range(i + 1, n):

            # Vector de j hacia i usando la imagen periódica más cercana
            d = minimum_image(r[i] - r[j])

            dist = np.linalg.norm(d)

            # Evitamos la singularidad y cortamos
            # interacciones muy lejanas
            if dist < 1e-6 or dist > cutoff:
                continue

            # Fuerza repulsiva K1
            fij = k1(dist) * d / dist

            F[i] += fij
            F[j] -= fij

    return F


# 7. FUERZA DE PINNING

def pin_forces(r):

    F = np.zeros_like(r)

    # Recorremos todos los vórtices
    for i in range(len(r)):

        # Cada vórtice puede interactuar con todos los pins
        for pin in pin_centers:

            # También hacemos periódico el paisaje de pinning
            d = minimum_image(r[i] - pin)

            dist = np.linalg.norm(d)

            # Pozo parabólico truncado
            if dist < rp:

                F[i] += -kp * d

    return F


# 8. RELAJACIÓN SIN DRIVE

r_relajada = r0.copy()


for _ in range(steps_relax):

    Fvv = vv_forces(r_relajada)

    Fpin = pin_forces(r_relajada)

    # Todavía NO hay drive
    Ftotal = Fvv + Fpin

    v = Ftotal / eta

    # Euler explícito
    r_relajada += v * dt
    r_relajada = aplicar_pbc(r_relajada)


# 9. DRIVE

# Dirección del drive.
#
# Empezamos con theta = 0 grados:
# drive horizontal hacia +x.

theta_grados = 0.0

theta = np.deg2rad(theta_grados)

direccion = np.array([
    np.cos(theta),
    np.sin(theta)
])

# Por construcción ya es unitario, pero
# normalizamos igualmente
direccion = direccion / np.linalg.norm(direccion)


# 10. VALORES DEL MÓDULO DEL DRIVE

Drives = np.linspace(
    0.0,
    0.8,
    17
)



# 11. BARRIDO DE DRIVE

results = []

trayectorias = {}


inicio_tiempo = time.perf_counter()


for Fd in Drives:


    # Cada F_D empieza desde LA MISMA configuración relajada

    r = r_relajada.copy()


    # Drive vectorial:
    #
    # F_D = Fd * dirección
    #
    Fdrive = Fd * direccion


    # Guardamos toda la trayectoria
    historia = [r.copy()]


   
    # 11A. TRANSITORIO


    # El sistema se adapta al drive,
    # pero todavía NO medimos.
    for _ in range(steps_transitorio):

        Fvv = vv_forces(r)

        Fpin = pin_forces(r)

        Ftotal = (
            Fvv
            + Fpin
            + Fdrive
        )

        v = Ftotal / eta

        r += v * dt
        r = aplicar_pbc(r)

        historia.append(r.copy())


    # 11B. MEDIDA

    vpar_samples = []


    for _ in range(steps_medida):

        Fvv = vv_forces(r)

        Fpin = pin_forces(r)

        Ftotal = (
            Fvv
            + Fpin
            + Fdrive
        )

        v = Ftotal / eta

        r += v * dt
        r = aplicar_pbc(r)

        historia.append(r.copy())


        # Velocidad paralela al drive

        # Para cada vórtice:
        #
        # v_parallel = v · dirección
        #
        v_parallel = v @ direccion


        # Media espacial sobre todos los vórtices
        vpar_instantanea = np.mean(v_parallel)


        # Guardamos para hacer después
        # la media temporal
        vpar_samples.append(vpar_instantanea)


    # 11C. MEDIA TEMPORAL

    vpar_mean = np.mean(vpar_samples)


    results.append(
        (Fd, vpar_mean)
    )


    trayectorias[Fd] = np.asarray(historia)


fin_tiempo = time.perf_counter()


# 12. RESULTADOS NUMÉRICOS

results = np.asarray(results)


print()
print("    F_D        <v_parallel>")
print("--------------------------------")

for Fd, vpar in results:

    print(
        f"   {Fd:.3f}        {vpar:.6f}"
    )


print()

print(
    f"Tiempo de ejecución = "
    f"{fin_tiempo - inicio_tiempo:.3f} s"
)


# 13. FIGURA: CONFIGURACIÓN INICIAL Y RELAJADA

plt.figure(figsize=(8, 7))


# Dibujamos los pins
for pin in pin_centers:

    circulo = plt.Circle(
        pin,
        rp,
        fill=False,
        linestyle=':',
        alpha=0.4
    )

    plt.gca().add_patch(circulo)


plt.scatter(
    pin_centers[:, 0],
    pin_centers[:, 1],
    marker='+',
    label='Pins'
)


# Posiciones iniciales
plt.scatter(
    r0[:, 0],
    r0[:, 1],
    marker='o',
    label='Vórtices iniciales'
)


# Posiciones después de relajar
plt.scatter(
    r_relajada[:, 0],
    r_relajada[:, 1],
    marker='x',
    label='Vórtices relajados'
)


plt.xlim(0, L)
plt.ylim(0, L)

plt.xlabel('x')
plt.ylabel('y')

plt.title(
    f'Configuración inicial y relajada\n'
    f'Pinning {tipo_pinning}'
)

plt.gca().set_aspect('equal')

plt.grid()
plt.legend()

plt.show()


# ============================================================
# 14. FIGURA PRINCIPAL: <v_parallel>(F_D)
# ============================================================

plt.figure(figsize=(8, 5))


# Resultado con pinning
plt.plot(
    results[:, 0],
    results[:, 1],
    'o-',
    label='Con pinning'
)


# Respuesta libre:
#
# <v_parallel> = F_D / eta
#
plt.plot(
    Drives,
    Drives / eta,
    '--',
    label=r'Sin pinning: $F_D/\eta$'
)


# Referencia:
# un único vórtice en un único pin
Fdep_single = kp * rp


plt.axvline(
    Fdep_single,
    linestyle=':',
    label=rf'$k_pr_p={Fdep_single:.2f}$'
)


plt.xlabel(r'$F_D$')

plt.ylabel(
    r'$\langle v_{\parallel}\rangle$'
)

plt.title(
    f'Respuesta al drive - pinning {tipo_pinning}'
)

plt.grid()
plt.legend()

plt.show()


# ============================================================
# 15. ELEGIR UN DRIVE PARA VER LA DINÁMICA
# ============================================================

Fd_deseado = 0.5


# Buscamos el F_D disponible más próximo
indice = np.argmin(
    np.abs(Drives - Fd_deseado)
)


Fd_grafica = Drives[indice]


historia = trayectorias[Fd_grafica]


t = np.arange(
    len(historia)
) * dt


n_vortices = historia.shape[1]


# Para dibujar en xy cortamos la línea cuando un vórtice cruza un borde periódico.
# La dinámica no cambia: esto es solo para que la gráfica no una x~10 con x~0.
historia_plot = historia.copy()

for i in range(n_vortices):

    saltos = np.any(
        np.abs(np.diff(historia[:, i, :], axis=0)) > L / 2,
        axis=1
    )

    historia_plot[np.where(saltos)[0] + 1, i, :] = np.nan


# Para x(t), y(t) reconstruimos además una trayectoria continua.
# Así se puede ver el desplazamiento acumulado aunque la posición física esté módulo L.
historia_continua = np.empty_like(historia)
historia_continua[0] = historia[0]

for k in range(1, len(historia)):

    dr = minimum_image(
        historia[k] - historia[k - 1]
    )

    historia_continua[k] = historia_continua[k - 1] + dr


# ============================================================
# 16. TRAYECTORIAS EN EL PLANO xy
# ============================================================

plt.figure(figsize=(9, 8))


# Pins
for pin in pin_centers:

    circulo = plt.Circle(
        pin,
        rp,
        fill=False,
        linestyle=':',
        alpha=0.3
    )

    plt.gca().add_patch(circulo)


plt.scatter(
    pin_centers[:, 0],
    pin_centers[:, 1],
    marker='+',
    label='Pins'
)


# Vórtices
for i in range(n_vortices):

    color = f'C{i % 10}'


    # Trayectoria
    plt.plot(
        historia_plot[:, i, 0],
        historia_plot[:, i, 1],
        '-',
        color=color,
        alpha=0.7
    )


    # Posición inicial
    plt.scatter(
        historia[0, i, 0],
        historia[0, i, 1],
        color=color,
        marker='o'
    )


    # Posición final
    plt.scatter(
        historia[-1, i, 0],
        historia[-1, i, 1],
        color=color,
        marker='x'
    )


plt.xlabel('x')
plt.ylabel('y')

plt.title(
    rf'Trayectorias: '
    rf'$F_D={Fd_grafica:.2f}$, '
    rf'$\theta={theta_grados:.0f}^\circ$'
)

plt.grid()

plt.gca().set_aspect('equal')

plt.show()


# ============================================================
# 17. EVOLUCIÓN x(t), y(t)
# ============================================================

plt.figure(figsize=(11, 7))


for i in range(n_vortices):

    color = f'C{i % 10}'


    # x(t)
    plt.plot(
        t,
        historia_continua[:, i, 0],
        color=color,
        linestyle='-',
        alpha=0.8
    )


    # y(t)
    plt.plot(
        t,
        historia_continua[:, i, 1],
        color=color,
        linestyle='--',
        alpha=0.8
    )


plt.xlabel('t')
plt.ylabel('Posición')

plt.title(
    rf'Evolución temporal: '
    rf'$F_D={Fd_grafica:.2f}$'
)

plt.grid()

plt.show()