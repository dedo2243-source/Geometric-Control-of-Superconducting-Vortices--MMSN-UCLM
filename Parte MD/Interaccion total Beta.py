# -*- coding: utf-8 -*-
"""Varios vórtices + pinning + drive.

Modelo:

    eta*v_i = F_i^vv + F_i^pin + F_D

Este sigue siendo un sistema pequeño (4 vórtices y 4 pins), así que aquí no
merece la pena volver el código irreconocible por rascar unas décimas. Lo dejo
muy parecido al que fuimos anotando y solo corrijo lo que sí afectaba al
resultado.
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.special import k1
import time

# Parámetros generales
eta = 1.0
dt = 2e-3
cutoff = 6.0

steps_relax = 5000
steps_transitorio = 2000
steps_medida = 5000

# Pinning
rp = 1.3
kp = 0.8

pin_centers = np.array([
    [-1.0, -1.0],
    [2.5, -1.0],
    [-1.0, 0.8],
    [3.0, 3.4],
])

# Configuración inicial
rng = np.random.default_rng(1)
r0 = np.array([
    [-1., -1.],
    [1., -1.],
    [-1., 1.],
    [1., 1.],
])
r0 += 0.05 * rng.normal(size=(4, 2))


def vv_forces(r):
    F = np.zeros_like(r)

    for i in range(len(r)):
        for j in range(i + 1, len(r)):
            d = r[i] - r[j]
            dist = np.linalg.norm(d)

            if dist < 1e-6 or dist > cutoff:
                continue

            fij = k1(dist) * d / dist
            F[i] += fij
            F[j] -= fij

    return F


def pin_forces(r):
    F = np.zeros_like(r)

    for i in range(len(r)):
        for pin in pin_centers:
            d = r[i] - pin
            dist = np.linalg.norm(d)

            if dist < rp:
                F[i] += -kp * d

    return F


# Relajación sin drive, pero ya con pinning.
r_relajada = r0.copy()

for _ in range(steps_relax):
    Fvv = vv_forces(r_relajada)
    Fpin = pin_forces(r_relajada)
    Ftotal = Fvv + Fpin
    v = Ftotal / eta
    r_relajada += v * dt

# Barrido de drive.
Drives = np.linspace(0.0, 1.0, 21)
results = []
trayectorias = {}

direccion = np.array([1.0, 0.5])
direccion = direccion / np.linalg.norm(direccion)

inicio_tiempo = time.perf_counter()

for Fd in Drives:
    # Todos los drives arrancan desde la misma configuración relajada.
    r = r_relajada.copy()
    Fdrive = Fd * direccion
    historia = [r.copy()]

    # Transitorio: todavía no medimos.
    for _ in range(steps_transitorio):
        Fvv = vv_forces(r)
        Fpin = pin_forces(r)
        Ftotal = Fvv + Fpin + Fdrive
        v = Ftotal / eta
        r += v * dt
        historia.append(r.copy())

    # Medimos la velocidad en la dirección real del drive.
    vpar_samples = []

    for _ in range(steps_medida):
        Fvv = vv_forces(r)
        Fpin = pin_forces(r)
        Ftotal = Fvv + Fpin + Fdrive
        v = Ftotal / eta
        r += v * dt
        historia.append(r.copy())

        v_parallel = v @ direccion
        vpar_samples.append(np.mean(v_parallel))

    vpar_mean = np.mean(vpar_samples)
    results.append((Fd, vpar_mean))
    trayectorias[Fd] = np.asarray(historia)

fin_tiempo = time.perf_counter()
results = np.asarray(results)

print("      F_D        <v_parallel>")
for Fd, vpar in results:
    print(f"     {Fd:.3f}          {vpar:.6f}")
print()
print(f"Tiempo de ejecución = {fin_tiempo - inicio_tiempo:.3f} s")

# Figura 1: respuesta al drive.
plt.figure(figsize=(7, 5))
plt.plot(results[:, 0], results[:, 1], "o-", label="Con pinning")
plt.plot(Drives, Drives / eta, "--", label=r"Sin pinning: $F_D/\eta$")

Fdep_single = kp * rp
plt.axvline(Fdep_single, linestyle=":", label=r"$k_pr_p$ (1 vórtice, 1 pin)")

plt.xlabel(r"$F_D$")
plt.ylabel(r"$\langle v_{\parallel}\rangle$")
plt.title("Respuesta al drive con pinning")
plt.grid()
plt.legend()
plt.show()

# Elegimos un drive para mirar el movimiento con más detalle.
Fd_deseado = 0.5
indice = np.argmin(np.abs(Drives - Fd_deseado))
Fd_grafica = Drives[indice]
historia = trayectorias[Fd_grafica]
t = np.arange(len(historia)) * dt
n_vortices = historia.shape[1]

# Figura 2: trayectorias xy.
plt.figure(figsize=(8, 7))

for pin in pin_centers:
    circle = plt.Circle(pin, rp, fill=False, linestyle=":")
    plt.gca().add_patch(circle)
    plt.scatter(pin[0], pin[1], marker="+")

for i in range(n_vortices):
    plt.plot(
        historia[:, i, 0], historia[:, i, 1], "--",
        color=f"C{i}", label=f"Vórtice {i + 1}",
    )
    plt.scatter(historia[0, i, 0], historia[0, i, 1], color=f"C{i}", marker="o")
    plt.scatter(historia[-1, i, 0], historia[-1, i, 1], color=f"C{i}", marker="x")

plt.xlabel("x")
plt.ylabel("y")
plt.title(rf"Trayectorias con pinning, $F_D={Fd_grafica:.2f}$")
plt.grid()
plt.legend()
plt.gca().set_aspect("equal")
plt.show()

# Figura 3: x(t) e y(t).
plt.figure(figsize=(10, 6))

for i in range(n_vortices):
    plt.plot(t, historia[:, i, 0], color=f"C{i}", linestyle="-", label=rf"$x_{i + 1}(t)$")
    plt.plot(t, historia[:, i, 1], color=f"C{i}", linestyle="--", label=rf"$y_{i + 1}(t)$")

plt.xlabel("t")
plt.ylabel("Posición")
plt.title(rf"Evolución temporal, $F_D={Fd_grafica:.2f}$")
plt.grid()
plt.legend()
plt.show()
