# -*- coding: utf-8 -*-
"""Pocos vórtices + drive.

Este es el puente entre el sistema de pocos vórtices y el modelo completo con
pinning. Primero relajamos la configuración y luego hacemos un barrido de F_D.
"""

import numpy as np
from scipy.special import k1
from matplotlib import pyplot as plt

eta = 1.0
dt = 2e-3
cutoff = 6.0

steps_relax = 5000
steps_transitorio = 2000
steps_medida = 5000


def vv_forces(r):
    n = len(r)
    F = np.zeros_like(r)

    for i in range(n):
        for j in range(i + 1, n):
            d = r[i] - r[j]
            dist = np.linalg.norm(d)

            if dist < 1e-6 or dist > cutoff:
                continue

            fij = k1(dist) * d / dist
            F[i] += fij
            F[j] -= fij

    return F


# Cuatro vórtices ligeramente perturbados.
r0 = np.array([[-1., -1.], [1., -1.], [-1., 1.], [1., 1.]])
r0 += 0.05 * np.random.default_rng(1).normal(size=(4, 2))

# Primero relajamos la muestra sin drive.
r_relajada = r0.copy()

for _ in range(steps_relax):
    F = vv_forces(r_relajada)
    v = F / eta
    r_relajada += v * dt

# Barrido de drive. Ojo: aquí Fd sí tiene que entrar en Fdrive.
Drives = np.linspace(0, 1, 11)
results = []
trayectorias = {}

direction = np.array([1.0, 0.0])
direction = direction / np.linalg.norm(direction)

for Fd in Drives:
    r = r_relajada.copy()
    Fdrive = Fd * direction

    # Guardamos la configuración inicial para visualizar luego la evolución.
    historia = [r.copy()]

    # Transitorio: dejamos que el sistema se adapte antes de medir.
    for _ in range(steps_transitorio):
        F = vv_forces(r) + Fdrive
        v = F / eta
        r += v * dt
        historia.append(r.copy())

    # Medida de la velocidad media en x.
    vx_samples = []

    for _ in range(steps_medida):
        F = vv_forces(r) + Fdrive
        v = F / eta
        r += v * dt
        historia.append(r.copy())
        vx_samples.append(np.mean(v[:, 0]))

    vx_mean = np.mean(vx_samples)
    results.append((Fd, vx_mean))
    trayectorias[Fd] = np.asarray(historia)

print(results)

# Elegimos un drive representativo para mirar las trayectorias.
Fd_grafica = 0.5
historia = trayectorias[Fd_grafica]

plt.figure(figsize=(7, 7))

for i in range(4):
    plt.plot(
        historia[:, i, 0],
        historia[:, i, 1],
        "--",
        color=f"C{i}",
        label=f"Vórtice {i + 1}",
    )
    plt.scatter(historia[0, i, 0], historia[0, i, 1], color=f"C{i}", marker="o")
    plt.scatter(historia[-1, i, 0], historia[-1, i, 1], color=f"C{i}", marker="x")

plt.xlabel("x")
plt.ylabel("y")
plt.title(f"Trayectorias para $F_D={Fd_grafica}$")
plt.grid()
plt.legend()
plt.gca().set_aspect("equal")
plt.show()

# Evolución temporal de x e y por separado.
t = np.arange(len(historia)) * dt
plt.figure(figsize=(9, 6))

for i in range(4):
    plt.plot(t, historia[:, i, 0], color=f"C{i}", linestyle="-", label=f"x{i + 1}(t)")
    plt.plot(t, historia[:, i, 1], color=f"C{i}", linestyle="--", label=f"y{i + 1}(t)")

plt.xlabel("t")
plt.ylabel("Posición")
plt.title(f"Evolución temporal para $F_D={Fd_grafica}$")
plt.grid()
plt.legend()
plt.show()
