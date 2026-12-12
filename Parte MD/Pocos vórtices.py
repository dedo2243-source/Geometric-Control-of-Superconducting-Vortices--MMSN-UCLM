# -*- coding: utf-8 -*-
"""Modelo reducido: unos pocos vórtices sobreamortiguados con repulsión K1.

Aquí no metemos todavía pinning ni drive. La idea es ver primero que un sistema
pequeño de vórtices se relaja de forma razonable antes de pasar al caso grande.
Unidades reducidas: lambda = f0 = eta = 1.
"""

import numpy as np
from scipy.special import k1
from matplotlib import pyplot as plt

eta = 1.0
dt = 2e-3
cutoff = 6.0


def vv_forces(r):
    """Fuerza total vórtice-vórtice sobre cada partícula."""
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


# Cuatro vórtices ligeramente perturbados para no dejar una simetría perfecta.
r = np.array([[-1., -1.], [1., -1.], [-1., 1.], [1., 1.]])
r += 0.05 * np.random.default_rng(1).normal(size=(4, 2))

r_inicial = r.copy()
historia = [r.copy()]

for step in range(5000):
    r += vv_forces(r) / eta * dt
    historia.append(r.copy())

historia = np.asarray(historia)

plt.figure()
plt.scatter(r_inicial[:, 0], r_inicial[:, 1], label="Inicial")
plt.scatter(r[:, 0], r[:, 1], label="Final")

for i in range(len(r)):
    plt.plot(
        [r_inicial[i, 0], r[i, 0]],
        [r_inicial[i, 1], r[i, 1]],
        "--",
    )

plt.xlabel("x")
plt.ylabel("y")
plt.legend()
plt.grid(True)
plt.gca().set_aspect("equal")
plt.show()

t = np.arange(len(historia)) * dt

plt.figure()
for i in range(len(r)):
    plt.plot(t, historia[:, i, 0], label=f"Vórtice {i + 1}")
plt.xlabel("t")
plt.ylabel("x(t)")
plt.legend()
plt.grid(True)
plt.show()

plt.figure()
for i in range(len(r)):
    plt.plot(t, historia[:, i, 1], label=f"Vórtice {i + 1}")
plt.xlabel("t")
plt.ylabel("y(t)")
plt.legend()
plt.grid(True)
plt.show()

print(r)
