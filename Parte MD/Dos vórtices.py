# -*- coding: utf-8 -*-
"""Dos vórtices en una película se repelen.

En unidades reducidas (lambda = 1), la fuerza de par tiene módulo K1(r), con
K1 la Bessel modificada de segunda especie. Como estamos en dinámica
sobreamortiguada, eta*v = F.

Por simetría, si empezamos en +-r0/2 sobre x, la separación cumple exactamente

    dr/dt = 2 K1(r) / eta

La gracia de este script es comparar esa EDO con nuestro Euler. Si no casan,
no tiene sentido seguir complicando el modelo.
"""

import numpy as np
from matplotlib import pyplot as plt
from scipy.special import k1
from scipy.integrate import solve_ivp

eta = 1.0
r0 = 2.0
T = 5.0

# Referencia independiente: EDO exacta de la separación.
sol = solve_ivp(
    lambda t, r: 2 * k1(r[0]) / eta,
    [0, T],
    [r0],
    rtol=1e-10,
    atol=1e-12,
    dense_output=True,
)
r_ref = sol.y[0, -1]


def simular(dt):
    """Integra dos vórtices con el mismo Euler que usamos después."""
    p = np.array([[-r0 / 2, 0.0], [r0 / 2, 0.0]])
    n_steps = int(round(T / dt))

    tiempos = np.zeros(n_steps + 1)
    x1 = np.zeros(n_steps + 1)
    x2 = np.zeros(n_steps + 1)
    x1[0] = p[0, 0]
    x2[0] = p[1, 0]

    for _ in range(n_steps):
        d = p[1] - p[0]
        dist = np.linalg.norm(d)
        f = k1(dist) * d / dist  # repulsiva: los dos se separan

        p[1] += (f / eta) * dt
        p[0] -= (f / eta) * dt

        tiempos[_ + 1] = (_ + 1) * dt
        x1[_ + 1] = p[0, 0]
        x2[_ + 1] = p[1, 0]

    return np.linalg.norm(p[1] - p[0]), tiempos, x1, x2


# Referencia continua para la gráfica.
t_ref = np.linspace(0, T, 1000)
r_ref_t = sol.sol(t_ref)[0]
x1_ref = -r_ref_t / 2
x2_ref = r_ref_t / 2

# Una corrida representativa con Euler.
dt = 1e-2
R, t_euler, x1_euler, x2_euler = simular(dt)

plt.figure(figsize=(8, 5))
plt.plot(t_ref, x1_ref, label="Vórtice 1 - solve_ivp")
plt.plot(t_ref, x2_ref, label="Vórtice 2 - solve_ivp")
plt.plot(t_euler, x1_euler, "--", label="Vórtice 1 - Euler")
plt.plot(t_euler, x2_euler, "--", label="Vórtice 2 - Euler")
plt.xlabel("t")
plt.ylabel("x(t)")
plt.legend()
plt.grid()
plt.show()

# Convergencia de primer orden: al dividir dt por 10, el error cae ~10 veces.
prev = None
for dt in [1e-2, 1e-3, 1e-4]:
    r = simular(dt)[0]
    err = abs(r - r_ref) / r_ref
    flecha = "" if prev is None else f"   (x{prev / err:.1f} mejor)"
    print(f" {dt:<9.0e} {r:.8f}      {err:.3e}{flecha}")
    prev = err
