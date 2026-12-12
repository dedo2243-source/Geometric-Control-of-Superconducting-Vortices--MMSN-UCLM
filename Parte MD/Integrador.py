# -*- coding: utf-8 -*-
"""Partícula sobreamortiguada en 2D.

Este es el caso más simple de todos. Aquí todavía no hay vórtices, ni pinning,
ni historias raras: solo comprobamos que el integrador hace lo que tiene que
hacer antes de empezar a meter física encima.
"""

import numpy as np
from matplotlib import pyplot as plt

eta = 1.0
dt = 1e-3
steps = 10_000

r = np.array([0.0, 0.0], dtype=float)
drive = np.array([0.2, 0.0])

trajectory = np.empty((steps, 2))

for i in range(steps):
    # En sobreamortiguado no hay término de inercia: eta*v = F_total.
    F_total = drive
    v = F_total / eta
    r = r + v * dt
    trajectory[i] = r

# Test físico básico: sin más fuerzas, v_x tiene que ser drive_x / eta.
measured_vx = (trajectory[-1, 0] - trajectory[0, 0]) / ((steps - 1) * dt)

print("vx esperado:", drive[0] / eta)
print("vx medido:  ", measured_vx)

# Solución analítica para comparar visualmente con Euler.
t = np.arange(steps) * dt
x = np.zeros(len(t))

for i in range(len(t)):
    x_0 = 0.0
    t_0 = 0.0
    x[i] = x_0 + (drive[0] / eta) * (t[i] - t_0)

plt.plot(t, x, label="Solución analítica")
plt.plot(t, trajectory[:, 0], "--", label="Euler")
plt.xlabel("t")
plt.ylabel("x(t)")
plt.grid()
plt.legend()
plt.show()
