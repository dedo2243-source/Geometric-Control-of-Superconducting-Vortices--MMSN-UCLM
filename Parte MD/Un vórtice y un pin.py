# -*- coding: utf-8 -*-
"""Un vórtice en un centro de anclaje.

Para un pin parabólico truncado

    F_pin = -kp*d,  si |d| < rp

la fuerza máxima del pozo es

    F_dep = kp*rp

Con los parámetros activos de este archivo, kp = 2.0 y rp = 1.2, así que
F_dep = 2.4. Este script fue creciendo a base de pruebas; he dejado los bloques
comentados porque son justo las comprobaciones que fuimos usando por el camino.
"""

import time
import numpy as np
import matplotlib.pyplot as plt

eta = 1.0
dt = 5e-3
steps = 20000
pin_center = np.array([3.0, 1.0])
rp = 1.2
kp = 2.0


def pin_force(r):
    """Pozo parabólico truncado."""
    d = r - pin_center
    dist = np.linalg.norm(d)
    return -kp * d if dist < rp else np.zeros(2)


def simulate(Fdrive):
    """Drive horizontal; útil para las primeras pruebas 1D del depinning."""
    r = pin_center.copy()
    traj = []

    for _ in range(steps):
        F = pin_force(r) + np.array([Fdrive, 0.0])
        r = r + (F / eta) * dt
        traj.append(r.copy())

    return np.asarray(traj)


# -----------------------------------------------------------------------------
# PRUEBAS QUE FUIMOS HACIENDO CON EL PIN PARABÓLICO
# Las dejo aquí porque sirven para volver atrás sin rehacer nada.
# -----------------------------------------------------------------------------

# Depinning de un vórtice en un pin
# for F in [1.0, 2.0, 2.7]:
#     tr = simulate(F)
#     plt.plot(tr[:, 0], tr[:, 1], label=f"F={F}")
# plt.gca().set_aspect("equal")
# plt.legend(); plt.xlabel("x"); plt.ylabel("y"); plt.grid(True); plt.show()

# x(t)
# for F in [1.0, 2.0, 2.7]:
#     tr = simulate(F)
#     t = np.arange(len(tr)) * dt
#     plt.plot(t, tr[:, 0], label=f"F_D={F}")
# plt.xlabel("t")
# plt.ylabel("x(t)")
# plt.legend()
# plt.grid()
# plt.show()

# <v_x>(F_D)
# F_values = np.linspace(0.0, 3.0, 601)
# vx_mean = []
# for F in F_values:
#     tr = simulate(F)
#     vx = np.diff(tr[:, 0]) / dt
#     inicio = int(0.8 * len(vx))  # media solo cuando ya se ha asentado
#     vx_mean.append(np.mean(vx[inicio:]))
# plt.plot(F_values, vx_mean)
# plt.axvline(kp * rp, linestyle="--", label=r"$F_{dep}=k_pr_p$")
# plt.xlabel(r"$F_D$")
# plt.ylabel(r"$\langle v_x\rangle$")
# plt.legend()
# plt.grid()
# plt.show()

# Test numérico del umbral parabólico
# F = np.linspace(0.0, 3.0, 3001)
# escapa = np.array([
#     np.linalg.norm(simulate(f)[-1] - pin_center) > 5 * rp for f in F
# ])
# F_dep_num = F[escapa].min() if escapa.any() else np.nan
# print(f"F_dep analítico = {kp * rp:.4f}")
# print(f"F_dep numérico  = {F_dep_num:.4f}")
# assert abs(F_dep_num - kp * rp) < 0.01, "umbral incorrecto: revisa pin_force o dt"
# print("OK")

# Para medir tiempos reales si queremos comparar dt o número de pasos.
# inicio = time.perf_counter()
# tr = simulate(2.0)
# fin = time.perf_counter()
# tiempo = fin - inicio
# print(f"Tiempo de ejecución: {tiempo:.2f} s" if tiempo < 60
#       else f"Tiempo de ejecución: {tiempo / 60:.2f} min")


# -----------------------------------------------------------------------------
# EXTENSIÓN: PIN GAUSSIANO
# Aquí el umbral ya no es kp*rp. Para este perfil sale kp*rp/sqrt(e).
# -----------------------------------------------------------------------------

def simulate_depinning(Fmag):
    """Pin parabólico con un drive oblicuo de módulo Fmag."""
    r = pin_center.copy()

    direccion = np.array([1.0, 0.1])
    direccion = direccion / np.linalg.norm(direccion)
    Fdrive = Fmag * direccion

    traj = []

    for _ in range(steps):
        F = pin_force(r) + Fdrive
        r = r + (F / eta) * dt
        traj.append(r.copy())

    return np.asarray(traj)


def pin_force_gauss(r):
    """Pozo suave: misma escala kp, rp, pero sin corte brusco."""
    d = r - pin_center
    dist = np.linalg.norm(d)
    return -kp * d * np.exp(-dist**2 / (2 * rp**2))


def simulate_depinning_gauss(Fmag):
    r = pin_center.copy()

    direccion = np.array([1.0, 0.1])
    direccion = direccion / np.linalg.norm(direccion)
    Fdrive = Fmag * direccion

    traj = []

    for _ in range(steps):
        F = pin_force_gauss(r) + Fdrive
        r = r + (F / eta) * dt
        traj.append(r.copy())

    return np.asarray(traj)


# Test activo del pozo gaussiano.
# Recorremos F de menor a mayor y paramos en el primer escape: para este test
# guardar 3001 simulaciones completas no aportaba nada y nos hacía perder tiempo.
F = np.linspace(0.0, 3.0, 3001)
F_dep_analitico_gauss = kp * rp / np.sqrt(np.e)
F_dep_num = np.nan

for f in F:
    tr = simulate_depinning_gauss(f)
    r_final = tr[-1]
    distancia_final = np.linalg.norm(r_final - pin_center)

    if distancia_final > 5 * rp:
        F_dep_num = f
        break

print(f"F_dep analítico con pozo gaussiano = {F_dep_analitico_gauss:.4f}")
print(f"F_dep numérico                      = {F_dep_num:.4f}")
assert abs(F_dep_num - F_dep_analitico_gauss) < 0.01, \
    "umbral incorrecto: revisa pin_force_gauss o dt"
print("OK")
