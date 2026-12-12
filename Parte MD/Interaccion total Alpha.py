# -*- coding: utf-8 -*-
"""DINÁMICA COLECTIVA DE VÓRTICES
VÓRTICES + PINNING + DRIVE

Modelo:

    eta*v_i = F_i^vv + F_i^pin + F_D

Este es el script que más guerra daba cuando subíamos el número de vórtices.
La estructura física sigue siendo la misma que en los códigos pequeños:
relajación -> transitorio -> medida -> gráficas.

La diferencia es que aquí sí merece la pena optimizar en serio. Las fuerzas
vórtice-vórtice y vórtice-pin se calculan con NumPy en bloque, en vez de hacer
los dos bucles internos en Python. Los bucles temporales se mantienen tal cual,
porque son justamente la integración de Euler que queremos estudiar.
"""

import time
import numpy as np
import matplotlib.pyplot as plt
from scipy.special import k1

from patrones_de_anclaje import red_aleatoria, red_periodica, red_conforme


# =============================================================================
# 1. PARÁMETROS GENERALES
# =============================================================================

eta = 1.0
dt = 2e-3
cutoff = 6.0
L = 10.0

# Tiempos de simulación. Estos son los que más afectan al tiempo total.
steps_relax = 3000
steps_transitorio = 1000
steps_medida = 2000

# Pinning
rp = 0.35
kp = 1.0


# =============================================================================
# 2. PAISAJE DE PINNING
# =============================================================================

tipo_pinning = "periodica"

if tipo_pinning == "periodica":
    pin_centers = red_periodica(n=6)      # 6 x 6 = 36 pins
elif tipo_pinning == "aleatoria":
    pin_centers = red_aleatoria(n=36)     # mismo número de pins
elif tipo_pinning == "conforme":
    pin_centers = red_conforme(n=6)       # misma cantidad, distinta geometría
else:
    raise ValueError("Tipo de pinning no reconocido")

Np = len(pin_centers)


# =============================================================================
# 3. CONFIGURACIÓN INICIAL DE VÓRTICES
# =============================================================================

rng = np.random.default_rng(1)

# Ojo: 12 x 12 = 144 vórtices. En una versión anterior el comentario decía 4x4
# y nos podía despistar bastante al mirar Nv/Np.
Nv_side = 12

xv = np.linspace(0.5, 9.5, Nv_side)
yv = np.linspace(0.5, 9.5, Nv_side)
Xv, Yv = np.meshgrid(xv, yv)
r0 = np.c_[Xv.ravel(), Yv.ravel()]

# Rompemos un poco la simetría perfecta de la malla inicial.
r0 += 0.05 * rng.normal(size=r0.shape)

Nv = len(r0)

print("Número de vórtices =", Nv)
print("Número de pins     =", Np)
print("Nv/Np              =", Nv / Np)


# =============================================================================
# 4. FUERZAS
# =============================================================================

def vv_forces(r):
    """Fuerza vórtice-vórtice, vectorizada.

    Es la misma suma de pares que usábamos antes, solo que NumPy construye de
    golpe todos los vectores r_i-r_j. Para Nv grande se nota muchísimo.
    """
    d = r[:, None, :] - r[None, :, :]
    dist = np.linalg.norm(d, axis=2)

    mask = (dist >= 1e-6) & (dist <= cutoff)

    factor = np.zeros_like(dist)
    factor[mask] = k1(dist[mask]) / dist[mask]

    return np.sum(factor[:, :, None] * d, axis=1)


def pin_forces(r):
    """Fuerza total de todos los pins sobre todos los vórtices."""
    d = r[:, None, :] - pin_centers[None, :, :]

    # Para saber si estamos dentro del pin no hace falta calcular la raíz.
    dist2 = np.sum(d * d, axis=2)
    mask = dist2 < rp**2

    return -kp * np.sum(d * mask[:, :, None], axis=1)


# =============================================================================
# 5. RELAJACIÓN SIN DRIVE
# =============================================================================

r_relajada = r0.copy()

for _ in range(steps_relax):
    Fvv = vv_forces(r_relajada)
    Fpin = pin_forces(r_relajada)
    Ftotal = Fvv + Fpin
    v = Ftotal / eta
    r_relajada += v * dt


# =============================================================================
# 6. DRIVE
# =============================================================================

# Empezamos horizontal. Si luego queremos barrer ángulos, solo hay que cambiar
# theta_grados; el resto del código no se entera.
theta_grados = 0.0
theta = np.deg2rad(theta_grados)
direccion = np.array([np.cos(theta), np.sin(theta)])
direccion = direccion / np.linalg.norm(direccion)

Drives = np.linspace(0.0, 0.8, 17)

# Solo usamos una trayectoria completa para las figuras. Antes guardábamos las
# 17 y con muchos vórtices eso era memoria tirada a la basura.
Fd_deseado = 0.5
indice = np.argmin(np.abs(Drives - Fd_deseado))
Fd_grafica = Drives[indice]

results = []
trayectorias = {}

inicio_tiempo = time.perf_counter()


# =============================================================================
# 7. BARRIDO DE DRIVE
# =============================================================================

for Fd in Drives:
    # Comparación limpia: todos los drives empiezan desde la misma relajación.
    r = r_relajada.copy()
    Fdrive = Fd * direccion

    guardar_historia = np.isclose(Fd, Fd_grafica)
    historia = [r.copy()] if guardar_historia else None

    # -------------------------------------------------------------------------
    # 7A. TRANSITORIO
    # -------------------------------------------------------------------------
    for _ in range(steps_transitorio):
        Fvv = vv_forces(r)
        Fpin = pin_forces(r)
        Ftotal = Fvv + Fpin + Fdrive
        v = Ftotal / eta
        r += v * dt

        if guardar_historia:
            historia.append(r.copy())

    # -------------------------------------------------------------------------
    # 7B. MEDIDA
    # -------------------------------------------------------------------------
    # Acumulamos la media directamente: no hace falta crear una lista enorme.
    vpar_suma = 0.0

    for _ in range(steps_medida):
        Fvv = vv_forces(r)
        Fpin = pin_forces(r)
        Ftotal = Fvv + Fpin + Fdrive
        v = Ftotal / eta
        r += v * dt

        v_parallel = v @ direccion
        vpar_suma += np.mean(v_parallel)

        if guardar_historia:
            historia.append(r.copy())

    vpar_mean = vpar_suma / steps_medida
    results.append((Fd, vpar_mean))

    if guardar_historia:
        trayectorias[Fd] = np.asarray(historia)


fin_tiempo = time.perf_counter()
results = np.asarray(results)


# =============================================================================
# 8. RESULTADOS NUMÉRICOS
# =============================================================================

print()
print("    F_D        <v_parallel>")
print("--------------------------------")

for Fd, vpar in results:
    print(f"   {Fd:.3f}        {vpar:.6f}")

print()
print(f"Tiempo de ejecución = {fin_tiempo - inicio_tiempo:.3f} s")


# =============================================================================
# 9. CONFIGURACIÓN INICIAL Y RELAJADA
# =============================================================================

plt.figure(figsize=(8, 7))

for pin in pin_centers:
    circulo = plt.Circle(pin, rp, fill=False, linestyle=":", alpha=0.4)
    plt.gca().add_patch(circulo)

plt.scatter(pin_centers[:, 0], pin_centers[:, 1], marker="+", label="Pins")
plt.scatter(r0[:, 0], r0[:, 1], marker="o", label="Vórtices iniciales")
plt.scatter(r_relajada[:, 0], r_relajada[:, 1], marker="x", label="Vórtices relajados")

plt.xlim(0, L)
plt.ylim(0, L)
plt.xlabel("x")
plt.ylabel("y")
plt.title(f"Configuración inicial y relajada\nPinning {tipo_pinning}")
plt.gca().set_aspect("equal")
plt.grid()
plt.legend()
plt.show()


# =============================================================================
# 10. FIGURA PRINCIPAL: <v_parallel>(F_D)
# =============================================================================

plt.figure(figsize=(8, 5))
plt.plot(results[:, 0], results[:, 1], "o-", label="Con pinning")

# Referencia libre: si el pinning deja de importar, nos acercamos a esta recta.
plt.plot(Drives, Drives / eta, "--", label=r"Sin pinning: $F_D/\eta$")

# Umbral de un único vórtice en un pin aislado; aquí solo es una referencia.
Fdep_single = kp * rp
plt.axvline(Fdep_single, linestyle=":", label=rf"$k_pr_p={Fdep_single:.2f}$")

plt.xlabel(r"$F_D$")
plt.ylabel(r"$\langle v_{\parallel}\rangle$")
plt.title(f"Respuesta al drive - pinning {tipo_pinning}")
plt.grid()
plt.legend()
plt.show()


# =============================================================================
# 11. TRAYECTORIAS PARA UN DRIVE REPRESENTATIVO
# =============================================================================

historia = trayectorias[Fd_grafica]
t = np.arange(len(historia)) * dt
n_vortices = historia.shape[1]

plt.figure(figsize=(9, 8))

for pin in pin_centers:
    circulo = plt.Circle(pin, rp, fill=False, linestyle=":", alpha=0.3)
    plt.gca().add_patch(circulo)

plt.scatter(pin_centers[:, 0], pin_centers[:, 1], marker="+", label="Pins")

for i in range(n_vortices):
    color = f"C{i % 10}"
    plt.plot(historia[:, i, 0], historia[:, i, 1], "-", color=color, alpha=0.7)
    plt.scatter(historia[0, i, 0], historia[0, i, 1], color=color, marker="o")
    plt.scatter(historia[-1, i, 0], historia[-1, i, 1], color=color, marker="x")

plt.xlabel("x")
plt.ylabel("y")
plt.title(rf"Trayectorias: $F_D={Fd_grafica:.2f}$, $\theta={theta_grados:.0f}^\circ$")
plt.grid()
plt.gca().set_aspect("equal")
plt.show()


# =============================================================================
# 12. EVOLUCIÓN x(t), y(t)
# =============================================================================

plt.figure(figsize=(11, 7))

for i in range(n_vortices):
    color = f"C{i % 10}"
    plt.plot(t, historia[:, i, 0], color=color, linestyle="-", alpha=0.8)
    plt.plot(t, historia[:, i, 1], color=color, linestyle="--", alpha=0.8)

plt.xlabel("t")
plt.ylabel("Posición")
plt.title(rf"Evolución temporal: $F_D={Fd_grafica:.2f}$")
plt.grid()
plt.show()
