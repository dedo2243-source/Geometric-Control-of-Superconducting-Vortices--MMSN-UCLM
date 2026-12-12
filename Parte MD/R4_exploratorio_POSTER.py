# -*- coding: utf-8 -*-
"""R4 · exploratorio final: filling × drive × paisaje.

La idea aquí es separar bien R4 de R2. R2 pregunta qué pasa cuando subimos el
Drive en un paisaje dado. Aquí preguntamos otra cosa: cómo cambia el pinning
cuando varían A LA VEZ la densidad de vórtices y la geometría del paisaje.

Qué añadimos respecto al código base:
- PBC, para que Nv/Np siga significando lo mismo durante toda la simulación.
- varias semillas para el paisaje aleatorio.
- un mapa filling × drive.
- un barrido fino alrededor de Nv/Np = 1 para buscar matching sin forzarlo.

El modelo físico sigue siendo el mismo:
    eta*v_i = F_i^vv + F_i^pin + F_D
"""

import time
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy.special import k1
from numba import njit

# =============================================================================
# 1. PARÁMETROS
# =============================================================================
eta = 1.0
L = 10.0
dt = 2e-3
cutoff = 6.0
rp = 0.35
kp = 1.0
Np = 36

# Ventanas largas: con las cortas nos comimos transitorios y salían cosas raras.
steps_relax = 3000
steps_transitorio = 2500
steps_medida = 5000

# Malla más barata para el mapa 2D.
fill_map_obj = np.array([0.25, 0.50, 2/3, 0.80, 1.00, 1.20, 1.50, 1.75, 2.00])
drives_map = np.array([0.00, 0.12, 0.20, 0.28, 0.36, 0.46, 0.70])

# Malla fina para mirar con lupa el entorno de f=1.
fill_match_obj = np.array([
    0.25, 1/3, 0.50, 2/3, 0.80, 0.90, 1.00,
    1.10, 1.20, 4/3, 1.50, 1.75, 2.00
])
drives_match = np.array([0.12, 0.28])

semillas_random = [3, 17, 41]
DIRECCION = np.array([1.0, 0.0])

# Si ya tenemos el .npz, podemos retocar figuras sin repetir todo el barrido.
RECALCULAR = False
ARCHIVO_DATOS = Path("R4_exploratorio_FINAL_datos.npz")


# =============================================================================
# 2. PBC
# =============================================================================
def aplicar_pbc(r):
    return r % L


def minimum_image_np(d):
    return d - L * np.rint(d / L)


# =============================================================================
# 3. PAISAJES
# =============================================================================
def red_periodica(n=6):
    a = L / n
    x, y = np.meshgrid(np.arange(n)*a + a/2, np.arange(n)*a + a/2)
    y[:, 1::2] += a/2
    return np.c_[x.ravel(), y.ravel() % L]


def red_aleatoria(seed, n=Np):
    return np.random.default_rng(seed).uniform(0, L, size=(n, 2))


def red_conforme(n=6, alpha=0.30):
    # La misma transformación que ya usábamos en patrones_de_anclaje.py.
    a = 1.0
    xs = (np.arange(n) - n/2) * a
    ys = np.arange(n) * a * np.sqrt(3)/2
    X, Y = np.meshgrid(xs, ys)
    X[1::2] += a/2
    z = X + 1j*Y
    w = np.exp(alpha*z) / alpha
    p = np.c_[w.real.ravel(), w.imag.ravel()]
    p -= p.min(0)
    p /= p.max(0)
    return aplicar_pbc(p * (L - 1e-9))


# =============================================================================
# 4. CONFIGURACIÓN INICIAL DE VÓRTICES
# =============================================================================
def vortices_iniciales(Nv, seed=1):
    """Distribución casi uniforme y reproducible para no favorecer un paisaje."""
    n = int(np.ceil(np.sqrt(Nv)))
    a = L / n
    x, y = np.meshgrid(np.arange(n)*a + a/2, np.arange(n)*a + a/2)
    puntos = np.c_[x.ravel(), y.ravel()]

    rng = np.random.default_rng(seed + Nv)
    ids = rng.choice(len(puntos), size=Nv, replace=False)
    r = puntos[ids].copy()
    r += 0.03 * rng.normal(size=r.shape)
    return aplicar_pbc(r)


# =============================================================================
# 5. K1 TABULADA + NUMBA
# =============================================================================
# Este barrido hace millones de evaluaciones de K1. La tabulamos una vez y luego
# interpolamos. En pruebas frente a scipy.special.k1 el error relativo queda muy
# por debajo de lo que se ve en las curvas, y el ahorro de tiempo es enorme.
rmin_tabla = 1e-3
r_tabla = np.linspace(rmin_tabla, cutoff, 30000)
k1_tabla = k1(r_tabla)
dr_tabla = r_tabla[1] - r_tabla[0]


@njit(cache=True)
def k1_interp(r, tabla, rmin, dr):
    if r < rmin:
        return 1.0 / r  # K1(r) ~ 1/r para r muy pequeño

    x = (r - rmin) / dr
    i = int(x)
    if i >= len(tabla) - 1:
        return tabla[-1]

    f = x - i
    return tabla[i]*(1.0-f) + tabla[i+1]*f


@njit(cache=True)
def fuerzas_sin_drive(r, pins, tabla, rmin, dr):
    n = r.shape[0]
    F = np.zeros_like(r)

    # vórtice-vórtice
    for i in range(n):
        for j in range(i+1, n):
            dx = r[i, 0] - r[j, 0]
            dy = r[i, 1] - r[j, 1]
            dx -= L * np.rint(dx / L)
            dy -= L * np.rint(dy / L)
            dist2 = dx*dx + dy*dy

            if 1e-12 < dist2 <= cutoff*cutoff:
                dist = np.sqrt(dist2)
                mag = k1_interp(dist, tabla, rmin, dr) / dist
                fx = mag * dx
                fy = mag * dy
                F[i, 0] += fx
                F[i, 1] += fy
                F[j, 0] -= fx
                F[j, 1] -= fy

    # vórtice-pin
    for i in range(n):
        for p in range(pins.shape[0]):
            dx = r[i, 0] - pins[p, 0]
            dy = r[i, 1] - pins[p, 1]
            dx -= L * np.rint(dx / L)
            dy -= L * np.rint(dy / L)

            if dx*dx + dy*dy < rp*rp:
                F[i, 0] -= kp * dx
                F[i, 1] -= kp * dy

    return F


@njit(cache=True)
def envolver_inplace(r):
    for i in range(r.shape[0]):
        r[i, 0] = r[i, 0] % L
        r[i, 1] = r[i, 1] % L


# =============================================================================
# 6. RELAJACIÓN Y MEDIDA
# =============================================================================
def relajar(r0, pins):
    r = r0.copy()

    for _ in range(steps_relax):
        v = fuerzas_sin_drive(r, pins, k1_tabla, rmin_tabla, dr_tabla) / eta
        r += v * dt
        envolver_inplace(r)

    return r


def medir_drive(r_relajada, pins, Fd):
    r = r_relajada.copy()
    Fdrive = Fd * DIRECCION

    # Primero dejamos que el sistema se adapte al drive.
    for _ in range(steps_transitorio):
        F = fuerzas_sin_drive(r, pins, k1_tabla, rmin_tabla, dr_tabla)
        v = (F + Fdrive) / eta
        r += v * dt
        envolver_inplace(r)

    # Luego sí medimos.
    suma = 0.0

    for _ in range(steps_medida):
        F = fuerzas_sin_drive(r, pins, k1_tabla, rmin_tabla, dr_tabla)
        v = (F + Fdrive) / eta
        r += v * dt
        envolver_inplace(r)
        suma += np.mean(v @ DIRECCION)

    return suma / steps_medida


# =============================================================================
# 7. UN PAISAJE COMPLETO
# =============================================================================
def simular_paisaje(pins, etiqueta):
    """Calcula solo los puntos que luego usamos en las figuras.

    La gracia está aquí: no hacemos una malla 13x12 enorme. Para el mapa usamos
    9 fillings; para el matching añadimos solo cuatro fillings extra y dos drives.
    Resultado: misma historia física y bastante menos tiempo tirado.
    """
    fill_match = np.rint(fill_match_obj * len(pins)).astype(int) / len(pins)
    fill_map = np.rint(fill_map_obj * len(pins)).astype(int) / len(pins)

    Nv_match = np.rint(fill_match_obj * len(pins)).astype(int)
    Nv_map = set(np.rint(fill_map_obj * len(pins)).astype(int).tolist())

    mapa = np.full((len(fill_map), len(drives_map)), np.nan)
    matching = np.full((len(fill_match), len(drives_match)), np.nan)

    # Para colocar cada resultado donde toca.
    idx_map = {int(Nv): i for i, Nv in enumerate(np.rint(fill_map_obj*len(pins)).astype(int))}

    for i, Nv in enumerate(Nv_match):
        r_relajada = relajar(vortices_iniciales(int(Nv)), pins)

        # Los fillings del mapa llevan los siete drives.
        # Como 0.12 y 0.28 también son los cortes de matching, reutilizamos esos
        # resultados y no hacemos la misma simulación dos veces.
        valores_mapa = {}

        if int(Nv) in Nv_map:
            im = idx_map[int(Nv)]
            for j, Fd in enumerate(drives_map):
                valor = medir_drive(r_relajada, pins, Fd)
                mapa[im, j] = valor
                valores_mapa[float(Fd)] = valor

        # Para los fillings extra solo calculamos los dos drives de matching.
        for j, Fd in enumerate(drives_match):
            if float(Fd) in valores_mapa:
                matching[i, j] = valores_mapa[float(Fd)]
            else:
                matching[i, j] = medir_drive(r_relajada, pins, Fd)

        print(f"{etiqueta:11s} Nv={Nv:3d}  f={fill_match[i]:5.3f}")

    return fill_map, mapa, fill_match, matching


# =============================================================================
# 8. BARRIDO / CARGA DE DATOS
# =============================================================================
def calcular_datos():
    inicio = time.perf_counter()

    fill_map, Pmap, fill_match, Pmatch = simular_paisaje(red_periodica(6), "periodico")
    _, Cmap, _, Cmatch = simular_paisaje(red_conforme(6), "conforme")

    Rmap = []
    Rmatch = []

    for seed in semillas_random:
        _, mapa, _, matching = simular_paisaje(red_aleatoria(seed), f"random {seed}")
        Rmap.append(mapa)
        Rmatch.append(matching)

    Rmap = np.asarray(Rmap)
    Rmatch = np.asarray(Rmatch)

    np.savez(
        ARCHIVO_DATOS,
        fill_map=fill_map,
        drives_map=drives_map,
        vel_map_P=Pmap,
        vel_map_C=Cmap,
        vel_map_R=Rmap,
        fill_match=fill_match,
        drives_match=drives_match,
        vel_match_P=Pmatch,
        vel_match_C=Cmatch,
        vel_match_R=Rmatch,
    )

    print(f"\nTiempo total: {time.perf_counter()-inicio:.1f} s")
    print(f"Datos guardados en {ARCHIVO_DATOS}")


def cargar_datos():
    return np.load(ARCHIVO_DATOS)


# =============================================================================
# 9. FIGURAS
# =============================================================================
def hacer_figuras(D):
    CRIMSON = "#b00035"
    DARK = "#333333"
    GOLD = "#a97800"

    fill_map = D["fill_map"]
    Fmap = D["drives_map"]
    Pmap = D["vel_map_P"]
    Cmap = D["vel_map_C"]
    Rmap_all = D["vel_map_R"]
    Rmap = Rmap_all.mean(axis=0)

    fill_match = D["fill_match"]
    Fmatch = D["drives_match"]
    Pmatch = D["vel_match_P"]
    Cmatch = D["vel_match_C"]
    Rmatch_all = D["vel_match_R"]

    # -------------------------------------------------------------------------
    # 9A. Paisajes: misma área y mismo número de pins
    # -------------------------------------------------------------------------
    for nombre, pins, titulo in [
        ("R4_paisaje_random.pdf", red_aleatoria(3), "Aleatorio"),
        ("R4_paisaje_periodico.pdf", red_periodica(6), "Periódico"),
        ("R4_paisaje_conforme.pdf", red_conforme(6), "Conforme"),
    ]:
        fig, a = plt.subplots(figsize=(3.1, 3.1))
        a.scatter(pins[:, 0], pins[:, 1], marker="+", s=55, linewidths=2, color=CRIMSON)
        a.set_xlim(0, L)
        a.set_ylim(0, L)
        a.set_aspect("equal")
        a.set_xticks([])
        a.set_yticks([])
        a.set_title(titulo, fontweight="bold", color=CRIMSON)
        fig.savefig(nombre, bbox_inches="tight")
        plt.close(fig)

    # -------------------------------------------------------------------------
    # 9B. Diagrama dinámico de los tres paisajes
    # -------------------------------------------------------------------------
    def movilidad_reducida(v):
        out = np.zeros_like(v)
        for j, Fd in enumerate(Fmap):
            if Fd > 0:
                out[:, j] = v[:, j] / (Fd / eta)
        return np.clip(out, 0, 1)

    fig, ax = plt.subplots(1, 3, figsize=(12.3, 3.65), sharex=True, sharey=True)

    for a, M, titulo in zip(
        ax,
        [movilidad_reducida(Rmap), movilidad_reducida(Pmap), movilidad_reducida(Cmap)],
        ["Aleatorio (media)", "Periódico", "Conforme"],
    ):
        im = a.pcolormesh(fill_map, Fmap, M.T, shading="nearest",
                          vmin=0, vmax=1, cmap="viridis")
        a.axvline(1.0, color="white", ls="--", lw=1.5)
        a.set_title(titulo, fontweight="bold")
        a.set_xlabel(r"$N_v/N_p$")

    ax[0].set_ylabel(r"$F_D$")
    cbar = fig.colorbar(im, ax=ax, pad=0.02)
    cbar.set_label(r"$\langle v_\parallel\rangle/(F_D/\eta)$")
    fig.suptitle("Diagrama dinámico: filling × drive", fontweight="bold")
    fig.savefig("R4_diagrama_dinamico_A1_FINAL.pdf", bbox_inches="tight")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # 9C. Matching dependiente del drive
    # -------------------------------------------------------------------------
    fig, ax = plt.subplots(1, 2, figsize=(10.7, 3.8), sharey=True)

    for j, a in enumerate(ax):
        R = Rmatch_all[:, :, j]
        Rm = R.mean(axis=0)
        Rs = R.std(axis=0)

        a.fill_between(fill_match, Rm-Rs, Rm+Rs, color="#999999", alpha=0.18)
        a.plot(fill_match, Rm, "o-", color=DARK, label="Aleatorio")
        a.plot(fill_match, Pmatch[:, j], "s-", color=CRIMSON, label="Periódico")
        a.plot(fill_match, Cmatch[:, j], "^-", color=GOLD, label="Conforme")
        a.axvline(1.0, color="#666666", ls="--", lw=1.4)
        a.set_title(rf"$F_D={Fmatch[j]:.2f}$", fontweight="bold")
        a.set_xlabel(r"Filling $N_v/N_p$")
        a.grid(alpha=0.18)

    ax[0].set_ylabel(r"$\langle v_\parallel\rangle$")
    ax[1].legend(frameon=False)
    fig.suptitle("Matching dependiente del drive", fontweight="bold")
    fig.savefig("R4_matching_drive_A1_FINAL.pdf", bbox_inches="tight")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # 9D. Versión compacta para el bloque del póster de Rubén (R vs P)
    # -------------------------------------------------------------------------
    fig = plt.figure(figsize=(11.2, 6.45))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 0.085, 1.05], hspace=0.30, wspace=0.18)

    for pos, M, titulo in [
        (gs[0, 0], movilidad_reducida(Rmap), "Aleatorio"),
        (gs[0, 1], movilidad_reducida(Pmap), "Periódico"),
    ]:
        a = fig.add_subplot(pos)
        im = a.pcolormesh(fill_map, Fmap, M.T, shading="nearest", vmin=0, vmax=1, cmap="viridis")
        a.axvline(1.0, color="white", ls="--", lw=1.5)
        a.set_title(titulo, fontweight="bold", color=CRIMSON)
        a.set_xlabel(r"$N_v/N_p$")
        a.set_ylabel(r"$F_D$")

    cax = fig.add_subplot(gs[1, :])
    cbar = fig.colorbar(im, cax=cax, orientation="horizontal")
    cbar.set_label(
        r"Movilidad reducida  $\langle v_\parallel\rangle/(F_D/\eta)$"
        r"  ·  0: pinneado  $\rightarrow$  1: respuesta libre"
    )

    for j, pos in enumerate([gs[2, 0], gs[2, 1]]):
        a = fig.add_subplot(pos)
        R = Rmatch_all[:, :, j]
        Rm = R.mean(axis=0)
        Rs = R.std(axis=0)

        a.fill_between(fill_match, Rm-Rs, Rm+Rs, color="#999999", alpha=0.18)
        a.plot(fill_match, Rm, "o-", color=DARK, label="Aleatorio")
        a.plot(fill_match, Pmatch[:, j], "s-", color=CRIMSON, label="Periódico")
        a.axvline(1.0, color="#666666", ls="--", lw=1.4)
        a.set_title(rf"$F_D={Fmatch[j]:.2f}$", fontweight="bold")
        a.set_xlabel(r"$N_v/N_p$")
        a.set_ylabel(r"$\langle v_\parallel\rangle$")
        a.grid(alpha=0.18)
        if j == 1:
            a.legend(frameon=False)

    fig.savefig("R4_RESULTADOS_POSTER_A1_EMBED.pdf", bbox_inches="tight")
    plt.close(fig)

    print("Figuras guardadas.")


# =============================================================================
# 10. MAIN
# =============================================================================
if __name__ == "__main__":
    if RECALCULAR or not ARCHIVO_DATOS.exists():
        calcular_datos()

    hacer_figuras(cargar_datos())
