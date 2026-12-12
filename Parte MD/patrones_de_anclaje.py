# -*- coding: utf-8 -*-
"""Paisajes de pinning: aleatorio, periódico y conforme.

La comparación solo tiene sentido si usamos el mismo número de centros y la
misma área. Lo demás ya lo decide la dinámica: no damos por hecho que un
paisaje sea 'mejor' antes de simularlo.

La red conforme parte de una red triangular y aplica

    w = exp(alpha*z) / alpha

con lo que aparece un gradiente de densidad manteniendo orden local.
"""

import numpy as np
import matplotlib.pyplot as plt

L, N_OBJ = 10.0, 144


def red_periodica(n=12):
    """Red triangular periódica dentro de la caja L x L."""
    a = L / n
    x, y = np.meshgrid(np.arange(n) * a + a / 2, np.arange(n) * a + a / 2)
    y[:, 1::2] += a / 2
    return np.c_[x.ravel(), y.ravel() % L]


def red_aleatoria(n=N_OBJ):
    """Realización aleatoria reproducible. Así figura y estadísticas casan."""
    rng = np.random.default_rng(3)
    return rng.uniform(0, L, size=(n, 2))


def red_conforme(n=12, alpha=0.30):
    """Red triangular transformada por w = exp(alpha*z)/alpha."""
    a = 1.0
    xs = (np.arange(n) - n / 2) * a
    ys = np.arange(n) * a * np.sqrt(3) / 2
    X, Y = np.meshgrid(xs, ys)
    X[1::2] += a / 2

    z = X + 1j * Y
    w = np.exp(alpha * z) / alpha

    p = np.c_[w.real.ravel(), w.imag.ravel()]
    p -= p.min(0)
    p /= p.max(0)
    return p * L


# IMPORTANTE: al importar este archivo desde las simulaciones solo necesitamos
# las tres funciones. Antes también se abrían gráficas y se imprimían datos cada
# vez que hacíamos un import, que era bastante pesado y no pintaba nada ahí.
if __name__ == "__main__":
    paisajes = [
        (red_aleatoria(), "Aleatoria"),
        (red_periodica(), "Periódica (triangular)"),
        (red_conforme(), "Conforme"),
    ]

    fig, ax = plt.subplots(1, 3, figsize=(13, 4.5))

    for a, (p, tit) in zip(ax, paisajes):
        a.plot(p[:, 0], p[:, 1], "o", ms=5, color="#1f6fb4")
        a.set_xlim(0, L)
        a.set_ylim(0, L)
        a.set_aspect("equal")
        a.set_title(f"{tit}\n{len(p)} anclajes")
        a.set_xticks([])
        a.set_yticks([])

    fig.suptitle("Tres paisajes con el MISMO número de sitios en la MISMA área")
    fig.tight_layout()
    fig.savefig("patrones_de_anclaje.png", dpi=170)
    print("Guardado: patrones_de_anclaje.png\n")

    print("Estadística del vecino más próximo:")
    print("  familia        N     media    desv.tip.   min      max")

    for p, tit in paisajes:
        d = np.sqrt(((p[:, None, :] - p[None, :, :]) ** 2).sum(-1))
        np.fill_diagonal(d, np.inf)
        nn = d.min(1)
        print(
            f"  {tit:12s} {len(p):4d}   {nn.mean():6.3f}   {nn.std():7.3f}  "
            f"{nn.min():6.3f}  {nn.max():6.3f}"
        )
