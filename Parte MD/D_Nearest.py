from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize


L = 10.0
N_SIDE = 6
N_PINS = N_SIDE**2
SEED = 3
ALPHA = 0.30
CRIMSON = "#b00035"
OUTPUT = Path(__file__).resolve().parent


def red_periodica(n=N_SIDE):
    """Red triangular de n*n centros."""
    a = L / n
    x, y = np.meshgrid(np.arange(n) * a + a / 2,
                       np.arange(n) * a + a / 2)
    y[:, 1::2] += a / 2
    return np.c_[x.ravel(), y.ravel() % L]


def red_aleatoria(n=N_PINS, seed=SEED):
    """Realización aleatoria reproducible."""
    return np.random.default_rng(seed).uniform(0.0, L, size=(n, 2))


def red_conforme(n=N_SIDE, alpha=ALPHA):
    """Red triangular transformada mediante w=exp(alpha*z)/alpha."""
    a = 1.0
    xs = (np.arange(n) - n / 2) * a
    ys = np.arange(n) * a * np.sqrt(3) / 2
    x, y = np.meshgrid(xs, ys)
    x[1::2] += a / 2

    z = x + 1j * y
    w = np.exp(alpha * z) / alpha
    points = np.c_[w.real.ravel(), w.imag.ravel()]
    points -= points.min(axis=0)
    points /= points.max(axis=0)
    return points * L


def distancia_vecino_mas_proximo(points):
    desplazamiento = points[:, None, :] - points[None, :, :]
    distancia = np.linalg.norm(desplazamiento, axis=2)
    np.fill_diagonal(distancia, np.inf)
    return distancia.min(axis=1)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)

    paisajes = [
        ("Aleatorio", red_aleatoria()),
        ("Periódico", red_periodica()),
        ("Conforme", red_conforme()),
    ]
    distancias = [
        distancia_vecino_mas_proximo(points) for _, points in paisajes
    ]

    todas = np.concatenate(distancias)
    escala = Normalize(
        vmin=np.quantile(todas, 0.02),
        vmax=np.quantile(todas, 0.98),
    )

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.linewidth": 0.9,
    })

    figure, axes = plt.subplots(
        1, 3, figsize=(9.4, 3.15), sharex=True, sharey=True
    )

    scatter = None
    for axis, (titulo, points), nearest in zip(axes, paisajes, distancias):
        scatter = axis.scatter(
            points[:, 0],
            points[:, 1],
            c=nearest,
            cmap="viridis",
            norm=escala,
            s=18,
            edgecolors="none",
        )
        axis.set(xlim=(0, L), ylim=(0, L), xticks=[], yticks=[])
        axis.set_aspect("equal")
        axis.set_title(titulo, color=CRIMSON, fontweight="bold", pad=3)

    colorbar = figure.colorbar(
        scatter,
        ax=axes,
        orientation="horizontal",
        fraction=0.065,
        pad=0.08,
        aspect=45,
    )
    colorbar.set_label(
        r"Escala geométrica local $d_{\mathrm{nearest}}$"
    )

    figure.savefig(
        OUTPUT / "R4_paisajes_dnearest.pdf", bbox_inches="tight"
    )
    figure.savefig(
        OUTPUT / "R4_paisajes_dnearest.png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.show()
    plt.close(figure)

    print(f"Figura guardada en: {OUTPUT}")


main()
