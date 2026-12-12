from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import LogLocator, MaxNLocator, NullLocator, StrMethodFormatter


ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
FIGURES_DIR = ROOT / "figures"

METHODS = (
    ("bisection.txt", "Бисекция", "o"),
    ("fixed_point_iteration.txt", "МПИ", "s"),
    ("newton.txt", "Метод Ньютона", "^"),
    ("secant.txt", "Метод секущих", "D"),
    ("chord.txt", "Метод хорд", "v"),
)
JACOBIAN_METHODS = (
    ("newton_analytical_jacobian.txt", "Аналитический якобиан", "o"),
    ("newton_numerical_jacobian.txt", "Численный якобиан", "x"),
)


def draw(series, filename, *, x_max=None, log_x=False,
         title="Сходимость методов поиска корней"):
    fig, ax = plt.subplots(figsize=(10, 5))

    for label, marker, iterations, delta in series:
        ax.semilogy(iterations, delta, marker=marker, linestyle="-",
                    markersize=5, markerfacecolor="none", label=label)

    n_min = min(iterations.min() for _, _, iterations, _ in series)
    if log_x and n_min > 0:
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(LogLocator(subs=(1, 2, 4, 6, 8)))
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:.0f}"))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlabel("Суммарное количество итераций n (логарифмическая шкала)")
    else:
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_xlabel("Суммарное количество итераций n")

    ax.set_ylabel(r"Заданный допуск $\delta_n$")
    ax.yaxis.set_major_locator(LogLocator(numticks=15))
    ax.set_title(title)
    ax.set_xlim(left=n_min - 0.5, right=x_max)
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend()

    fig.tight_layout()
    fig.savefig(FIGURES_DIR / filename, dpi=150)
    plt.close(fig)


def load_series(methods):
    series = []
    for filename, label, marker in methods:
        path = DATA_DIR / filename
        if not path.is_file():
            raise SystemExit(f"Нет файла {path}. Сначала запустите приложение лабораторной №4.")

        delta, iterations = np.loadtxt(path, ndmin=2, unpack=True)
        converged = iterations >= 0
        if converged.any():
            series.append((label, marker, iterations[converged].astype(int), delta[converged]))
    return series


def main():
    series = load_series(METHODS)
    FIGURES_DIR.mkdir(exist_ok=True)
    draw(series, "convergence.png", log_x=True)
    zoom_max = max(iterations.max() for _, _, iterations, _ in series[1:])
    draw(series, "convergence_zoom.png", x_max=zoom_max + 0.5)

    if all((DATA_DIR / filename).is_file() for filename, _, _ in JACOBIAN_METHODS):
        jacobian_series = load_series(JACOBIAN_METHODS)
        if jacobian_series:
            draw(jacobian_series, "jacobian_convergence.png",
                 title="Сходимость Ньютона при разных способах вычисления якобиана")


if __name__ == "__main__":
    main()
