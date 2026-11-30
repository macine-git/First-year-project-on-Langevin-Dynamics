"""Part 1 - Convergence in law towards N(0, 1) for the harmonic potential U(x) = x^2/2.

Produces, in figures/:
  trajectories.png            one path of each scheme
  stationary_histograms.png   law of X_T over n_traj particles vs N(0, 1)
  tv_vs_time.png              TV distance to N(0, 1) as a function of T
  tv_vs_particles_loglog.png  TV plateau vs number of particles + log-log fit

Usage:  python experiments/gaussian_1d.py [--quick]
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from langevin import SCHEMES, grad_harmonic, trajectory, tv_to_normal  # noqa: E402

FIG = ROOT / "figures"
COLORS = {"Suramorti": "tab:blue", "Cinétique": "tab:red", "BAOAB": "tab:green"}


def plot_trajectories(T, dt, kT, gamma, seed):
    fig, axes = plt.subplots(1, 3, figsize=(15, 3.6), sharey=True)
    for k, (ax, (name, scheme)) in enumerate(zip(axes, SCHEMES.items())):
        t, x = trajectory(scheme, grad_harmonic, T, dt, kT=kT, gamma=gamma,
                          rng=np.random.default_rng(seed + k))
        ax.plot(t, x, lw=0.8, color=COLORS[name])
        ax.set(title=name, xlabel="temps")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("$X_t$")
    fig.tight_layout()
    fig.savefig(FIG / "trajectories.png", dpi=150)
    plt.close(fig)


def plot_histograms(T, n_traj, dt, kT, gamma, seed):
    xs = np.linspace(-4, 4, 300)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4), sharey=True)
    for k, (ax, (name, scheme)) in enumerate(zip(axes, SCHEMES.items())):
        snap = scheme(grad_harmonic, [T], n_traj, dt, kT=kT, gamma=gamma,
                      rng=np.random.default_rng(seed + k))[T]
        ax.hist(snap, bins=60, density=True, alpha=0.5, color=COLORS[name],
                label=f"$X_T$, T={T}")
        ax.plot(xs, stats.norm.pdf(xs, scale=np.sqrt(kT)), "k--", lw=1.5,
                label=r"$\mathcal{N}(0,1)$")
        ax.set(title=name, xlabel="x")
        ax.legend()
    fig.suptitle(f"Loi de $X_T$ sur {n_traj:,} trajectoires".replace(",", " "))
    fig.tight_layout()
    fig.savefig(FIG / "stationary_histograms.png", dpi=150)
    plt.close(fig)


def plot_tv_vs_time(T, n_traj, dt, kT, gamma, seed):
    times = list(np.arange(1, T + 1, 1.0))
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for k, (name, scheme) in enumerate(SCHEMES.items()):
        snaps = scheme(grad_harmonic, times, n_traj, dt, kT=kT, gamma=gamma,
                       rng=np.random.default_rng(seed + k))
        ax.plot(times, [tv_to_normal(snaps[t]) for t in times], lw=1.5,
                color=COLORS[name], label=name)
    ax.set(xlabel="temps T", ylabel=r"TV$(\mathcal{L}(X_T), \mathcal{N}(0,1))$",
           title=f"Convergence en loi ({n_traj:,} trajectoires, dt={dt})".replace(",", " "))
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(FIG / "tv_vs_time.png", dpi=150)
    plt.close(fig)


def tv_plateau(scheme, n_traj, dt, kT, gamma, rng, t_burn=20.0, t_end=40.0):
    """Mean TV distance once the dynamics is stationary (t in [t_burn, t_end])."""
    times = list(np.arange(t_burn, t_end + 1e-9, 2.0))
    snaps = scheme(grad_harmonic, times, n_traj, dt, kT=kT, gamma=gamma, rng=rng)
    return np.mean([tv_to_normal(snaps[t]) for t in times])


def plot_plateau_vs_particles(n_list, dt, kT, gamma, seed):
    fig, ax = plt.subplots(figsize=(7, 5))
    print(f"{'schéma':<11} {'pente':>7} {'R2':>7}")
    for k, (name, scheme) in enumerate(SCHEMES.items()):
        rng = np.random.default_rng(seed + 10 * k)
        plateaus = np.array([tv_plateau(scheme, n, dt, kT, gamma, rng) for n in n_list])
        fit = stats.linregress(np.log10(n_list), np.log10(plateaus))
        print(f"{name:<11} {fit.slope:7.3f} {fit.rvalue**2:7.4f}")
        ax.scatter(n_list, plateaus, color=COLORS[name], s=30, zorder=3)
        ax.plot(n_list, 10**fit.intercept * np.asarray(n_list, float)**fit.slope,
                color=COLORS[name], lw=1.2,
                label=f"{name} : pente {fit.slope:.3f}, $R^2$={fit.rvalue**2:.3f}")
    ax.set(xscale="log", yscale="log", xlabel="nombre de particules N",
           ylabel="palier de la distance TV", title=r"Plancher Monte Carlo de l'estimateur TV ($\propto N^{-1/2}$)")
    ax.grid(which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(FIG / "tv_vs_particles_loglog.png", dpi=150)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--quick", action="store_true", help="smaller run for a fast check")
    p.add_argument("--seed", type=int, default=10)
    a = p.parse_args()

    dt, kT, gamma = 0.01, 1.0, 1.0
    n_traj = 2_000 if a.quick else 10_000
    n_list = [100, 300, 1000, 3000] if a.quick else [100, 300, 1000, 3000, 10_000, 30_000, 100_000]
    FIG.mkdir(exist_ok=True)

    plot_trajectories(100, dt, kT, gamma, a.seed)
    plot_histograms(100, n_traj, dt, kT, gamma, a.seed)
    plot_tv_vs_time(30 if a.quick else 100, n_traj, dt, kT, gamma, a.seed)
    plot_plateau_vs_particles(n_list, dt, kT, gamma, a.seed)
    print(f"Figures écrites dans {FIG}")


if __name__ == "__main__":
    main()
