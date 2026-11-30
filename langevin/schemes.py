"""Langevin integrators, vectorized over independent trajectories.

Each sampler advances ``n_traj`` independent particles and records the positions
at the requested times (memory-efficient: only one vector of size ``n_traj`` is
kept in memory, plus the snapshots).

Schemes
-------
overdamped : X_{n+1} = X_n - grad_U(X_n) dt + sqrt(2 kT dt) xi_n
kinetic    : X_{n+1} = X_n + V_n dt
             V_{n+1} = V_n - (grad_U(X_n) + gamma V_n) dt + sqrt(2 gamma kT dt) xi_n
baoab      : B (half kick) - A (half drift) - O (exact Ornstein-Uhlenbeck) - A - B
             (Leimkuhler & Matthews, 2013)
"""

import numpy as np


def _target_steps(times, dt):
    """Map step index -> requested time."""
    return {int(round(t / dt)): t for t in times}


def _init(n_traj, rng, x0, v0):
    x = rng.uniform(-3, 3, n_traj) if x0 is None else np.full(n_traj, float(x0))
    v = rng.uniform(-3, 3, n_traj) if v0 is None else np.full(n_traj, float(v0))
    return x, v


def overdamped(grad_U, times, n_traj, dt, kT=1.0, rng=None, x0=None, **_):
    """Overdamped Langevin, Euler-Maruyama discretization."""
    rng = np.random.default_rng() if rng is None else rng
    targets = _target_steps(times, dt)
    sigma = np.sqrt(2 * kT * dt)
    x, _ = _init(n_traj, rng, x0, 0.0)
    snaps = {}
    for step in range(max(targets) + 1):
        if step in targets:
            snaps[targets[step]] = x.copy()
        x = x - grad_U(x) * dt + sigma * rng.standard_normal(n_traj)
    return snaps


def kinetic(grad_U, times, n_traj, dt, kT=1.0, gamma=1.0, rng=None, x0=None, v0=None):
    """Kinetic (underdamped) Langevin, explicit Euler-Maruyama discretization."""
    rng = np.random.default_rng() if rng is None else rng
    targets = _target_steps(times, dt)
    sigma = np.sqrt(2 * gamma * kT * dt)
    x, v = _init(n_traj, rng, x0, v0)
    snaps = {}
    for step in range(max(targets) + 1):
        if step in targets:
            snaps[targets[step]] = x.copy()
        x_new = x + v * dt
        v = v - (grad_U(x) + gamma * v) * dt + sigma * rng.standard_normal(n_traj)
        x = x_new
    return snaps


def baoab(grad_U, times, n_traj, dt, kT=1.0, gamma=1.0, rng=None, x0=None, v0=None):
    """Kinetic Langevin, BAOAB splitting (exact O step)."""
    rng = np.random.default_rng() if rng is None else rng
    targets = _target_steps(times, dt)
    c = np.exp(-gamma * dt)
    sigma_ou = np.sqrt(kT * (1 - c**2))
    x, v = _init(n_traj, rng, x0, v0)
    snaps = {}
    for step in range(max(targets) + 1):
        if step in targets:
            snaps[targets[step]] = x.copy()
        v = v - 0.5 * dt * grad_U(x)                            # B
        x = x + 0.5 * dt * v                                    # A
        v = c * v + sigma_ou * rng.standard_normal(n_traj)      # O
        x = x + 0.5 * dt * v                                    # A
        v = v - 0.5 * dt * grad_U(x)                            # B
    return snaps


def trajectory(scheme, grad_U, T, dt, **kwargs):
    """Full path of a single particle (for plotting). Returns (t, x)."""
    times = np.arange(int(round(T / dt)) + 1) * dt
    snaps = scheme(grad_U, times, n_traj=1, dt=dt, **kwargs)
    return times, np.array([snaps[t][0] for t in times])


SCHEMES = {"Suramorti": overdamped, "Cinétique": kinetic, "BAOAB": baoab}
