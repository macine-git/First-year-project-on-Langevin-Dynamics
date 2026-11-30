"""Potentials U and their gradients."""


def harmonic(x):
    """U(x) = x^2 / 2, Gibbs measure N(0, kT)."""
    return 0.5 * x**2


def grad_harmonic(x):
    return x
