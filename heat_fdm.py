"""Explicit FTCS solver for the 1D heat equation u_t = alpha * u_xx.

Same scheme as section 5.3 of 05_Partial_Differential_Equations.ipynb,
written as a reusable function so it can be tested against the exact
solution from section 5.1.
"""
import numpy as np


def solve_heat_ftcs(u0, alpha, length, t_end, safety=0.9):
    """Solve u_t = alpha * u_xx on [0, length] with u = 0 at both ends.

    Parameters
    ----------
    u0 : array_like
        Initial temperature at nx equally spaced nodes, including both ends.
    alpha : float
        Thermal diffusivity.
    length : float
        Length of the rod.
    t_end : float
        Time at which the solution is returned.
    safety : float
        Fraction of the stability limit dt_max = dx^2 / (2 alpha), in (0, 1].

    Returns
    -------
    x : ndarray
        Grid points.
    u : ndarray
        Temperature at t_end.
    """
    if not 0.0 < safety <= 1.0:
        raise ValueError("safety must be in (0, 1]; larger steps make FTCS unstable")

    u = np.array(u0, dtype=float)
    nx = u.size
    dx = length / (nx - 1)
    x = np.linspace(0.0, length, nx)

    dt_max = dx**2 / (2.0 * alpha)
    n_steps = int(np.ceil(t_end / (safety * dt_max)))
    dt = t_end / n_steps          # land exactly on t_end, still below the limit
    fourier = alpha * dt / dx**2  # grid Fourier number, <= 0.5

    u[0] = 0.0
    u[-1] = 0.0
    for _ in range(n_steps):
        u[1:-1] = u[1:-1] + fourier * (u[2:] - 2.0 * u[1:-1] + u[:-2])
    return x, u
