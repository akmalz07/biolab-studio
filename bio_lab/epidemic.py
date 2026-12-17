"""Compartmental SEIR/SIR Epidemic ODE Simulator using 4th-order Runge-Kutta (RK4)."""

from __future__ import annotations

from typing import Dict, List
import numpy as np


def herd_immunity_threshold(r0: float) -> float:
    """Return theoretical herd immunity fraction p_c = max(0, 1 - 1/R0)."""
    if r0 <= 1.0:
        return 0.0
    return 1.0 - (1.0 / r0)


def effective_r(
    r0: float,
    vaccinated_fraction: float = 0.0,
    distancing_reduction: float = 0.0,
) -> float:
    """Initial effective reproduction number R_e given vaccination & contact reduction."""
    s0 = max(0.0, 1.0 - vaccinated_fraction)
    return r0 * (1.0 - distancing_reduction) * s0


def simulate_seir(
    r0: float = 2.8,
    incubation_days: float = 4.0,
    infectious_days: float = 7.0,
    vaccinated_fraction: float = 0.0,
    distancing_reduction: float = 0.0,
    initial_infected: float = 0.002,
    days: int = 160,
    dt: float = 0.25,
) -> Dict[str, object]:
    """Integrate the normalized SEIR system with 4th-order Runge-Kutta.

    State variables (fractions summing to 1.0):
        S: Susceptible
        E: Exposed (infected, not yet infectious)
        I: Infectious
        R: Recovered + Vaccinated (immune)
    """
    sigma = 1.0 / max(0.25, incubation_days)
    gamma = 1.0 / max(0.5, infectious_days)
    beta = r0 * gamma * max(0.0, 1.0 - distancing_reduction)

    r_init = min(0.99, max(0.0, vaccinated_fraction))
    i_init = min(1.0 - r_init, max(1e-5, initial_infected))
    e_init = 0.0
    s_init = max(0.0, 1.0 - r_init - i_init - e_init)

    def deriv(y: np.ndarray) -> np.ndarray:
        s, e, inf, _ = y
        ds = -beta * s * inf
        de = beta * s * inf - sigma * e
        di = sigma * e - gamma * inf
        dr = gamma * inf
        return np.array([ds, de, di, dr], dtype=np.float64)

    n_steps = int(days / dt)
    state = np.array([s_init, e_init, i_init, r_init], dtype=np.float64)

    t_list: List[float] = []
    s_list: List[float] = []
    e_list: List[float] = []
    i_list: List[float] = []
    r_list: List[float] = []

    peak_i = float(i_init)
    peak_day = 0.0

    for step in range(n_steps + 1):
        t = step * dt
        if step % int(round(1.0 / dt)) == 0:
            t_list.append(round(t, 2))
            s_list.append(float(state[0]))
            e_list.append(float(state[1]))
            i_list.append(float(state[2]))
            r_list.append(float(state[3]))

        if state[2] > peak_i:
            peak_i = float(state[2])
            peak_day = t

        if step < n_steps:
            k1 = deriv(state)
            k2 = deriv(state + 0.5 * dt * k1)
            k3 = deriv(state + 0.5 * dt * k2)
            k4 = deriv(state + dt * k3)
            state = state + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            state = np.clip(state, 0.0, 1.0)
            state /= np.sum(state)

    attack_rate = max(0.0, s_init - float(state[0]))
    return {
        "days": t_list,
        "S": s_list,
        "E": e_list,
        "I": i_list,
        "R": r_list,
        "r0": r0,
        "r_effective": round(effective_r(r0, vaccinated_fraction, distancing_reduction), 3),
        "herd_immunity": round(herd_immunity_threshold(r0), 4),
        "peak_infected": round(peak_i, 5),
        "peak_day": round(peak_day, 1),
        "attack_rate": round(attack_rate, 5),
        "final_sum": round(float(np.sum(state)), 8),
    }
