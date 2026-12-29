"""Colebrook-White, Metzner-Reed non-Newtonian flow, pump matching, and Hardy Cross."""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

G = 9.80665


def colebrook_fd(re: float, rel_roughness: float = 0.0) -> float:
    """Darcy friction factor (laminar exact, turbulent Colebrook-White)."""
    if re <= 0:
        raise ValueError("Re must be positive.")
    if re < 2300.0:
        return 64.0 / re
    return float(
        brentq(
            lambda f: 1.0 / np.sqrt(f) + 2.0 * np.log10(rel_roughness / 3.7 + 2.51 / (re * np.sqrt(f))),
            1e-5,
            0.2,
        )
    )


def metzner_reed_re(rho: float, velocity: float, diameter: float, k_prime: float, n_prime: float) -> float:
    return float((diameter**n_prime) * (velocity ** (2.0 - n_prime)) * rho / (k_prime * (8.0 ** (n_prime - 1.0))))


def slurry_pressure_drop(
    length: float, diameter: float, flow_m3s: float, rho: float, k_cons: float, n_idx: float
) -> dict[str, float]:
    """Compute pressure drop for Power-Law slurry (K in Pa*s^n, n flow-behavior index)."""
    area = 0.25 * np.pi * diameter**2
    v = flow_m3s / area
    k_prime = k_cons * ((3.0 * n_idx + 1.0) / (4.0 * n_idx)) ** n_idx
    re_mr = metzner_reed_re(rho, v, diameter, k_prime, n_idx)
    if re_mr < 2100.0:
        fd = 64.0 / re_mr
    else:
        # Dodge-Metzner approximation for turbulent power-law flow
        inv_sqrt_f = brentq(
            lambda s: s - (4.0 / (n_idx**0.75)) * np.log10(re_mr * (s ** (2.0 - n_idx))) + 0.4 / (n_idx**1.2),
            1.0,
            30.0,
        )
        fd = 4.0 / (inv_sqrt_f**2)
    dp = fd * (length / diameter) * 0.5 * rho * v**2
    return {"velocity_m_s": float(v), "Re_MR": float(re_mr), "f_D": float(fd), "delta_P_Pa": float(dp)}


def match_pump_duty(
    h_pump_a: float, h_pump_b: float, h_static: float, k_sys: float, q_max: float = 0.2
) -> dict[str, float]:
    """Solve H_pump(Q) = a - b*Q^2 intersecting H_sys(Q) = h_static + k_sys*Q^2."""
    q_duty = float(brentq(lambda q: (h_pump_a - h_pump_b * q**2) - (h_static + k_sys * q**2), 0.0, q_max))
    return {"Q_duty_m3_s": q_duty, "H_duty_m": float(h_static + k_sys * q_duty**2)}


def hardy_cross_two_loop(r_pipes: dict[str, float], q_init: dict[str, float], max_iter: int = 100) -> dict[str, object]:
    """Solve a 2-loop network (shared pipe 'p3') where h_f = r * Q * |Q|."""
    # Loop 1: p1 (+), p3 (+), p2 (-); Loop 2: p4 (+), p5 (-), p3 (-)
    q = dict(q_init)
    for it in range(1, max_iter + 1):
        loops = [
            [("p1", 1), ("p3", 1), ("p2", -1)],
            [("p4", 1), ("p5", -1), ("p3", -1)],
        ]
        max_dq = 0.0
        for lp in loops:
            num = sum(s * r_pipes[p] * q[p] * abs(q[p]) for p, s in lp)
            den = sum(2.0 * r_pipes[p] * abs(q[p]) for p, _ in lp)
            dq = -num / max(den, 1e-12)
            for p, s in lp:
                q[p] += s * dq
            max_dq = max(max_dq, abs(dq))
        if max_dq < 1e-8:
            break
    head_l1 = r_pipes["p1"] * q["p1"] * abs(q["p1"]) + r_pipes["p3"] * q["p3"] * abs(q["p3"]) - r_pipes["p2"] * q["p2"] * abs(q["p2"])
    head_l2 = r_pipes["p4"] * q["p4"] * abs(q["p4"]) - r_pipes["p5"] * q["p5"] * abs(q["p5"]) - r_pipes["p3"] * q["p3"] * abs(q["p3"])
    return {"flows_m3_s": {k: float(v) for k, v in q.items()}, "loop1_residual_m": float(head_l1), "loop2_residual_m": float(head_l2), "iterations": it}
