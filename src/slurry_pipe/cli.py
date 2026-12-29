"""CLI generating slurry rheology curve, pump duty point, and Hardy Cross residuals."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from slurry_pipe.hydraulics import hardy_cross_two_loop, match_pump_duty, slurry_pressure_drop


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", default="results")
    args = parser.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    qs = np.linspace(0.002, 0.04, 40)
    dp_n07 = [slurry_pressure_drop(100.0, 0.1, float(q), 1180.0, 0.45, 0.72)["delta_P_Pa"] / 1000 for q in qs]
    dp_n10 = [slurry_pressure_drop(100.0, 0.1, float(q), 1000.0, 0.001, 1.0)["delta_P_Pa"] / 1000 for q in qs]
    duty = match_pump_duty(h_pump_a=48.0, h_pump_b=18000.0, h_static=12.0, k_sys=24000.0, q_max=0.06)
    net = hardy_cross_two_loop(
        r_pipes={"p1": 1200.0, "p2": 1800.0, "p3": 900.0, "p4": 1500.0, "p5": 2100.0},
        q_init={"p1": 0.06, "p2": 0.04, "p3": 0.01, "p4": 0.05, "p5": 0.05},
    )

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=180)
    axes[0].plot(qs * 1000, dp_n07, color="#dc2626", lw=2, label="Slurry (n=0.72, K=0.45 Pa·sⁿ)")
    axes[0].plot(qs * 1000, dp_n10, color="#2563eb", lw=2, label="Water (n=1.0, μ=1 mPa·s)")
    axes[0].set(xlabel="Flow Q (L/s)", ylabel="ΔP per 100 m (kPa)", title="Non-Newtonian vs Newtonian ΔP")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.25)

    qg = np.linspace(0, 0.05, 80)
    axes[1].plot(qg * 1000, 48 - 18000 * qg**2, lw=2, label="Pump Curve")
    axes[1].plot(qg * 1000, 12 + 24000 * qg**2, lw=2, label="System Curve")
    axes[1].scatter([duty["Q_duty_m3_s"] * 1000], [duty["H_duty_m"]], color="#dc2626", zorder=5, s=45, label=f"Duty: {duty['Q_duty_m3_s']*1000:.2f} L/s")
    axes[1].set(xlabel="Flow Q (L/s)", ylabel="Head H (m)", title="Pump-System Operating Point")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_dir / "overview.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    summary = {"project_id": "H-02", "data_origin": "deterministic_physics", "duty_point": duty, "hardy_cross": net}
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (out_dir / "VERIFICATION_REPORT.md").write_text(
        f"# H-02 Verification Report\n\n"
        f"- **Pump duty point:** Q = {duty['Q_duty_m3_s']*1000:.3f} L/s, H = {duty['H_duty_m']:.2f} m\n"
        f"- **Hardy Cross converged in:** {net['iterations']} iterations\n"
        f"- **Loop head residuals:** L1 = {net['loop1_residual_m']:.2e} m, L2 = {net['loop2_residual_m']:.2e} m\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
