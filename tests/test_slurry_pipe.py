import pytest

from slurry_pipe.hydraulics import (
    colebrook_fd,
    hardy_cross_two_loop,
    match_pump_duty,
    slurry_pressure_drop,
)


def test_laminar_colebrook_exact():
    assert colebrook_fd(1000.0) == pytest.approx(0.064, rel=1e-9)


def test_power_law_slurry_reduces_to_newtonian():
    res = slurry_pressure_drop(50.0, 0.05, 0.001, 1000.0, 0.01, 1.0)
    assert res["Re_MR"] == pytest.approx(1000.0 * res["velocity_m_s"] * 0.05 / 0.01, rel=1e-6)


def test_hardy_cross_loop_closure():
    net = hardy_cross_two_loop(
        {"p1": 1200.0, "p2": 1800.0, "p3": 900.0, "p4": 1500.0, "p5": 2100.0},
        {"p1": 0.06, "p2": 0.04, "p3": 0.01, "p4": 0.05, "p5": 0.05},
    )
    assert abs(net["loop1_residual_m"]) < 1e-6
    assert abs(net["loop2_residual_m"]) < 1e-6


def test_pump_duty():
    d = match_pump_duty(48.0, 18000.0, 12.0, 24000.0, 0.06)
    assert d["Q_duty_m3_s"] == pytest.approx((36.0 / 42000.0) ** 0.5, rel=1e-6)
