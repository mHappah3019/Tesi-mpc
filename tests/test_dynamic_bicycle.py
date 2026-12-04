"""Independent acceptance oracles for the phase 1 vehicle plant."""

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from src.models.dynamic_bicycle import VehicleParameters, rhs
from src.simulation.integrator import euler_step


@pytest.fixture
def params():
    return VehicleParameters()


def scalar_rhs(state, control, p):
    """Literal scalar transcription, kept independent of the production RHS."""
    X, Y, phi, vx, vy, omega = map(float, state)
    d, delta = map(float, control)
    alpha_f = delta - np.arctan((vy + p.lf * omega) / vx)
    alpha_r = -np.arctan((vy - p.lr * omega) / vx)
    fy_f = p.Cf * alpha_f
    fy_r = p.Cr * alpha_r
    fx = d * p.Cm1 - d * p.Cm2 * vx - p.Cr0 * np.sign(vx) - p.Cr2 * vx * abs(vx)
    return np.array(
        [
            vx * np.cos(phi) - vy * np.sin(phi),
            vx * np.sin(phi) + vy * np.cos(phi),
            omega,
            (fx - fy_f * np.sin(delta)) / p.m + vy * omega,
            (fy_r + fy_f * np.cos(delta)) / p.m - vx * omega,
            (p.lf * fy_f * np.cos(delta) - p.lr * fy_r) / p.Izz,
        ]
    )


def test_t01_straight_line_rhs_and_euler_fixture(params):
    state = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
    control = np.array([0.5, 0.0])
    expected_rhs = np.array([1.0, 0.0, 0.0, 0.0641 / 0.041, 0.0, 0.0])

    np.testing.assert_allclose(rhs(state, control, params), expected_rhs, atol=1e-12, rtol=1e-12)
    np.testing.assert_allclose(
        euler_step(state, control, params, 0.001),
        state + 0.001 * expected_rhs,
        atol=1e-12,
        rtol=1e-12,
    )


def test_lateral_terms_match_independent_scalar_oracle(params):
    state = np.array([0.3, -0.2, 0.4, 1.2, 0.08, -0.3])
    control = np.array([0.4, 0.12])
    np.testing.assert_allclose(rhs(state, control, params), scalar_rhs(state, control, params), atol=1e-12, rtol=1e-12)


def test_rhs_does_not_silently_clip_actuator_inputs(params):
    state = np.array([0.3, -0.2, 0.4, 1.2, 0.08, -0.3])
    control = np.array([1.2, 0.4])
    np.testing.assert_allclose(rhs(state, control, params), scalar_rhs(state, control, params), atol=1e-12, rtol=1e-12)


def test_equilibrium_duty_holds_longitudinal_speed(params):
    vx = 1.0
    duty = (params.Cr0 + params.Cr2 * vx**2) / (params.Cm1 - params.Cm2 * vx)
    assert 0.0 <= duty <= 1.0

    state = np.array([0.0, 0.0, 0.0, vx, 0.0, 0.0])
    result = rhs(state, np.array([duty, 0.0]), params)
    np.testing.assert_allclose(result, [vx, 0.0, 0.0, 0.0, 0.0, 0.0], atol=1e-12, rtol=1e-12)


def test_global_rotation_changes_only_position_derivative_frame(params):
    state = np.array([0.7, -1.1, 0.35, 1.4, 0.06, 0.2])
    control = np.array([0.3, -0.08])
    angle = -0.73
    rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    rotated_state = state.copy()
    rotated_state[:2] = rotation @ state[:2]
    rotated_state[2] += angle

    actual = rhs(state, control, params)
    rotated = rhs(rotated_state, control, params)
    np.testing.assert_allclose(rotated[:2], rotation @ actual[:2], atol=1e-12, rtol=1e-12)
    np.testing.assert_allclose(rotated[2:], actual[2:], atol=1e-12, rtol=1e-12)


def test_euler_uses_one_previous_state_for_all_derivatives(params):
    state = np.array([0.2, -0.4, 0.7, 1.0, 0.05, 0.3])
    control = np.array([0.45, -0.1])
    dt = 0.002
    expected = state + dt * scalar_rhs(state, control, params)
    np.testing.assert_allclose(euler_step(state, control, params, dt), expected, atol=1e-12, rtol=1e-12)


@pytest.mark.parametrize("vx", [0.0, -1.0])
def test_t03_rhs_rejects_nonpositive_longitudinal_speed(params, vx):
    state = np.array([0.0, 0.0, 0.0, vx, 0.0, 0.0])
    with pytest.raises(ValueError):
        rhs(state, np.array([0.2, 0.0]), params)


@pytest.mark.parametrize("index", [0, 1], ids=["duty", "steering"])
@pytest.mark.parametrize("bad_value", [np.nan, np.inf], ids=["nan", "inf"])
def test_t03_rhs_rejects_nonfinite_controls(params, index, bad_value):
    state = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
    control = np.array([0.2, 0.0])
    control[index] = bad_value
    with pytest.raises(ValueError):
        rhs(state, control, params)


@pytest.mark.parametrize("index,bad_value", [(0, np.inf), (3, np.nan)])
def test_t03_rhs_rejects_nonfinite_state_values(params, index, bad_value):
    state = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
    state[index] = bad_value
    with pytest.raises(ValueError):
        rhs(state, np.array([0.2, 0.0]), params)


def test_t03_rhs_rejects_state_with_wrong_shape(params):
    state = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0]).reshape(6, 1)
    with pytest.raises(ValueError):
        rhs(state, np.array([0.2, 0.0]), params)


def test_t02_euler_first_order_convergence_against_solve_ivp(params):
    initial = np.array([0.1, -0.2, 0.15, 1.0, 0.01, 0.05])
    control = np.array([0.35, 0.04])
    duration = 0.02
    reference = solve_ivp(
        lambda _t, x: scalar_rhs(x, control, params),
        (0.0, duration),
        initial,
        method="DOP853",
        rtol=1e-13,
        atol=1e-14,
    ).y[:, -1]

    errors = []
    for dt in (0.002, 0.001, 0.0005):
        state = initial.copy()
        for _ in range(round(duration / dt)):
            state = euler_step(state, control, params, dt)
        errors.append(np.linalg.norm(state - reference))

    assert errors[0] > errors[1] > errors[2], errors
    ratios = np.array(errors[:-1]) / np.array(errors[1:])
    assert np.all((ratios > 1.7) & (ratios < 2.3)), (errors, ratios)


def test_t03_integrator_rejects_nonfinite_control(params):
    state = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
    with pytest.raises(ValueError):
        euler_step(state, np.array([np.nan, 0.0]), params, 0.001)


@pytest.mark.parametrize("dt", [0.0, -0.001, np.inf], ids=["zero", "negative", "infinite"])
def test_t03_integrator_rejects_nonpositive_or_nonfinite_step(params, dt):
    state = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
    with pytest.raises(ValueError):
        euler_step(state, np.array([0.2, 0.0]), params, dt)


def test_integrator_rejects_initial_state_outside_forward_motion_domain(params):
    state = np.zeros(6)
    with pytest.raises(ValueError):
        euler_step(state, np.array([0.2, 0.0]), params, 0.001)
