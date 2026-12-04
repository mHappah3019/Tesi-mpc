"""Focused acceptance tests for the discrete longitudinal PI controller."""

import pytest

from src.controllers.pi_controller import PIController


def test_t13_integral_first_law_and_accumulation():
    controller = PIController(kp=0.2, ki=0.5, Tpi=0.1)
    errors = (1.0, 0.5, -0.2)
    expected_integrals = (0.1, 0.15, 0.13)
    expected_raw = (0.25, 0.175, 0.025)

    for error, integral, duty in zip(errors, expected_integrals, expected_raw):
        result = controller.step(vx_ref=error, vx=0.0)
        assert result.integral == pytest.approx(integral, abs=1e-12)
        assert result.duty_raw == pytest.approx(duty, abs=1e-12)
        assert result.duty_applied == pytest.approx(duty, abs=1e-12)


def test_duty_is_limited_at_both_bounds():
    controller = PIController(kp=2.0, ki=0.0, Tpi=0.001)
    high = controller.step(vx_ref=1.0, vx=0.0)
    assert high.duty_raw == 2.0
    assert high.duty_applied == 1.0

    controller.reset()
    low = controller.step(vx_ref=0.0, vx=1.0)
    assert low.duty_raw == -2.0
    assert low.duty_applied == 0.0


def test_directional_anti_windup_blocks_and_allows_integral_updates():
    controller = PIController(kp=0.1, ki=2.0, Tpi=1.0)

    controller.step(vx_ref=0.4, vx=0.0)
    upper = controller.step(vx_ref=0.4, vx=0.0)
    assert upper.duty_applied == 1.0
    assert upper.integral == pytest.approx(0.4)

    leaving_upper = controller.step(vx_ref=0.0, vx=0.1)
    assert leaving_upper.integral == pytest.approx(0.3)
    assert leaving_upper.duty_raw == pytest.approx(0.59)

    # Seed the otherwise unreachable negative-integral state to exercise
    # the lower-limit block/release branch independently.
    controller._integral = -0.4
    lower = controller.step(vx_ref=0.0, vx=0.1)
    assert lower.duty_applied == 0.0
    assert lower.integral == pytest.approx(-0.4)

    leaving_lower = controller.step(vx_ref=0.1, vx=0.0)
    assert leaving_lower.integral == pytest.approx(-0.3)


def test_reset_clears_the_integral_state():
    controller = PIController(kp=0.2, ki=0.5, Tpi=0.1)
    controller.step(vx_ref=1.0, vx=0.0)
    controller.reset()
    assert controller.integral == 0.0
