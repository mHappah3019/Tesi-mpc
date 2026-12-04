"""Independent acceptance tests for local geometry and the kinematic model."""

import numpy as np
import pytest

from src.models.kinematic_bicycle import build_discrete_model
from src.reference.geometry import front_point, to_global, to_local


def scalar_to_local(point, origin, psi):
    dx = float(point[0]) - float(origin[0])
    dy = float(point[1]) - float(origin[1])
    return np.array(
        [np.cos(psi) * dx + np.sin(psi) * dy,
         -np.sin(psi) * dx + np.cos(psi) * dy]
    )


def test_t04_front_point_transform_and_inverse():
    state = np.array([1.0, 2.0, np.pi / 2, 1.0, 0.0, 0.0])
    pf = front_point(state, lf=0.029)
    np.testing.assert_allclose(pf, [1.0, 2.029], atol=1e-14, rtol=0.0)

    global_point = np.array([0.9, 2.229])
    local_point = to_local(global_point, pf, np.pi / 2)
    np.testing.assert_allclose(local_point, [0.2, 0.1], atol=1e-12, rtol=0.0)
    np.testing.assert_allclose(to_global(local_point, pf, np.pi / 2), global_point, atol=1e-12, rtol=0.0)
    np.testing.assert_allclose(to_local(pf, pf, np.pi / 2), [0.0, 0.0], atol=1e-14, rtol=0.0)


def test_local_coordinates_are_invariant_to_common_global_transform():
    origin = np.array([-0.4, 1.3])
    point = np.array([0.8, -0.2])
    psi = 0.7
    angle = -1.1
    rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    shift = np.array([2.0, -3.0])

    transformed = to_local(point, origin, psi)
    transformed_global = to_local(
        rotation @ point + shift,
        rotation @ origin + shift,
        psi + angle,
    )
    np.testing.assert_allclose(transformed, scalar_to_local(point, origin, psi), atol=1e-12, rtol=0.0)
    np.testing.assert_allclose(transformed_global, transformed, atol=1e-12, rtol=0.0)


@pytest.mark.parametrize(
    "points",
    [np.zeros(3), np.zeros((2, 1)), np.zeros((1, 2, 2))],
    ids=["wrong-vector-length", "wrong-matrix-width", "extra-dimension"],
)
def test_geometry_rejects_points_with_wrong_shape(points):
    with pytest.raises(ValueError):
        to_local(points, np.zeros(2), 0.0)


def test_geometry_rejects_wrong_origin_and_state_shapes():
    with pytest.raises(ValueError):
        to_local(np.zeros((2, 2)), np.zeros(3), 0.0)
    with pytest.raises(ValueError):
        front_point(np.zeros(5), lf=0.029)


@pytest.mark.parametrize("bad_value", [np.nan, np.inf], ids=["nan", "inf"])
@pytest.mark.parametrize("input_kind", ["point", "psi", "origin", "state", "lf"])
def test_geometry_rejects_nonfinite_inputs(bad_value, input_kind):
    with pytest.raises(ValueError):
        if input_kind == "point":
            to_local(np.array([bad_value, 0.0]), np.zeros(2), 0.0)
        elif input_kind == "psi":
            to_local(np.zeros(2), np.zeros(2), bad_value)
        elif input_kind == "origin":
            to_local(np.zeros(2), np.array([bad_value, 0.0]), 0.0)
        elif input_kind == "state":
            front_point(np.array([0.0, 0.0, bad_value, 1.0, 0.0, 0.0]), lf=0.029)
        else:
            front_point(np.zeros(6), lf=bad_value)


def test_t05_matrices_scalar_update_and_velocity_refresh():
    A, B = build_discrete_model(v0=1.0, Ts=0.1, L=0.5)
    np.testing.assert_allclose(A, [[1.0, 0.1], [0.0, 1.0]], atol=1e-14, rtol=0.0)
    np.testing.assert_allclose(B, [[0.1], [0.2]], atol=1e-14, rtol=0.0)
    assert A.shape == (2, 2)
    assert B.shape == (2, 1)

    y, eta, delta = 0.3, -0.2, 0.05
    expected = np.array([y + 0.1 * (eta + delta), eta + 0.2 * delta])
    np.testing.assert_allclose(A @ [y, eta] + B[:, 0] * delta, expected, atol=1e-14, rtol=0.0)

    A2, B2 = build_discrete_model(v0=2.0, Ts=0.1, L=0.5)
    np.testing.assert_allclose(A2, [[1.0, 0.2], [0.0, 1.0]], atol=1e-14, rtol=0.0)
    np.testing.assert_allclose(B2, [[0.2], [0.4]], atol=1e-14, rtol=0.0)


@pytest.mark.parametrize(
    "name,value",
    [("v0", 0.0), ("v0", -1.0), ("Ts", 0.0), ("Ts", -0.1), ("L", 0.0), ("L", -0.5)],
    ids=["v0-zero", "v0-negative", "Ts-zero", "Ts-negative", "L-zero", "L-negative"],
)
def test_kinematic_model_rejects_nonpositive_parameters(name, value):
    params = {"v0": 1.0, "Ts": 0.1, "L": 0.5}
    params[name] = value
    with pytest.raises(ValueError):
        build_discrete_model(**params)


@pytest.mark.parametrize("name", ["v0", "Ts", "L"])
@pytest.mark.parametrize("value", [np.nan, np.inf, -np.inf], ids=["nan", "inf", "negative-inf"])
def test_kinematic_model_rejects_nonfinite_parameters(name, value):
    params = {"v0": 1.0, "Ts": 0.1, "L": 0.5}
    params[name] = value
    with pytest.raises(ValueError):
        build_discrete_model(**params)
