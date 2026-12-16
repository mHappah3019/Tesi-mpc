"""Finite-horizon prediction matrices for the incremental kinematic model.

Software stacking contract:
* ``xi`` has shape ``(3,)`` and order ``[y_L, eta, delta_previous]``.
* ``DeltaU`` has shape ``(Nu,)`` and order
  ``[Delta_delta(k), ..., Delta_delta(k + Nu - 1)]``.
* Predicted augmented states stack by sample as
  ``[y_1, eta_1, delta_1, y_2, eta_2, delta_2, ...]``.
* The SISO output stacks as ``[y_1, ..., y_Np]``.
* Returned matrix shapes are ``F (3*Np, 3)``, ``H (3*Np, Nu)``,
  ``Cp (Np, 3*Np)``, ``G (Np, Nu)``; ``f`` has shape ``(Np,)``.
"""

from operator import index

import numpy as np
from numpy.typing import ArrayLike, NDArray


def _integer_horizon(value: int, label: str) -> int:
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{label} must be an integer")
    try:
        result = index(value)
    except TypeError as exc:
        raise ValueError(f"{label} must be an integer") from exc
    if result < 1:
        raise ValueError(f"{label} must be positive")
    return result


def _finite_matrix(value: ArrayLike, shape: tuple[int, ...], label: str) -> NDArray[np.float64]:
    try:
        matrix = np.asarray(value, dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be a finite numeric array with shape {shape}") from exc
    if matrix.shape != shape:
        raise ValueError(f"{label} must have shape {shape}; got {matrix.shape}")
    if not np.isfinite(matrix).all():
        raise ValueError(f"{label} must contain only finite values")
    return matrix


def build_prediction(
    Aa: ArrayLike,
    Ba: ArrayLike,
    C: ArrayLike,
    Np: int,
    Nu: int,
    xi: ArrayLike,
) -> tuple[
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
]:
    """Costruisce le predizioni finite dell'MPC (§2.5, REQ-05).

    F descrive come evolve lo stato senza nuove variazioni di sterzo; H
    descrive l'effetto di ciascuna variazione futura. C_p nasconde la memoria
    dello sterzo e lascia osservabile solo y_L. Perciò l'uscita si scrive
    ``Y_hat = G @ DeltaU + f``: effetto dei comandi più risposta libera.
    Dopo Nu gli incrementi sono zero, quindi lo sterzo assoluto resta costante.
    Gli indici e lo stacking seguono D-09 e la convenzione elencata sopra.
    """
    prediction_horizon = _integer_horizon(Np, "Np")
    control_horizon = _integer_horizon(Nu, "Nu")
    if control_horizon > prediction_horizon:
        raise ValueError("Nu must be less than or equal to Np")

    augmented_A = _finite_matrix(Aa, (3, 3), "Aa")
    augmented_B = _finite_matrix(Ba, (3, 1), "Ba")
    output_C = _finite_matrix(C, (1, 3), "C")
    initial_state = _finite_matrix(xi, (3,), "xi")

    powers = [np.eye(3, dtype=np.float64)]
    for _ in range(prediction_horizon):
        powers.append(powers[-1] @ augmented_A)

    F = np.vstack(powers[1:])
    H = np.zeros((3 * prediction_horizon, control_horizon), dtype=np.float64)
    for j in range(1, prediction_horizon + 1):
        row = slice(3 * (j - 1), 3 * j)
        for i in range(1, min(j, control_horizon) + 1):
            H[row, i - 1] = (powers[j - i] @ augmented_B)[:, 0]

    Cp = np.kron(np.eye(prediction_horizon, dtype=np.float64), output_C)
    G = Cp @ H
    f = Cp @ F @ initial_state
    if not all(np.isfinite(value).all() for value in (F, H, Cp, G, f)):
        raise ValueError("prediction matrices contain non-finite values")
    return F, H, Cp, G, f

