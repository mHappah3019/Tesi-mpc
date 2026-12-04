"""Discrete local kinematic bicycle matrices from REQ-03."""

import numpy as np
from numpy.typing import NDArray


def _positive_finite_scalar(value: float, label: str) -> float:
    array = np.asarray(value, dtype=np.float64)
    if array.shape != () or not np.isfinite(array):
        raise ValueError(f"{label} must be a finite scalar")
    scalar = float(array)
    if scalar <= 0.0:
        raise ValueError(f"{label} must be positive")
    return scalar


def build_discrete_model(
    v0: float, Ts: float, L: float
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Costruisce le matrici cinematiche locali A e B (§2.3.1–2.4.3, REQ-03).

    Lo stato è ``[y_L, eta]``: errore laterale nel frame locale e differenza
    angolare rispetto all'orientamento del frame. A ogni campione si usa la
    velocità longitudinale misurata ``v0``; durante il rollout questa resta
    congelata. La formula è una linearizzazione a piccoli angoli, non il plant
    dinamico completo né un modello valido globalmente.
    """
    speed = _positive_finite_scalar(v0, "v0")
    sample_time = _positive_finite_scalar(Ts, "Ts")
    wheelbase = _positive_finite_scalar(L, "L")

    A = np.array([[1.0, speed * sample_time], [0.0, 1.0]], dtype=np.float64)
    B = np.array([[speed * sample_time], [speed * sample_time / wheelbase]], dtype=np.float64)
    return A, B

