"""Numerical integration for the thesis plant."""

import math

import numpy as np
from numpy.typing import ArrayLike, NDArray

from src.models.dynamic_bicycle import VehicleParameters, _validated_state, rhs


def euler_step(
    state: ArrayLike,
    control: ArrayLike,
    params: VehicleParameters,
    Tp: float = 0.001,
) -> NDArray[np.float64]:
    """Avanza il plant di un passo con Eulero esplicito (§2.2, eq. 2.9).

    Prima valuta tutte le derivate sullo stesso stato ``x_k`` e poi aggiorna
    simultaneamente ogni componente con ``x_k + Tp * dx``. In questo modo le
    componenti nuove non influenzano a metà passo le altre equazioni.
    """
    x = _validated_state(state)
    if not np.isscalar(Tp) or not math.isfinite(float(Tp)) or float(Tp) <= 0.0:
        raise ValueError("Tp must be a finite positive scalar")
    next_state = x + float(Tp) * rhs(x, control, params)
    return _validated_state(next_state).copy()
