"""Six-state Dynamic Bicycle Model used as the simulation plant."""

from dataclasses import dataclass, fields
import math
from typing import TypeAlias

import numpy as np
from numpy.typing import ArrayLike, NDArray


FloatVector: TypeAlias = NDArray[np.float64]


@dataclass(frozen=True)
class VehicleParameters:
    """Parametri fisici SI separati dalle equazioni (§2.2, tabelle 2.1–2.2).

    Questa separazione consente di riconoscere quali numeri descrivono il
    veicolo e quali formule ne descrivono il moto; i valori sono quelli della
    baseline indicata in SPECIFICATION.md e restano configurabili.
    """

    L: float = 0.062
    lf: float = 0.029
    lr: float = 0.033
    m: float = 0.041
    Izz: float = 27.8e-6
    Cm1: float = 0.287
    Cm2: float = 0.0545
    Cr0: float = 0.0518
    Cr2: float = 0.00035
    Cf: float = 2.0
    Cr: float = 2.0

    def __post_init__(self) -> None:
        values = {item.name: getattr(self, item.name) for item in fields(self)}
        if not all(math.isfinite(float(value)) for value in values.values()):
            raise ValueError("vehicle parameters must be finite")
        for name in ("L", "lf", "lr", "m", "Izz", "Cf", "Cr"):
            if values[name] <= 0:
                raise ValueError(f"{name} must be positive")
        for name in ("Cm1", "Cm2", "Cr0", "Cr2"):
            if values[name] < 0:
                raise ValueError(f"{name} must be nonnegative")


def _vector(value: ArrayLike, shape: tuple[int, ...], label: str) -> FloatVector:
    try:
        vector = np.asarray(value, dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be a numeric vector with shape {shape}") from exc
    if vector.shape != shape:
        raise ValueError(f"{label} must have shape {shape}; got {vector.shape}")
    if not np.isfinite(vector).all():
        raise ValueError(f"{label} must contain only finite values")
    return vector


def _validated_state(state: ArrayLike) -> FloatVector:
    vector = _vector(state, (6,), "state")
    if vector[3] <= 0.0:
        raise ValueError("Dynamic Bicycle Model is defined here only for vx > 0")
    return vector


def rhs(
    state: ArrayLike,
    control: ArrayLike,
    params: VehicleParameters = VehicleParameters(),
) -> FloatVector:
    """Calcola le derivate del plant a sei stati descritto in §2.2, eq. 2.1–2.9.

    L'ordine è ``[X,Y,phi,vx,vy,omega]`` e l'ingresso è ``[d, delta]``.
    Intuitivamente: prima si calcolano gli angoli di deriva e le forze alle
    ruote, poi da queste si ricavano accelerazioni e moto globale.

    Qui non si saturano i comandi: la formula del plant riceve l'ingresso
    richiesto così com'è; eventuali limiti fisici appartengono al livello che
    applica il comando. Le forze laterali sono lineari negli angoli di deriva.
    """
    x = _validated_state(state)
    u = _vector(control, (2,), "control")
    if not isinstance(params, VehicleParameters):
        raise TypeError("params must be a VehicleParameters instance")

    X, Y, phi, vx, vy, omega = x
    d, delta = u

    alpha_f = delta - math.atan((vy + params.lf * omega) / vx)
    alpha_r = -math.atan((vy - params.lr * omega) / vx)
    Fy_f = params.Cf * alpha_f
    Fy_r = params.Cr * alpha_r
    Fx = (
        d * (params.Cm1 - params.Cm2 * vx)
        - params.Cr0 * np.sign(vx)
        - params.Cr2 * vx * abs(vx)
    )

    derivatives = np.array(
        [
            vx * math.cos(phi) - vy * math.sin(phi),
            vx * math.sin(phi) + vy * math.cos(phi),
            omega,
            (Fx - Fy_f * math.sin(delta)) / params.m + vy * omega,
            (Fy_r + Fy_f * math.cos(delta)) / params.m - vx * omega,
            (params.lf * Fy_f * math.cos(delta) - params.lr * Fy_r) / params.Izz,
        ],
        dtype=np.float64,
    )
    if not np.isfinite(derivatives).all():
        raise ValueError("plant derivatives are non-finite for this state and control")
    return derivatives
