"""Front-axle reference point and frozen local-frame transformations."""

import math

import numpy as np
from numpy.typing import ArrayLike, NDArray


def _finite_scalar(value: float, label: str) -> float:
    array = np.asarray(value, dtype=np.float64)
    if array.shape != () or not np.isfinite(array):
        raise ValueError(f"{label} must be a finite scalar")
    return float(array)


def _points(value: ArrayLike, label: str) -> NDArray[np.float64]:
    try:
        points = np.asarray(value, dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must have shape (2,) or (N, 2)") from exc
    if points.shape != (2,) and (points.ndim != 2 or points.shape[1] != 2):
        raise ValueError(f"{label} must have shape (2,) or (N, 2); got {points.shape}")
    if not np.isfinite(points).all():
        raise ValueError(f"{label} must contain only finite values")
    return points


def front_point(state: ArrayLike, lf: float) -> NDArray[np.float64]:
    """Calcola il centro dell'asse anteriore a partire dal baricentro.

    In termini intuitivi, si parte dalla posizione globale del baricentro e si
    avanza di ``lf`` nella direzione indicata da ``phi``. È il punto guida
    richiesto dalla tesi, §2.3.1 (REQ-02), non la posizione del baricentro.
    """
    try:
        vector = np.asarray(state, dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise ValueError("state must be a finite vector with shape (6,)") from exc
    if vector.shape != (6,) or not np.isfinite(vector).all():
        raise ValueError("state must be a finite vector with shape (6,)")
    wheelbase_front = _finite_scalar(lf, "lf")
    if wheelbase_front <= 0.0:
        raise ValueError("lf must be positive")

    X, Y, phi = vector[:3]
    return np.array(
        [X + wheelbase_front * math.cos(phi), Y + wheelbase_front * math.sin(phi)],
        dtype=np.float64,
    )


def to_local(points: ArrayLike, origin: ArrayLike, psi: float) -> NDArray[np.float64]:
    """Esprime punti globali nel frame locale con asse y rivolto a sinistra.

    L'origine e l'orientamento sono quelli fissati al campione corrente:
    durante una singola predizione il frame non segue il veicolo. La rotazione
    inversa porta gli assi globali a coincidere con x avanti e y a sinistra,
    come in §2.3.2 della tesi (REQ-02).
    """
    global_points = _points(points, "points")
    frame_origin = _points(origin, "origin")
    if frame_origin.shape != (2,):
        raise ValueError(f"origin must have shape (2,); got {frame_origin.shape}")
    angle = _finite_scalar(psi, "psi")
    c, s = math.cos(angle), math.sin(angle)
    rotation = np.array([[c, -s], [s, c]], dtype=np.float64)
    return (global_points - frame_origin) @ rotation


def to_global(points_local: ArrayLike, origin: ArrayLike, psi: float) -> NDArray[np.float64]:
    """Riconverte punti locali in coordinate globali, invertendo §2.3.2.

    Si usa la stessa origine e lo stesso angolo del frame congelato al campione;
    questa funzione è utile per riportare disegni o predizioni sulla mappa.
    """
    local_points = _points(points_local, "points_local")
    frame_origin = _points(origin, "origin")
    if frame_origin.shape != (2,):
        raise ValueError(f"origin must have shape (2,); got {frame_origin.shape}")
    angle = _finite_scalar(psi, "psi")
    c, s = math.cos(angle), math.sin(angle)
    rotation = np.array([[c, -s], [s, c]], dtype=np.float64)
    return local_points @ rotation.T + frame_origin

