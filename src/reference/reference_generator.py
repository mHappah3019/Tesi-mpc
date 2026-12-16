"""Riferimenti laterali nel frame congelato al campione MPC corrente (REQ-08)."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ..models.kinematic_bicycle import _positive_finite_scalar
from .geometry import _finite_scalar, front_point, to_local
from .path import PolylinePath


@dataclass(frozen=True)
class OrthogonalReference:
    """Geometria congelata ai passi 1..Np per lo scarto dalla retta del segmento (D-05)."""

    points: NDArray[np.float64]       # (Np, 2), punti di pista locali [m]
    normals: NDArray[np.float64]      # (Np, 2), normali unitarie sinistre locali
    predicted_x: NDArray[np.float64]  # (Np,), avanzamento longitudinale del modello [m]


class ProgressiveReferenceGenerator:
    def __init__(self, path: PolylinePath, *, initial_progress: float | None = None,
                 initial_segment: int | None = None) -> None:
        self.path = path
        self.reset(initial_progress=initial_progress, initial_segment=initial_segment)

    def reset(self, *, initial_progress: float | None = None, initial_segment: int | None = None) -> None:
        if initial_progress is not None:
            if initial_segment is not None:
                raise ValueError("provide initial_progress or initial_segment, not both")
            initial_progress = _finite_scalar(initial_progress, "initial_progress")
            if initial_progress < 0 or (not self.path.closed and initial_progress > self.path.total_length):
                raise ValueError("initial_progress is outside the path")
        self._initial_progress = initial_progress
        self._initial_segment = initial_segment
        self.progress: float | None = None

    def generate(
        self, state: ArrayLike, *, v0: float, Ts: float, Np: int, delta_t: float, lf: float
    ) -> NDArray[np.float64]:
        """Restituisce le sole ordinate locali per i chiamanti che usano il costo laterale."""
        reference = self.generate_orthogonal(state, v0=v0, Ts=Ts, Np=Np, delta_t=delta_t, lf=lf)
        return reference.points[:, 1].copy()

    def generate_orthogonal(
        self, state: ArrayLike, *, v0: float, Ts: float, Np: int, delta_t: float, lf: float
    ) -> OrthogonalReference:
        """Localizza con delta_t e campiona con Ts. Passare il risultato a solve_mpc ed evaluate_cost."""
        v0 = _positive_finite_scalar(v0, "v0")
        Ts = _positive_finite_scalar(Ts, "Ts")
        delta_t = _positive_finite_scalar(delta_t, "delta_t")
        if isinstance(Np, bool) or not isinstance(Np, (int, np.integer)) or Np < 1:
            raise ValueError("Np must be a positive integer")

        pf = front_point(state, lf)
        psi = float(np.asarray(state)[2])
        previous = self.progress
        if previous is not None:
            high = previous + v0 * delta_t
            if not self.path.closed:
                high = min(high, self.path.total_length)
            s0 = self.path.project_window(pf, previous, high).progress
        elif self._initial_progress is not None:
            s0 = self._initial_progress
        else:
            s0 = self.path.project_global(pf, segment_index=self._initial_segment).progress

        predicted_x = np.arange(1, Np + 1) * v0 * Ts
        future_s = s0 + predicted_x
        points = to_local(self.path.point_at(future_s), pf, psi)
        # I versori subiscono solo la rotazione del frame.
        tangents = to_local(self.path.direction_at(future_s), (0.0, 0.0), psi)
        normals = np.column_stack((-tangents[:, 1], tangents[:, 0]))

        self.progress = s0
        return OrthogonalReference(points, normals, predicted_x)


__all__ = ["OrthogonalReference", "ProgressiveReferenceGenerator"]
