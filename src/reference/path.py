"""Geometria della polilinea percorsa dal centro dell'asse anteriore (REQ-08)."""

from dataclasses import dataclass
from math import ceil, floor

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .geometry import _finite_scalar


@dataclass(frozen=True)
class Projection:
    """Punto (X, Y) sulla pista, ascissa lungo la pista e distanza dal punto richiesto, in metri."""

    point: NDArray[np.float64]
    progress: float
    distance: float
    segment_index: int


class NoProjectionCandidates(ValueError):
    """La finestra non interseca alcun segmento del percorso."""

    def __init__(self, low: float, high: float) -> None:
        self.window = (low, high)
        super().__init__(f"window {self.window} does not intersect the path")


class PolylinePath:
    """Polilinea parametrizzata da s, la distanza percorsa dal primo waypoint in metri."""

    def __init__(self, waypoints: ArrayLike, *, closed: bool = False) -> None:
        points = np.asarray(waypoints, dtype=np.float64)
        if points.ndim != 2 or points.shape[1] != 2 or not np.isfinite(points).all():
            raise ValueError("waypoints must have finite shape (N, 2)")
        # Rimuove il secondo punto di ogni coppia consecutiva identica.
        duplicates = np.flatnonzero(np.all(points[1:] == points[:-1], axis=1)) + 1
        vertices = np.delete(points, duplicates, axis=0)
        self.closed = bool(closed)
        if self.closed and len(vertices) and np.array_equal(vertices[-1], vertices[0]):
            vertices = vertices[:-1]
        if len(vertices) < 2:
            raise ValueError("at least two distinct waypoints are required")

        self.waypoints = vertices
        self._nodes = np.vstack((vertices, vertices[0])) if self.closed else vertices
        self.segment_starts = self._nodes[:-1]
        self.segment_vectors = np.diff(self._nodes, axis=0)
        self.segment_lengths = np.linalg.norm(self.segment_vectors, axis=1)
        self.segment_count = len(self.segment_lengths)
        self.cumulative = np.r_[0.0, np.cumsum(self.segment_lengths)]
        self.total_length = float(self.cumulative[-1])
        if not np.isfinite(self.total_length) or np.any(np.diff(self.cumulative) <= 0):
            raise ValueError("segment lengths must give finite, increasing progress")
        self._directions = self.segment_vectors / self.segment_lengths[:, None]

    def _sample_progress(self, progress: ArrayLike) -> NDArray[np.float64]:
        s = np.asarray(progress, dtype=np.float64)
        if s.ndim > 1 or not np.isfinite(s).all():
            raise ValueError("progress must be a finite scalar or vector")
        if self.closed:
            # La posizione si ripete a ogni giro, anche quando il progresso supera la lunghezza della pista.
            s = s % self.total_length
        return s

    def point_at(self, progress: ArrayLike) -> NDArray[np.float64]:
        """Interpola (X, Y) a una o più ascisse s. Fuori da un percorso aperto restituisce l'estremo più vicino."""
        s = self._sample_progress(progress)
        x = np.interp(s, self.cumulative, self._nodes[:, 0])
        y = np.interp(s, self.cumulative, self._nodes[:, 1])
        return np.stack((x, y), axis=-1)

    def direction_at(self, progress: ArrayLike) -> NDArray[np.float64]:
        """Versore globale uscente al vertice, ultimo versore alla fine di un percorso aperto."""
        s = self._sample_progress(progress)
        # Le sole soglie interne assegnano gli estremi al primo e all'ultimo segmento.
        indices = np.searchsorted(self.cumulative[1:-1], s, side="right")
        return self._directions[indices].copy()

    def project_global(self, point: ArrayLike, *, segment_index: int | None = None) -> Projection:
        """Localizza il punto iniziale sull'intera pista o sul segmento di partenza indicato."""
        return self.project(point, segment_index=segment_index)

    def project_window(self, point: ArrayLike, low: float, high: float) -> Projection:
        """Proietta il punto sulla porzione di pista compresa fra le ascisse low e high."""
        return self.project(point, window=(low, high))

    def project(
        self, point: ArrayLike, *, window: tuple[float, float] | None = None, segment_index: int | None = None
    ) -> Projection:
        """Sceglie la proiezione a distanza minima. A pari distanza prevale l'ascissa minore (D-12)."""
        segment_indices = range(self.segment_count)
        if segment_index is not None:
            if isinstance(segment_index, bool) or not isinstance(segment_index, (int, np.integer)):
                raise ValueError("segment_index must be an integer")
            if segment_index not in segment_indices:
                raise ValueError("segment_index is outside the path")
            segment_indices = (segment_index,)
        low, high = 0.0, self.total_length
        laps = range(1)
        if window is not None:
            low, high = (_finite_scalar(s, "window bound") for s in window)
            if not 0 <= low <= high:
                raise ValueError("window must satisfy 0 <= low <= high")
            if self.closed:
                # Alla linea del traguardo i due giri condividono un estremo della finestra.
                first_lap = ceil(low / self.total_length) - 1
                last_lap = floor(high / self.total_length)
                laps = range(first_lap, last_lap + 1)
        query = np.asarray(point, dtype=np.float64)
        if query.shape != (2,) or not np.isfinite(query).all():
            raise ValueError("point must be a finite vector with shape (2,)")

        candidates = []
        for lap in laps:
            lap_start_s = lap * self.total_length
            for i in segment_indices:
                segment_start_s = lap_start_s + self.cumulative[i]
                segment_end_s = lap_start_s + self.cumulative[i + 1]
                allowed_start_s = max(low, segment_start_s)
                allowed_end_s = min(high, segment_end_s)
                if allowed_start_s > allowed_end_s:
                    continue

                start_xy = self.segment_starts[i]
                unit_direction = self._directions[i]
                # Il prodotto scalare dà la distanza con segno dall'inizio del segmento, lungo la sua retta.
                along_segment = np.dot(query - start_xy, unit_direction)
                projected_s = float(np.clip(segment_start_s + along_segment, allowed_start_s, allowed_end_s))
                projected_xy = start_xy + (projected_s - segment_start_s) * unit_direction
                distance = float(np.linalg.norm(query - projected_xy))
                candidates.append(Projection(projected_xy, projected_s, distance, i))

        if not candidates:
            raise NoProjectionCandidates(low, high)
        return min(candidates, key=lambda p: (p.distance, p.progress))
