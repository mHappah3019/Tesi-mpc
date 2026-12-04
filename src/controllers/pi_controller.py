"""Discrete longitudinal PI controller with directional conditional integration."""

from dataclasses import dataclass
import math
from numbers import Real


def _finite_scalar(value: float, name: str) -> float:
    if not isinstance(value, Real):
        raise ValueError(f"{name} must be a finite scalar")
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a finite scalar") from exc
    if not math.isfinite(result):
        raise ValueError(f"{name} must be a finite scalar")
    return result


@dataclass(frozen=True)
class PIOutput:
    """Signals produced by one PI update."""

    error: float
    duty_raw: float
    duty_applied: float
    integral: float


class PIController:
    """PI discreto per la velocità longitudinale (§2.7 e REQ-09).

    A ogni chiamata confronta ``vx_ref`` e ``vx``, aggiorna l'integrale e
    produce il duty del motore. Il duty grezzo spiega la richiesta del PI;
    quello applicato è limitato all'intervallo fisico [0, 1]. Periodo e guadagni
    sono espliciti, così non si confonde il tempo del PI con quello del plant.
    La sezione §2.7 della tesi corrente è incompleta: la scelta discreta e la
    gestione dell'integrale seguono la decisione D-13; la baseline longitudinale
    è descritta anche nella tesi Nicoli-Castiglia, §3.3.
    """

    DUTY_MIN = 0.0
    DUTY_MAX = 1.0

    def __init__(self, kp: float, ki: float, Tpi: float) -> None:
        self.kp = _finite_scalar(kp, "kp")
        self.ki = _finite_scalar(ki, "ki")
        self.Tpi = _finite_scalar(Tpi, "Tpi")
        if self.kp < 0.0 or self.ki < 0.0:
            raise ValueError("kp and ki must be nonnegative")
        if self.Tpi <= 0.0:
            raise ValueError("Tpi must be positive")
        self._integral = 0.0

    @property
    def integral(self) -> float:
        return self._integral

    def step(self, vx_ref: float, vx: float) -> PIOutput:
        """Esegue un aggiornamento secondo la regola discreta approvata in D-13.

        L'integrale viene prima aggiornato col rettangolo ``Tpi * errore``.
        Se il duty saturerebbe e l'errore lo spingerebbe ancora più fuori, si
        conserva il vecchio integrale (anti-windup direzionale). Il comando
        saturato non modifica retroattivamente il duty grezzo.
        """
        reference = _finite_scalar(vx_ref, "vx_ref")
        measured = _finite_scalar(vx, "vx")
        error = reference - measured
        integral_candidate = self._integral + self.Tpi * error
        duty_raw = self.kp * error + self.ki * integral_candidate
        if not math.isfinite(integral_candidate) or not math.isfinite(duty_raw):
            raise ValueError("PI update produced a non-finite candidate")

        duty_applied = min(self.DUTY_MAX, max(self.DUTY_MIN, duty_raw))
        blocks_integration = (duty_raw > self.DUTY_MAX and error > 0.0) or (
            duty_raw < self.DUTY_MIN and error < 0.0
        )
        if not blocks_integration:
            self._integral = integral_candidate

        return PIOutput(
            error=error,
            duty_raw=duty_raw,
            duty_applied=duty_applied,
            integral=self._integral,
        )

    def reset(self) -> None:
        """Clear the stored integral state."""
        self._integral = 0.0
