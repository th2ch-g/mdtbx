"""Ion counts from box volume and concentration."""

import math

from ..config import AVOGADRO_CONST


def calc_ion_conc_from_volume(volume: float, concentration: float) -> int:
    if not math.isfinite(volume) or volume < 0:
        raise ValueError("Volume must be a finite non-negative value")
    if not math.isfinite(concentration) or concentration < 0:
        raise ValueError("Concentration must be a finite non-negative value")
    # concentration [M] = concentration [mol/L]
    # volume [A^3] = volume x 10^-3 [nm^3] = volume x 10^-3 x 10^-24 [L]
    # AVOGADRO = 6.022 * 10^23 [mol^-1]
    # -> concentration [M] * volume [A^3] * 1/10000
    return int(volume * concentration * AVOGADRO_CONST // 10000)
