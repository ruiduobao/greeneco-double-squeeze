"""The frozen energy model.

The manuscript defines the annual energy of a cell as

.. math::

    E_{\\mathrm{PV},i} = \\mathbb{I}_{\\mathrm{PV}}(i)\\, \\mathrm{PVOUT}_i
        \\times 365 \\times D_{\\mathrm{PV}} \\times A_i

    E_{\\mathrm{W},i} = \\mathbb{I}_{\\mathrm{W}}(i)\\, \\mathrm{CF}_i
        \\times 8760 \\times D_{\\mathrm{W}} \\times A_i

with ``D_PV = 5.0 MWp/km^2`` and ``D_W = 1.5 MW/km^2``. With the area expressed
in square metres and the energy in kWh per year, this is exactly the pair of
constants used by the code:

.. code-block:: text

    PV_K   = 365 * 5 / 1000   = 1.825    kWh per m^2 per (kWh/kWp/day)
    WIND_K = 8760 * 1.5 / 1000 = 13.14   kWh per m^2 per unit capacity factor

The factor 1000 is the MWp -> kWp conversion; the capacity density is applied
per square metre because the area enters in m^2. The independent check against
the published global table recovers a mean PV resource of 4.84 kWh/kWp/day and a
mean wind capacity factor of 0.33 over the S1 baseline, both consistent with the
admissibility thresholds (2.0 and 0.15) and with the published energies.
"""

from __future__ import annotations

import numpy as np

from . import parameters as P

__all__ = [
    "PV_K",
    "WIND_K",
    "pv_energy_kwh",
    "wind_energy_kwh",
    "cell_energy_kwh",
    "compatible_energy_kwh",
]


def pv_energy_kwh(pvout, area_m2):
    """Annual PV energy of a cell, in kWh per year.

    Parameters
    ----------
    pvout : float or ndarray
        PVOUT in kWh/kWp/day (Global Solar Atlas long-term specific yield).
    area_m2 : float or ndarray
        Cell area in square metres (see :func:`greeneco.grid.pixel_area_m2`).
    """
    return np.asarray(pvout, dtype=np.float64) * P.PV_K * np.asarray(area_m2, dtype=np.float64)


def wind_energy_kwh(cf, area_m2):
    """Annual wind energy of a cell, in kWh per year.

    Parameters
    ----------
    cf : float or ndarray
        Wind capacity factor (unitless, IEC class 2, 100 m hub height).
    area_m2 : float or ndarray
        Cell area in square metres.
    """
    return np.asarray(cf, dtype=np.float64) * P.WIND_K * np.asarray(area_m2, dtype=np.float64)


def cell_energy_kwh(pvout, cf, area_m2, pv_mask=None, wind_mask=None):
    """Single-technology energy of a cell: the higher of the two technologies.

    This is the "union_single_tech" accounting used for the headline development
    potential. It is a land-accounting convention, not an engineering statement
    that PV and wind cannot co-locate.

    The optional masks select the cells where each technology is physically
    admissible. Without masks both technologies are assumed present.
    """
    e_pv = pv_energy_kwh(pvout, area_m2)
    e_wd = wind_energy_kwh(cf, area_m2)
    if pv_mask is not None:
        e_pv = np.where(np.asarray(pv_mask, bool), e_pv, 0.0)
    if wind_mask is not None:
        e_wd = np.where(np.asarray(wind_mask, bool), e_wd, 0.0)
    return np.maximum(e_pv, e_wd)


def compatible_energy_kwh(energy_kwh, buildable_fraction):
    """Energy weighted by the strict buildable fraction ``f`` of the cell.

    ``f`` is the share of the cell that the strict land-cover product declares
    buildable; it is 0..1 and 255 marks an invalid cell. The manuscript
    discounts both area and energy by this fraction.
    """
    return np.asarray(energy_kwh, dtype=np.float64) * np.asarray(buildable_fraction, dtype=np.float64)


#: Re-exported for convenience.
PV_K = P.PV_K
WIND_K = P.WIND_K
