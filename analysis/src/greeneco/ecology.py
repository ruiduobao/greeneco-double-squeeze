"""Ecological indices, their quantile buckets and the three protection rules.

Two ecological indices drive the red lines:

* ``carbon``  - the carbon sensitivity index ``I_C`` in [0, 1];
* ``biodiv``  - the decoupled biodiversity index ``I_B`` in [0, 1].

Both are *prepared inputs*: the builder that turns the upstream SoilGrids and
ESA CCI Biomass layers (carbon) and the AOH species layers (biodiversity) into
these indices is not part of the published code. What is frozen here is the
global quantile table that defines the red lines and the byte-level semantics of
the quantised ``eco`` byte of the global product.

Quantised byte layout of the global product (``eco.tif``)::

    bits 0-2  carbon bucket     0 <= P67 < 1 <= P70 < 2 <= P80 < 3 <= P90 < 4
    bits 3-5  biodiv bucket     same encoding
    bits 6-7  legacy protected-area flags (core PA, buffered S3 PA)
    value 7 in a bucket means "index invalid"

Protected-area byte layout of ``pa_new.tif``::

    bit 0  core protected areas (WDPA IUCN Ia/Ib/II/III/IV + China core zones)
    bit 1  all protected areas (WDPA + all China zones)
    bit 2  all protected areas dilated by a 10 pixel disk
    bit 3  legacy reproduction layer (shard 0 only, no filters)

The three nested scenarios are:

=========  ==========================================  ===================
scenario  red line (facilities affected)              compliant sinks
=========  ==========================================  ===================
S1        none (domain and strict land baseline)     all S1 cells
S2        carbon > P80 or biodiv > P80 or core PA    carbon <= P80, biodiv <= P80,
                                                       not core PA
S3        carbon > P67 or biodiv > P67 or buffered    carbon <= P67, biodiv <= P67,
          all PA                                      not buffered all PA
=========  ==========================================  ===================

The red lines nest (S3 superset of S2 superset of S1) because P67 < P80 and
because the core protected-area class is contained in the 10 pixel buffer of
all protected areas. Consequently the S3 compliant cells are a subset of the
S2 compliant cells. Holding the source cohort, technology and radius fixed
retains this ordering for each candidate set. Synthetic PA bytes must also
respect the core, all and buffered-all containment for this property to hold.
"""

from __future__ import annotations

import numpy as np

from . import parameters as P

__all__ = [
    "ECO_INVALID",
    "QUANTILES",
    "quantile_bucket",
    "bucket_from_thresholds",
    "compliant_mask",
    "red_line_mask",
    "decode_eco_byte",
    "pa_core_bit",
    "pa_all_bit",
    "pa_all_buffer_bit",
]

#: Sentinel stored in a quantile bucket when the index is invalid.
ECO_INVALID = 7

#: Global quantiles of the two ecological indices.
QUANTILES = P.ECOLOGY_QUANTILES

_BUCKET_QUANTILES = (67, 70, 80, 90)


def quantile_bucket(values, quantiles=None, index="carbon"):
    """Bucket of a continuous index value.

    The bucket is the number of quantiles that the value exceeds, so

    * ``0`` for ``value <= P67``,
    * ``1`` for ``P67 < value <= P70``,
    * ``2`` for ``P70 < value <= P80``,
    * ``3`` for ``P80 < value <= P90``,
    * ``4`` for ``value > P90``.

    Comparisons are exact floating point comparisons, and a value exactly equal
    to a quantile stays in the lower bucket.
    """
    q = QUANTILES[index] if quantiles is None else quantiles
    values = np.asarray(values, dtype=np.float64)
    bucket = np.zeros(values.shape, np.uint8)
    for p in _BUCKET_QUANTILES:
        bucket += (values > q[p]).astype(np.uint8)
    return bucket


def bucket_from_thresholds(values, thresholds, invalid=None):
    """Bucket from an explicit threshold table, with an invalid-value mask.

    Parameters
    ----------
    values : ndarray
        Index values.
    thresholds : dict
        ``{quantile: value}`` pairs.
    invalid : ndarray of bool, optional
        Cells whose value must be marked invalid (bucket 7).
    """
    values = np.asarray(values, dtype=np.float64)
    bucket = np.zeros(values.shape, np.uint8)
    for p in sorted(thresholds):
        bucket += (values > thresholds[p]).astype(np.uint8)
    if invalid is not None:
        bucket[np.asarray(invalid, bool)] = ECO_INVALID
    return bucket


def decode_eco_byte(eco):
    """Split a quantised ``eco`` byte into its carbon and biodiv buckets."""
    eco = np.asarray(eco, dtype=np.uint8)
    return eco & 7, (eco >> 3) & 7


def pa_core_bit(pa):
    """Core protected-area flag of a ``pa_new`` byte."""
    return (np.asarray(pa, dtype=np.uint8) & 1) == 1


def pa_all_bit(pa):
    """All-protected-area flag of a ``pa_new`` byte."""
    return ((np.asarray(pa, dtype=np.uint8) >> 1) & 1) == 1


def pa_all_buffer_bit(pa):
    """Ten pixel buffer of all protected areas, flag of a ``pa_new`` byte."""
    return ((np.asarray(pa, dtype=np.uint8) >> 2) & 1) == 1


def _index_valid(carbon_bucket, biodiv_bucket):
    return (carbon_bucket != ECO_INVALID) & (biodiv_bucket != ECO_INVALID)


def compliant_mask(eco, pa, rule):
    """Cells that may receive a relocated facility under one protection rule.

    Parameters
    ----------
    eco : ndarray of uint8
        Quantised ecological byte of the global product.
    pa : ndarray of uint8
        Quantised protected-area byte of ``pa_new.tif``.
    rule : {'S2_new', 'S3_new', 'S2_old', 'S3_old'}
        ``*_new`` rules use the complete WDPA mask of ``pa_new.tif``;
        ``*_old`` rules use the legacy masks stored in the high bits of ``eco``.
    """
    cb, bb = decode_eco_byte(eco)
    ok = _index_valid(cb, bb)
    if rule == "S2_new":
        return ok & (cb < 3) & (bb < 3) & (~pa_core_bit(pa))
    if rule == "S3_new":
        return ok & (cb < 1) & (bb < 1) & (~pa_all_buffer_bit(pa))
    if rule == "S2_old":
        return ok & (cb < 3) & (bb < 3) & (((np.asarray(eco, np.uint8) >> 6) & 1) == 0)
    if rule == "S3_old":
        return ok & (cb < 1) & (bb < 1) & (((np.asarray(eco, np.uint8) >> 7) & 1) == 0)
    raise ValueError(f"unknown protection rule {rule!r}")


def red_line_mask(eco, pa, scenario):
    """Cells inside the red line of a scenario (the cells that make a facility
    a conflict facility).

    ``BASE`` has no red line. ``P70``/``P80``/``P90`` combine the matching
    ecological quantile with the core protected areas. ``S3_P67_PABUF``
    combines the P67 quantile with the ten pixel buffer of all protected areas.
    """
    cb, bb = decode_eco_byte(eco)
    ok = _index_valid(cb, bb)
    eco = np.asarray(eco, np.uint8)
    pa = np.asarray(pa, np.uint8)
    if scenario == "BASE":
        return np.zeros(eco.shape, bool)
    if scenario in ("P70", "P80", "P90"):
        # bucket >= k  <=>  value > P_q for q = 70 -> 2, 80 -> 3, 90 -> 4
        min_bucket = {"P70": 2, "P80": 3, "P90": 4}[scenario]
        return ok & ((cb >= min_bucket) | (bb >= min_bucket) | pa_core_bit(pa))
    if scenario == "S3_P67_PABUF":
        return ok & ((cb >= 1) | (bb >= 1) | pa_all_buffer_bit(pa))
    if scenario == "PA_CORE_ONLY":
        return ok & pa_core_bit(pa)
    if scenario == "PA_ALL_ONLY":
        return ok & pa_all_bit(pa)
    raise ValueError(f"unknown scenario {scenario!r}")
