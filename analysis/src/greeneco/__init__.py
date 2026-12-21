"""GreenEco: ecological protection and renewable-energy siting analysis.

National renewable potential and local alternative sites.

* :mod:`greeneco.grid` - the global 100 m analysis grid;
* :mod:`greeneco.geometry` - exact WGS84 ellipsoidal cell area and distances;
* :mod:`greeneco.energy` - the frozen energy conversion constants;
* :mod:`greeneco.ecology` - ecological index quantiles, buckets and protection rules;
* :mod:`greeneco.candidates` - complete 50 km candidate neighbourhoods;
* :mod:`greeneco.flow` - certified min-cost max-flow and the SFC / IA / CL decomposition;
* :mod:`greeneco.capacity` - compressed pattern max-flow with two sink-capacity models;
* :mod:`greeneco.summarize` - aggregate-table recomputation from published per-country tables;
* :mod:`greeneco.nulls` - the N1 / N2 null-model building blocks;
* :mod:`greeneco.paths` - configuration-driven input path resolution.

Every constant used here is frozen in :mod:`greeneco.parameters`; nothing in this
package reads a machine-specific path unless a path configuration is supplied.
"""

from __future__ import annotations

__version__ = "3.0.0"

__all__ = [
    "__version__",
    "capacity",
    "candidates",
    "ecology",
    "energy",
    "flow",
    "geometry",
    "grid",
    "nulls",
    "parameters",
    "paths",
    "summarize",
]
