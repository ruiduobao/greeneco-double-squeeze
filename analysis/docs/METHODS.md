# Calculation methods

## 1. The grid

The analysis grid is a regular latitude/longitude raster on WGS84 with a cell
size of 1/1008 degree (0.00099206349 degree) in both directions, 362880 columns
and 141120 rows. The grid is *centre registered*: the centre of the first cell
is at longitude -180 and latitude 80, and the last row of centres is at
latitude -59.99901, so the grid covers 80 degrees north to 60 degrees south.

At the equator a cell spans about 110.44 m east to west and 109.70 m north to south.
The WGS84 ellipsoidal zone integral gives its area in square metres.

    A = dLon * integral over the row of a^2 (1-e^2) cos(phi) / (1-e^2 sin^2 phi)^2 dphi

evaluated in closed form. At the equator a cell holds 12114.47 m^2, at 80
degrees north 2131.24 m^2. A spherical approximation with the mean radius
R = 6371.0088 km overestimates area by approximately 0.45% at the equator and underestimates it by 0.85% at 80°N.

The origin stored in the product rasters differs from the analytic grid by
about 2e-10 degrees (2e-5 m) because it is inherited from the source country
raster. Every stage converts a cell index to a coordinate with the analytic
constant, so the offset cancels in all distances.

## 2. Energy

    E_PV [kWh/yr] = PVOUT [kWh/kWp/day] * 365 * D_PV / 1000 * area[m^2]
    E_W  [kWh/yr] = CF    [1]          * 8760 * D_W  / 1000 * area[m^2]

with D_PV = 5.0 MWp/km^2 and D_W = 1.5 MW/km^2. The factor 1/1000 converts MW per square kilometre
to kW per square metre. The resulting constants are PV_K = 1.825 and
WIND_K = 13.14.

A cell is admissible for PV when PVOUT > 2.0 kWh/kWp/day and the slope is at
most 5 degrees, and for wind when CF > 0.15 and the slope is at most 15
degrees. The *compatible* area and energy of a cell are discounted by the
strict buildable fraction f of the cell.

The development potential of a cell is the **maximum** of its PV and wind
potential, never their sum: the land is counted once.

## 3. Ecological indices and red lines

Both dimensionless indices must be in [0, 1] for inclusion. The prepared rasters can also contain negative or missing values. I_C measures carbon and I_B measures biodiversity. The stored cutoffs are given below.

| quantile | I_C | I_B |
|---|---|---|
| P67 | 0.22940715 | 0.10422605 |
| P70 | 0.24036865 | 0.11269055 |
| P80 | 0.28741015 | 0.18195535 |
| P90 | 0.37578965 | 0.28682055 |

The product stores each index as a bucket: the number of quantiles the value
exceeds (0 to 4), with 7 marking an invalid value. Comparisons are exact
floating point comparisons and a value equal to a quantile stays in the lower
bucket.

Protected areas come from the complete February 2026 WDPA (all three shards)
plus the Chinese national functional zones, with the following definitions:

* *core*: WDPA IUCN category in {Ia, Ib, II, III, IV}, plus the Chinese core
  protection zones and nature parks;
* *all*: every WDPA polygon, plus every Chinese functional zone;
* *buffered all*: all protected areas dilated by a disk of 10 pixels (the
  Euclidean distance between pixel centres is at most 10).

STATUS "Proposed" and "Not Reported", the designation "UNESCO-MAB Biosphere
Reserve" and the realm "Marine" are excluded. Features with ISO3 = CHN are
dropped because China comes from the national zones.

The three scenarios are:

| scenario | red line (facilities affected) | compliant sinks |
|---|---|---|
| S1 | none | all S1 cells |
| S2 | I_C > P80 or I_B > P80 or core PA | I_C <= P80 and I_B <= P80 and not core PA |
| S3 | I_C > P67 or I_B > P67 or buffered all PA | I_C <= P67 and I_B <= P67 and not buffered all PA |

The exclusion area grows from S1 to S2 to S3. The corresponding eligible land shrinks. S3 has a lower threshold for both indices and the buffered all-area mask includes the core mask. With sources held fixed, every eligible S3 candidate is also eligible under S2.

A facility needs valid geographic assignment, positive potential and at least one footprint cell meeting the resource and slope criteria for its technology. At least half of all footprint cells must have valid ecological information. At least half of **those valid cells** must be excluded for a facility to enter a conflict cohort.

## 4. National potential and local alternatives

For each country or territory sum the larger compatible PV or wind potential in each cell. The national contraction is 100 times the difference between the S2 and S3 totals divided by the S2 total. Match the S2 conflict cohort twice, varying only the candidate rule. The local decline in percentage points is 100 times SFC(S2_new) minus 100 times SFC(FIX_S3). Pair these statistics for 117 countries and territories. The global flow includes 119. SGP and NCL lack paired national potential estimates and account for 30 units in total.

A turbine requires one unit. Solar demand equals footprint area in hectares rounded to the nearest integer with a minimum of one. A candidate cell must be unoccupied, in the same country or territory, technically eligible for the source technology, eligible under the scenario and within the search radius. Its annual potential must reach 80% of the mean annual potential per footprint cell for that technology. The source average uses footprint cells with valid resource data. Here generation is evaluated on whole cell areas. The buildable fraction screens candidates and weights aggregate potential, without an additional multiplier in the 80% test. All cells touched by existing footprints are excluded. Each eligible cell supplies a single unit shared across facilities and technologies.

At each radius the maximum flow divided by total demand is SFC. The facility-level upper bound IA is the sum of the smaller of demand and candidate count at each facility, divided by the same total. The capacity lost to competition is CL = IA - SFC.

    1 - SFC = (1 - IA) + CL

The residual-cut certificate applies to maximum flow on the full feasible graph. The secondary distance objective is minimised on retained edges. This does not certify minimum total distance on the full graph. The exercise measures the feasibility of hypothetical alternatives.

## 5. Conditional comparisons

N1 draws alternative source locations within country, technology, buildability class and resource tercile using pixel area as the sampling weight. The original code permits fallback to neighbouring strata and limited reuse after repeated unsuccessful draws. Counts of these events were not retained. N2 forms single-linkage clusters within 2 km and attempts a rigid translation. After 50 unsuccessful placements it reverts to individual draws. At 50 km, 2,050 of 5,483 country-replicate records with multi-facility clusters contain at least one such fallback. China and India use 19 replicates each, the other 61 units use 99. First average replicates within country, then weight by S2 demand.

A separate ecological check uses 200 within-country permutations of 256 by 256 cell blocks. The last sampled block is fractionally counted to match excluded energy. Cross-taxon estimates have no associated permutation intervals.

## 6. Candidate maps and area capacity

The Brazil, Spain and Japan case studies enumerate complete 50 km candidate sets. Cells are shared if two or more facilities can use them. The national comparison uses the full sets, and the half-degree windows illustrate local patterns. Selection uses half-open bins. Map statistics count cells within the plotted raster frame, including some boundary centres. Brazil and Japan therefore have 269 and 4 additional S2 candidate cells respectively. Spain has the same count.

A separate sensitivity analysis uses six single-country solar windows, two in each absolute latitude band. Windows where fewer than half of the facilities have candidates were excluded. Only the selected solar facilities compete. Group cells by identical sets of eligible facilities. Assign each group either its cell count or its summed WGS84 area in integer square metres. Multiply the original solar demand by 10,000 in the area runs. The comparison covers only these windows.
