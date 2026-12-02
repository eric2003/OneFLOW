# 90-degree rectangular C-bend diffuser — experimental reference

This case is based on **Development of Flow within a Diffusing C-Duct —
Experimental Investigation and Numerical Validation** by Nirmal K. Das,
B. Halder, P. Ray and B. Majumdar, *International Journal of Engineering
Research and Applications*, Vol. 3, Issue 3 (2013), pp. 711–716.

Paper: https://www.ijera.com/papers/Vol3_issue3/DR33711716.pdf

## Geometry taken from the publication

- 90-degree C-shaped circular-arc centreline.
- Centreline radius: 0.382 m.
- The curved section is described as four 22.5-degree segments.
- Centreline arc length: 0.6000441968 m.
- Rectangular width varies linearly from 0.05 m at inlet to 0.10 m at outlet.
- Height remains 0.10 m.
- Area ratio: 2.0.
- Inlet hydraulic diameter reported by the paper: 0.0666 m.

The benchmark geometry in this case describes the curved diffuser itself.
The paper also states that constant-area straight ducts precede and follow
the curved section. Their exact lengths must be checked against Figure 2
before adding them to the CFD domain; they are not guessed in this definition.

## Experimental operating point and observations

- Air flow, turbulent regime.
- Inlet mass-averaged velocity: 60 m/s.
- Reynolds number: 2.35 × 10^5, based on inlet hydraulic diameter and
  mass-averaged inlet velocity.
- Six measurement sections: Inlet (0°), A (11.25°), B (33.75°),
  C (56.25°), D (78.75°), and Outlet (90°).
- 180 wall pressure taps distributed over the four walls at the six sections.
- Mean velocity, static pressure and total pressure were measured at all
  six cross-sectional planes.

Reported experimental performance targets:

| Quantity | Experimental value |
|---|---:|
| Mass-averaged static pressure recovery coefficient | 52.48% |
| Mass-averaged total pressure loss coefficient | 15.5% |

The paper's Standard k-epsilon CFD comparison reports 61.6% pressure
recovery and 9.1% total-pressure loss. These are numerical reference results,
not experimental acceptance targets.

## Data and verification status

The publication presents velocity profiles, wall-pressure distributions,
velocity contours and pressure-recovery curves as figures. It does not
provide machine-readable raw measurement tables. Therefore:

1. Geometry and operating-point metadata can be encoded directly from the
   paper.
2. Experimental curves must be digitized into versioned CSV files before
   pointwise CFD validation.
3. Each digitized series must retain its source figure, axes/normalization,
   calibration method and estimated digitization uncertainty.
4. Mesh generation, OneFLOW ingestion, CFD smoke and experimental
   validation remain separate lifecycle stages.

The case should eventually compare the six-section velocity profiles,
wall-pressure distributions and the two global performance coefficients.
A successful tetrahedral mesh or CFD smoke run must not be described as
experimental validation.
