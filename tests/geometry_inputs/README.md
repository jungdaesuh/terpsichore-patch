# Geometry input regressions

Run `tests/geometry_inputs/run_geometry_input_regressions.sh` with GNU Fortran,
Python 3, and GNU Make. Set `TMPDIR` to an external artifact directory. Set
`TPR_KEEP_TEST_SCRATCH=1` to retain the copied sources, decks, logs, and outputs.
The build enables array bounds checks and traps invalid operations, division by
zero, and overflow.

The two VMEC cases read the bundled equilibrium but reduce the independent
Boozer mapping basis: either maximum poloidal mode 7 or toroidal modes -4..4.
Both mapping tables still have at least 94 entries. Every serialized geometry,
Jacobian, and force coefficient must survive, including those outside the mapping
bounds. The test then calls the actual COSPOL/LGIKVM reconstruction and compares
R and Z against the complete source expansion. This does not require the mapping
expansion to contain the same harmonics: COSPOL evaluates each MX/NX directly.
The existing LMNB >= LMNV guard is still necessary because some work arrays use
the mapping count as their allocated extent.

The analytic cases use the code's fixed Solov'ev parameters R0=3, a=1, elongation
1, 48 radial intervals, 11 geometry modes, and 200 angular quadrature points.
The independent reference is Eq. (25) and its following interior-coordinate
formula in [Liu, Hastie, and Hender, *Modification of Delta prime by magnetic
feedback and kinetic effects*](https://publications.lib.chalmers.se/records/fulltext/172090/local_172090.pdf):

```
R = R0 sqrt(1 + 2 r cos(theta)/R0)
Z = r sin(theta)/sqrt(1 + 2 r cos(theta)/R0)
```

INSOL=1 uses r/a=s; INSOL=2 uses r/a=sqrt(s). The old selector-2 message called
this radial coordinate volume, but its exact definition is squared minor radius
(normalized poloidal flux for this solution); exact enclosed volume is not
proportional to s. The Jacobian and toroidal flux means are compared against an
independent 4,000-point quadrature; the volume normalization is integrated on the
solver's half mesh. The Fourier reconstruction is checked with tolerances that
allow the fixed 11-mode truncation: 2e-6 for R, 3e-5 for Z, 2e-4 for the Jacobian.

Both analytic coordinates are exercised through the entire stability pipeline,
with m=2..4, n=1 displacements and fixed boundary. A third case uses a mapping
basis with nonzero toroidal modes and seven toroidal grid points; its analytic
source remains axisymmetric. It checks that lambda has zero toroidal Fourier
coefficients rather than dividing by the zero poloidal mode. Unsupported INSOL=3
must reject cleanly. An analytic mapping table with only four modes must also
reject before geometry allocation because shared work arrays require at least
11 source slots.

These tests establish input preservation, agreement with the analytic geometry,
and finite completed solves. Their small displacement bases and fixed grids do
not certify converged physical stability predictions or equality of the analytic
branches' discrete eigenvalues.
