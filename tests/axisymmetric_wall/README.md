Run `tests/axisymmetric_wall/run_axisymmetric_wall_regressions.sh` from any
working directory. The script builds an isolated solver and focused geometry
test with the same compiler and flags, then runs two complete equilibrium decks.

The focused test checks that empty Fourier basis modes and OFF17/OFF25-sized
roundoff do not create finite wall corrugation. Analytic surfaces verify wall
coordinates and toroidal derivative signs for both signs of the fundamental
helical harmonic, including a purely vertical axis displacement. The QAS3
fixture additionally preserves the existing prescription for real helical
geometry. Vacuum tests check analytic metric values and invariance under a full
turn for equal and unequal vacuum exponents, with and without a periodic angular
displacement. The full decks check the eigenvalue receipt and saved vacuum metric
axisymmetry; the unequal-exponent deck previously failed with intersecting
pseudo-surfaces.

`qas3_pvi.data` is the formatted plasma-vacuum-interface spectrum generated from
the repository's QAS3 benchmark by the baseline solver at commit
`ab6c628c9f8b7bdd2c300599b6938f25d3aa8291`. It is frozen at the precision of that
existing diagnostic format, not a replacement equilibrium. The golden fundamental
wall coefficient was obtained by replaying this spectrum through baseline
PLAVAC with `NOWALL=-1`, `AWALL=1.2`, and `WCT=0.66667`. Replaying it with the fix
produces an identical complete wall spectrum on a resolved 128 by 48 grid.
