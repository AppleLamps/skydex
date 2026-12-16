# Reproducing the 2022 TW58 audit

Run these commands from the repository root on Linux in a fresh Python 3.12 environment.

```sh
D=findings/followups/2022-tw58/code/neptune-resonance-both-directions
python3 -m pip install -r "$D/requirements.txt"
bash "$D/run.sh"
```

The wrapper checks the previous study's inputs, fetches and verifies [DE440s](https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp), then runs all five scripts. Allow several CPU-minutes and about 250 MB of scratch space. Set WORKERS to cap process count and TW_CACHE to an absolute scratch path to reuse a kernel. Arrays stay there. With a completed cache, run just `TW_CACHE=/path/to/cache python3 "$D/analyze.py"` to regenerate the summary and figure. Chaotic trajectories can diverge across platforms. Compare classifications and early trajectories before comparing late-time individual clones.

## Inputs and conventions

The sibling archival-precovery-sdss-ps1 directory supplies James Guillochon's MPC snapshot (22 DECam and Rubin positions), two SDSS measurements, four PS1 nightly positions, combined Cartesian covariance and original dynamics routines. The original discovery is due to Joshua Wolk, Will DePue and Luke Farritor. No pixel data were remeasured. The epoch is JD 2461043.5 TDB. Times in the integrations are offsets in Julian years. DE440s supplies initial conditions at that epoch, not a planetary trajectory extrapolated for millions of years.

- **fit.py** uses the prior solution as a starting guess for a new six-component least-squares fit. Earth geocentre plus rotating station, iterated light time, fixed daily cubic splines of DE440s perturbers and a DOP853 massless-body integration. Sun and eight planetary systems, Earth and Moon combined for gravity. The residuals use observed east and north tangent vectors, in arcseconds. Formal uncertainties come from the inverse normal matrix with the supplied coordinate errors, no extra variance or within-night correlations. The fit omits relativistic light bending and non-gravitational forces. The final check uses the new state plus 24 new draws, seed 440.
- **replay.py** runs the prior dyn_class.py twice in separate processes using the published state and covariance. The second process replaces only orbitlib.bary_body, leaving masses, integrator, sampling, seed 11, the heliocentric angle and the previous classification code intact. Each occupied arc is 360 degrees minus the largest circular gap among the final 1,000 of 2,000 samples. An arc below 340 degrees passes that study's bounded-angle test. This statistic alone is not a test for uninterrupted libration.
- **integrate.py** uses [DE440 gravitational parameters](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/gm_de440.tpc), the Sun plus terrestrial planets at their joint centre of mass, four massive giant-planet systems and massless test bodies. The published nominal orbit accompanies each group of 16 new covariance draws. Identical copies of the nominal orbit are checked and counted once. WHFast uses Jacobi coordinates, corrector 11, fixed 0.5-year steps, outputs at 500-year intervals, and separate forward and backward integrations. A 0.25-year repeat includes two controls displaced by ±1 au at fixed eccentricity and angles.
- **controls.py** compares four initializations with the older masses, fixed 0.25-year steps and corrector 11. builtin uses the previous planetary state function, de replaces all states, onlyN replaces Neptune alone, exceptN replaces everything except Neptune. The mixed states serve only as sensitivity tests. The 25-orbit sets run for 1 Myr, the nominal orbits for 10 Myr. A separate adaptive IAS15 run uses the independent model for 350 kyr and samples every 100 years. The WHFast comparison uses their common times.
- **analyze.py** measures the Jacobi angle using Neptune relative to the interior barycentre and the test body relative to the system barycentre. All longitudes are J2000 ecliptic. The angle is 23λ − 3λN − 20ϖ. Additional harmonics add 2kω for k = 1…10, where ω is the argument of perihelion. These do not exhaust angles involving planetary perihelia and nodes. The first 360-degree span is the first output when the running maximum minus minimum of the unwrapped angle reaches a turn. This statistic does not date resonance escape. A value of −1 indicates no crossing by the end of that series. The semimajor-axis statistic is (max a − min a) / a at epoch, evaluated separately in each direction.

## Interpretation

The main comparison changes only the planetary state provider in the published experiment. The additional controls, inclination terms and independent refit are sensitivity checks motivated by the initial discrepancy. Clone counts describe the chosen covariance samples. They do not measure capture probabilities. The physical size and hydrostatic state of 2022 TW58 are outside the scope of this audit.
