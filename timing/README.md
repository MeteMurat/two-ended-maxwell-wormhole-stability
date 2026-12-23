# Radial propagation and a two-receiver timing experiment

These calculations accompany *Monopole oscillations and radial wave delays at fixed wormhole geometry*, manuscript revision 79. They reproduce Figures 1 and 3 and the radial delays in Table 4. The profiles have a common static metric, magnetic field and spherical frequency. Their radial propagation times differ.

## Reproduce

Use an isolated Python environment. From this directory run

    python -m pip install -r requirements.txt
    python -B verify.py

The verifier checks the release files against SHA256SUMS.txt and runs both scripts in a temporary directory. It compares every table entry (relative tolerance 1e-11 and absolute tolerance 1e-12 in each column's units) and checks that the figure files are produced. It leaves the archived results unchanged. The tested environment uses CPython 3.12.16 on Linux. PDF metadata and font embedding can vary.

To regenerate the files for inspection, copy this directory first. In the copy run

    python -B predictions.py --figure
    python -B two_receivers.py --figure

These commands overwrite the corresponding outputs in the copy. Keep both scripts together. Without --figure only mpmath is needed and the two summary tables are regenerated. The curve data require --figure. Keep Python assertions enabled.

## Files and units

- predictions.py computes the weighted moments, profile parameters, spherical frequency ratios, normalized shear ratios and radial delays. Response.pdf corresponds to Figure 1.
- radial_predictions.csv contains four profiles. The dimensionless quantities are the profile amplitude, frequency relative to the reference, throat speed in units of c, and relative shear shape between b and 2b. Each delay appears both as c times the delay divided by b and in seconds. The outward path runs from 2b to 10b on one side. The crossing path joins opposite ends at 10b. The remote column takes the same-side receiver to infinity with the source at 2b. The advance row is a superluminal radial control.
- two_receivers.py matches the exterior delay at 10b by varying the quadratic model's source radius. Timing.pdf corresponds to Figure 3.
- two_receivers.csv gives the source radius divided by b, the two local proper lags and their clock-corrected difference. Columns ending in _over_b_c give the times in units of b/c. Columns ending in _ms give milliseconds. The difference equals the lag at 10b divided by its lapse minus the lag at 7b divided by its lapse.
- timing_curves.csv records 1,124 synthetic samples. Panel a fixes the observer at 10b and varies the source radius. Panel b varies the observer with the two matched source radii held fixed. The power is the exponent in the kinetic profile. All radii are divided by b. The lag column is in milliseconds.

The illustrative scale is b = 2 × 10⁹ m with c = 299792458 m/s. Times scale linearly with b at fixed radius ratios. For a common source at 2b the quadratic and quartic profiles give 78.51 and 10.88 ms at 10b. With source radii 6.15588592346b and 2b, both give 10.88 ms there. The clock-corrected differences between receivers are 7.619 and 0.145 ms. The 18 cancellation checks combine two profiles, three source radii per profile and three common emission offsets.

## Scope

The data are synthetic and use radial geometric optics at fixed angular multipole. The experiment assumes two static receivers on the same outward path identifying the same pair of signals. It does not model detector performance, finite-band propagation, or an ultraviolet cutoff. OpenAI ChatGPT assisted with code, numerical checks, plotting and documentation. The scripts share background functions. Reproduction of the curves alone does not validate the full stability analysis.
