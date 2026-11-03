# One fixed Maxwell-budget candidate: mild lapse and negligible total field load

## Current status and scope

The earlier Q=10^-24 redesign reduced the local magnetic field but left an
enormous total Maxwell energy. That did not meet the stated physical-load
goal. This note fixes **one** new value, Q=10^-60, from explicit joint
energy and flux budgets, keeping a=10^-8 and b=2e9 m. There is no parameter
scan and no new geometric ansatz.

The new exact base has a mild lapse, normal nonzero Maxwell matter, a
regular throat, the previous small tidal bound, and negligible total
Maxwell energy and flux. Its static equations and continuous coefficient
signs pass exactly. **The base alone still fails the physical even-throat
energy test.** The current candidate therefore includes the separately
defined background-invisible intrinsic-curvature square. Its saved
finite-dimensional configuration tests are useful evidence, but both the
GLOBAL PHYSICAL KINETIC FORM and the CONTINUUM CONFIGURATION ENERGY remain
OPEN. No completed kinetic certificate exists for this changed action.
All-sector stability, observational acceptance and
human safety are not established.

Q also enters the reconstructed action functions. The value 10^-60 fixes a
new action and its matched background together; it is not a change of flux
inside the previously frozen Q=10^-24 action. All earlier modules and
physical witnesses are preserved.

## 1. Select Q from the total Maxwell budget before computing the model

For the fixed Newton normalization and theory length,

    F=c^4/[16 pi G_N(1-a/2)],
    B0=sqrt(mu0 F Q)/b,
    flux_magnitude=4 pi b sqrt(mu0 F Q).

The total proper Maxwell energy over BOTH ends is

    E_EM=4 pi F b Q I,
    I=integral_0^1 dx/sqrt(B(x)).

Here B=(1-x)P(x) and P=1+x/2+d2 x²>=1 for x in [0,1]. Consequently I<=2,
which gives the continuous analytic bound

    E_EM <= 8 pi F b Q.

Use the explicit illustrative requirements

    E_EM <= 10^-6 J,
    flux_magnitude <= 1 Wb.

These imply the sufficient bounds

    Q <= 8.26271759838e-60        (total proper energy),
    Q <= 5.23242704551e-58       (flux magnitude).

The single fixed choice Q=10^-60 lies below both bounds. This selection
addresses actual total load, not merely the local field amplitude.

## 2. Exact core and action functions

The spatial geometry and lapse keep the same algebraic construction:

    B2=Q(a+2)/[4(2-a)]-a/32,
    d2=1/2+B2,
    B=(1-x)(1+x/2+d2 x²),

    n2=Q/16+a/128+d2/4-5/32,
    n3=-(32Qa-56Q+4a²+128ad2-87a+544d2+428)/7680,
    N=1-x/4+n2 x²+n3 x³,
    x=b/R.

Use the polynomial-w construction that removes the old off-background
pole and odd cubic sign:

    d=(3/2+d2)/2,
    g=x^6(2d2 x-B2),
    M=(1+d-Q/2)N(1)-dN_x(1),
    kappa_w=M/{4[dg_x(1)-(1+d)g(1)]},

    f=FN,
    R3=-2x^4(2d2 x-B2)/b²,
    w=kappa_w Fb²x²,
    Phi=f-2wR3=F[N+4kappa_w g].

The exact inverse formulas in physical_budget_core.py reconstruct h and
U. They solve the radial, angular and lapse equations, including ordinary
minimally coupled Maxwell, without residuals. The throat condition removes
the apparent zero in h. At the fixed rational parameters, both the h
numerator and denominator have strictly positive polynomial coefficients.
The N_x polynomial has strictly negative coefficients. Thus h>0 and
single-valued x(N) hold continuously over the physical interval; these
are not sampled signs.

The resulting numbers are

    N0=0.62760416671875...,
    kappa_w=0.0920572917063639323...,
    Phi0/F=0.9958333334291341146...,
    h0/F=80.1359644926828611... .

The flat h,h_N,w,w_N jets remain the required ones, U begins at x^6,
and U6=-0.22786458322265625... . The polynomial w is nonnegative on both
sides of flat x=0 and has no near-flat rational pole. This is a structural
action-domain improvement, not proof of finite-environment observational
acceptance.

## 3. Actual physical load after the single budget choice

| Quantity | Q=10^-60 result |
|---|---:|
| Maximum local magnetic field | 8.69718e-22 T |
| Total two-ended Maxwell proper energy | 9.73066e-8 J |
| Total two-ended Maxwell Killing energy | 7.66585e-8 J |
| Proper-energy mass equivalent | 1.08268e-24 kg |
| Magnetic flux magnitude through each end | 0.0437168 Wb |
| Minimum lapse | 0.62760417 |
| Metric-inferred mass at each end | 6.73295e35 kg |
| Same mass in stated solar-mass units | approximately 338600 |

The two outward fluxes have opposite signs. Their net oriented flux is
zero; the table reports the magnitude through one sphere.

The asymptotic geometric mass has NOT been reduced. It follows from
N=1-b/(4R)+... with the stated Newton normalization. It is not a material
inventory and is not a separately evaluated canonical boundary charge
of the modified theory. The gravitational field and theory length remain
large even though the normal Maxwell field is now negligible.

The ordinary Maxwell stress still obeys NEC, WEC, DEC and SEC. Its very small
amplitude does not change those signs. It is now a spectator: the modified-
gravity sector supports the geometry. Therefore these are matter-sector
energy-condition statements, not claims that the effective total source
has nonnegative null convergence.

## 4. Traversal bounds are unchanged to the shown precision

The same continuous rational envelopes give a dimensionless traveler
curvature coefficient below 6 for conserved energy E<=1. At b=2e9 m the
2m differential-acceleration upper bound is

    0.26962655 m/s² = 0.02749426 g.

The endpoint issue remains explicit. Static stations at 10b would require
about 11865.5g of support acceleration. Using stations at 2000b gives an
illustrative kinematic comparison:

| Quantity | Value |
|---|---:|
| Static-station proper acceleration | 0.286434g |
| Rest-to-rest geodesic proper time | 30.683405 days |
| Same trip in asymptotic time | 30.694940 days |
| Metric light travel time | 7.427584 hours |
| Maximum traveler Lorentz factor | 1.593162 |
| Counter-propagating single-photon energy factor | 4.514612 |

No station, capture, propulsion or radiation-environment design is supplied
by these geodesic calculations. A bound on geometric tides is not a
human-safety certificate. The high-precision quadratures compare two
working precisions; they are not interval quadratures.

## 5. Physical-energy status of the coherent candidate

The unaugmented base still has a negative physical configuration direction
under the ORIGINAL lapse constraint, with free regular even throat data:

    E_min/integral R²v² dell=-1.06977444503... .

It is therefore not a stable replacement by itself. The current candidate
adds the lapse-independent intrinsic square documented in
BACKGROUND_INVISIBLE_CURVATURE_SQUARE.md:

    Delta S=-integral sqrt(gamma) sigma F b^6 chi(N)
        [R_ijR^ij-Q_intrinsic(R3)]².

Q_intrinsic is matched to the fixed intrinsic curvature curve, using the
inverse x(R3), not x(N). The switch chi is 1 on seed x>=0.1 and smoothly 0
on x<=0.05. Thus the new term vanishes to first order on the background,
leaves its linear lapse constraint unchanged, and adds a nonnegative
physical configuration square on exactly the same initial-data space.
It also vanishes in an open neighborhood of the flat lapse, preserving
the weak-field Taylor germ. A separate kinetic completion is required.

For this Q=10^-60 base, the existing nine-dimensional original-constraint
space has a numerical lifting threshold sigma=1.458753827138... . The
fixed candidate value sigma=8/5 is chosen once above that finite-space
threshold. With this exact fixed coefficient the minimum saved-space
energy is +0.06247037108385... F/b² per unit metric norm; the baseline was
-1.06977444503220... . The original-constraint integrated identity has a
relative residual of 2.89e-16. The same bounded physical test is recorded in
inverse/curvature_budget/PHYSICAL_BUDGET_EXACT_PENALTY_8_5.json. This does
not bound every continuum direction,
the entire asymptotic tail, or every nonspherical mode. It cannot support
"fully stable" wording until those remaining mathematical gates close.

## Reproducible records

* physical_budget_core.py — frozen exact base definition;
* PHYSICAL_BUDGET_CORE_STATIC_CHECKS.json — exact residuals and sign checks;
* check_physical_budget.py — joint budget, total energies and route bounds;
* PHYSICAL_BUDGET_CORE_PHYSICS.json — full numerical physical outputs;
* inverse/curvature_budget — independent original-constraint witness and
  bounded intrinsic-square evaluation.

Earlier Q=10^-24 physical-load records remain historical results of their
own frozen actions. They are not the current field-budget numbers.
