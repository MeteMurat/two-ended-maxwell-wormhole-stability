# Fixed R16 monopole: quotient, continuum scalar and canonical energy

All forms use the fixed R16 action and background, F=b=1 as units, and
Q=B(y,y) as the quadratic energy coefficient. The literal Hessian is2B.
The magnetic flux remains q_m²=10^-60 on its fixed bundle. Neither ADM mass nor
any canonical momentum/charge is set to zero.

## Proper spherical gauge and the physical coordinate

For metric amplitudes a=ζ+s, b_metric=ζ-s/2, a radial spatial generator ξ gives

    a_g=ξ_r, b_g=kξ, n_g=N_r ξ,
    s_g=(2/3)(ξ_r-kξ),
    I[s]=integral_full s/R dr,
    I[s_g]=(2/3)[ξ/R]_-infinity^+infinity.

Thus I vanishes on proper spherical gauge. Conversely, after subtracting
I[s] times one smooth representative s* with I[s*]=1, the explicit integral
ξ=(3/2)R integral_-infinity^r (s-I[s]s*)/R dr reconstructs that kernel as
proper gauge. For a1/R tail ξ may approach finite constants but ξ/R tends to
zero, its canonical surface pairing vanishes, and its radial ADM coefficient
Aa is unchanged. This retains finite mass tails without adding a spurious
independent physical mass coordinate.

The actual spherical constrained momentum space has orthonormal eigenvalues
(p,-p/2,-p/2) and p=C/R³, since p_r+3kp=0. The symplectic pairing is3C I.
Consequently Π=3C and

    H_kin=(K0/2)Π²,
    K0=(1/3)integral_full N/(A_c R⁴)dr >0.

A raw s~1/R tail is not in the ambient metric L² norm, but its I is finite and
it is a bounded functional on THIS constrained momentum space. Compact cutoffs
converge in that physical dual. The homogeneous auxiliary form domain includes
ζ,n~1/R. A second independent constrained mass branch at a fixed physical source
would therefore be an auxiliary kernel vector; it is excluded by the proved
inverse, rather than by an imposed zero-mass boundary condition.

The mixed-form extension is justified by the exact curvature integration by
parts in monopole_physical_mixed_form.py. Its positive reference contains
(a²+b_metric²+n²), R² f b_metric,r², R² h n_r² and the original curvature and
invariant-square terms. The resulting bilinear form is bounded; I is continuous;
weighted Hardy controls the lapse. The compact-source Schur identity therefore
extends to this full mixed closure, including finite ADM tails.

## Auxiliary graphs and the retained even trace

Odd monopole auxiliary data use the bounded profile n=-ζ/(1+h) and its exact
1/20 graph bound. The zero-throat lapse block satisfies P>=Dn/32. The even
monopole graph n=-ζ is positive with the natural free metric throat value;
its exact regular flux certificate gives G>=Gref/20 and retains the original
C2 square with coefficient1. These statements use the natural parity domains.

In the even calculation retain t=(ζ+n)(0) and the source amplitude u multiplying
s=x³. Eliminate the remaining ζ variables and zero-trace lapse variables by the
positive-graph/negative-lapse Hilbert saddle construction. Call its half-bridge
quadratic form K(t,u). The exact positive local metric after the certified
zero-boundary flux represents G_without_C2 ITSELF; its dual correction therefore
does not lose an unnecessary factor20. The joint C2 square is restored by
rank-one completion. Every trial field and Hermite flux is an exact dyadic or
rational polynomial; their numerical selection does not establish sign.

For every (t,u), the fixed variational trial and rigorously bounded residual give

    K(t,u) >= a*t² -2*b*abs(t*u) +d*u²,

where a,d>0, b>=0 and ad>b². This is an ABSOLUTE-CROSS COMPARISON; it is not a
signed Loewner lower bound on the actual2x2 response matrix. Minimizing over t
therefore gives at least (d-b²/a)u². The certified values are approximately

    a=1.755585189, b=0.0808734078, d=2.554393723,
    d-b²/a=2.55066818.

Only exact rational interval endpoints enter these inequalities. The current
certificate uses1762 accepted cells at85 decimal digits, exact interval coverage,
and midpoint Taylor degree7 with eighth-order remainder h⁹/2304. All smooth
switch derivatives through17 are enclosed. The coefficient transformations and
all inverse identities are exact rational polynomial identities.

## Correct full-bridge normalization and positive kappa

Define the physical coefficient by

    Q_full=(κ0/2) I_full².

This differs by a factor2 from the older R19 convention Q_full/I_full². That
old convention is not used in this proof. For the half-bridge K above,

    κ0 >=4(d-b²/a)/I_full[x³]².

Since dr/dz=2/(x²sqrt(P)), x=1-z² and P>=1,

    I_full[x³]=4 integral_0^1 (1-z²)²/sqrt(P) dz <=32/15,
    κ0 >=(225/256)(d-b²/a)>2.24179820548>2.

The exact rational value is recorded in EVEN_MONOPOLE_MINMAX_CERTIFICATE.json
and recomputed by the final gate. No finite Galerkin eigenvalue is accepted as
a continuum sign proof. Positivity also closes the even free auxiliary trace.
The physical monopole is therefore the positive canonical oscillator

    H_mono=(K0/2)Π²+(κ0/2)I².

## Boundary time energy and the ADM relation

The endpoint force identity κ0 I=-6F(Aa+An), whenever classical tail coefficients
exist, is not a conserved Hamiltonian surface charge. The actual differentiable
time Hamiltonian contains the ADM term and, on the lapse constraint, the surface
-2 integral N h partial_nu N PLUS the nonhomogeneous volume terms

    (Nf_N-f)S +(w-Nw_N)S² +(h+Nh_N)|DN|² +U-NU_N
       +Pen-N Pen_N +K_g-N K_g,N.

In particular Pen_N can have a nonzero first variation even though Pen starts
quadratically on the background. The exact identity and asymptotic flux are
checked independently in physical_boundary_energy_independent.py and explained
in global_evolution_boundary_mass_audit.md. The conserved linear perturbation
energy is the quadratic H2=K2+Qred. Oscillation of I is compatible with changing
geometric mass coefficients; mass tails have not been frozen or discarded.

This is a global LINEAR energy theorem for this sector. It makes no nonlinear,
pointwise decay or fixed-frame uniform displacement claim.
