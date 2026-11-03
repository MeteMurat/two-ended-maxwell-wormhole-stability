# Fixed R16, L=6 even physical trace: completed variational proof

All forms below are the frozen quadratic energy coefficient Q=B(y,y), not twice
that coefficient. F=b=1 is a unit normalization only; q_m²=10^-60 is unchanged.

Use the proper polar TT coordinate A, conformal metric ζ, physical Maxwell ψ,
and v=n+ζ. Let u=(ζ,A,ψ), and fix the even throat trace t=v(0). The zero-trace
lapse subspace is H1 with zero proper-r throat trace. Its quadratic block is
−P_D, with exact P_D>=Dn/32. The graph v=0 is Gfull[u]. Existing exact TT and
Maxwell comparison theorems give Gfull>=Ggrav/2+M/2.

At t=1 define Γ=min_u sup_(w: w(0)=0) Q(u,v_trial+w), where v_trial(0)=1.
The positive graph and negative zero-trace lapse blocks justify the saddle
realization; Γ is the remaining scalar after their elimination. For ANY fixed
trial u_trial and v_trial with unit trace,

Γ >= inf_u Q(u,v_trial)
  = Qtrial − ||B(trial,δu)||²_(Gfull)*
  >= Qtrial − 2 Igrav − 2 IMaxwell.

The six exact dyadic cubic-Hermite fluxes in SCALAR_LOWER_TRIAL_FULL_DUAL.json
represent the gravitation residual with physical derivative features
(ζ,ζ_z,ζ_zz,A,A_z,A_zz,A_zzz), plus the weighted ζ''' feature z ζ_zzz.
The exact positive local 7×7 matrix integrates to Ggrav without its entire joint
C2 square: it includes the already certified boundary-safe canonicalization and
fixed rational flux. The joint C2 vector is restored by rank-one completion.
Pointwise Cauchy-Schwarz therefore bounds the residual dual by the integral
computed as Igrav. Beyond z=499/500 the compact higher-derivative fluxes vanish
and the exact 1/2000 reference bound gives the exterior dual estimate.

θζ(0)=θA(0)=0, λA(0)=0, κ boundary values are unrestricted because test first
normal derivatives vanish by even parity. The original force F3ζ(0)=F3A(0)=0
for this fixed trial, so integrating the original highest jets to first jets
has no omitted free second-derivative boundary trace. A is a fully even
polynomial, while ζ may contain the allowed z³ half-line term; lapse H1 cusp
traces are retained. No extra boundary condition is imposed on all physical
fields.

The corrected free-v TT coupling contains the angular lapse-gradient term
2 L h N' c v, c=2R²/L(A'+3kA). After one boundary-safe integration by parts the
complete h contribution is R²[-4h(N''−kN')−2h_N N'^2] A v. It was independently
checked against the frozen full RW action with A=x², nonzero c, including
n_RW=n+N'α and ψ_RW=q_m d.

For L=6 the independent Maxwell residual bound is

IMaxwell = q_m² ∫ x⁴/sqrt(P) [ WW²/N +(2/3)N CC² ] dz,
WW=p_n−N p_ζ+2N p_A, CC=T_(A,1)+3z sqrt(P)p_A,

where (ζ,n,A)=x²(p_ζ,p_n,p_A), A_r=x³ T_(A,1).

The certifier encloses every integral by Arb at 85 decimal digits: midpoint
Taylor degree 7, even moments 0,2,4,6, and the exact eighth-order remainder
h^9/2304 times a uniform bound on the eighth Taylor coefficient. Smooth-switch
Cauchy derivatives through order 17 cover cells at both flat endpoints. Every
trial and flux coefficient is exact rational/dyadic; least-squares choices are
not sign evidence.

The completed 85-digit Arb certificate covers [0,1] with 2346 disjoint cells
(8272 evaluations, maximum bisection depth 13). Exact rational aggregation gives
F_EM >= 15.263180185909... > 61/4. The enclosed lower-bound expression lies in
[15.26318018591, 15.268638082523]; its upper endpoint is NOT an upper bound for
the actual F_EM. All five selected chunks use graph/energy/Maxwell integral
radius tolerance .01 per unit length. The two coarser alternative workers were
stopped and do not enter the certificate.

Therefore K(u,t)=sup_w Q is
positive on all u,t because K(u,0)>=Gfull[u] and its remaining scalar Γ is
positive. Eliminating the known auxiliary conformal/trace variables therefore
gives a positive physical reduced form on (A,ψ), for every azimuthal mode of
ell=2 and the full even radial form closure. A full bridge multiplies all terms
by two and leaves the sign unchanged. This is one sector of global linear
energy stability; no nonlinear or decay claim is implied.
