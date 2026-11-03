# Exact Maxwell extension of the ell=2 even unit-trace certificate

Internal independent derivation. Frozen R16, L=6, q²=10^-60. This is a conditional variational lemma; the numerical values mentioned by other workers are not certified here. All energies and integrals must consistently be either half-bridge or full-bridge quantities. The displayed z integral is the half-bridge convention used by the current Arb trial.

Write n=v-zeta, v=t*l+w, w(0)=0, with l(0)=1. Let u=(zeta,A,psi). For fixed v, the Hessian in u is exactly the positive joint graph at n=-zeta. The already established graviton--Maxwell graph estimate gives

    G_EM[u] >= G_grav[zeta,A]/2 + M[psi]/2,
    M[psi]=(L/2) integral N(psi_r²+L psi²/R²)dr.

The zero-trace lapse block is -P0[w], with P0 positive. Define the unit-trace scalar

    F_EM = inf_u sup_(w(0)=0) Q(u,t=1,w).

Take any frozen regular trial u0=(zeta0,A0,0), v0 with v0(0)=1. For all u, supremum over w is at least Q(u,v0). Therefore

    F_EM >= inf_u Q(u,v0)
         = Qtrial - ||r||_(G_EM*)²,

where r(delta u)=B((u0,v0),delta u) is the polarization residual at fixed v. No lapse residual estimate is needed: v0 is a trial in the maximized variable, not a claimed exact lapse solution.

Separate r=r_grav+r_psi. Operator monotonicity for the positive graph lower bound gives

    ||r||_(G_EM*)² <= 2 ||r_grav||_(G_grav*)²
                           + 2 ||r_psi||_(M*)².

The gravitational residual has exactly the same value as in the pure gravitational unit-trace certificate, because psi0=0 and all q² frozen metric/lapse terms were already retained in that certificate. The Maxwell graph offdiagonal affects the inverse bound, accounted for by the factor two.

## Maxwell residual and its continuum dual bound

For c=2R²/L(A_r+3kA), put

    W=n-N*zeta+2N*A.

The full TT/conformal--Maxwell energy cross is

    Qmix=qL integral [W psi/R² + N c psi_r/R²]dr.

Consequently its POLARIZATION residual at psi0=0 is

    r_psi[psi]=(qL/2) integral [W psi/R² + N c psi_r/R²]dr.

The factor one half is required because Qmix=2Bcross. Weighted Cauchy--Schwarz against the mass and derivative pieces of M gives, for arbitrary Maxwell-form test fields,

    ||r_psi||_(M*)² <= (q²/2) integral [W²/(N R²)+L N c²/R⁴]dr.

Indeed the source coefficient squares divided by their M weights are

    (qL W/(2R²))² / (L²N/(2R²)) = q² W²/(2N R²),
    (qL N c/(2R²))² / (LN/2)     = q² L N c²/(2R⁴).

With x=1-z² and dr/dz=2/(x² sqrt(P)), the half-bridge bound is exactly

    I_psi=q² integral_0^1 [W²/N + L N x² c²]/sqrt(P) dz.

This integrand is nonnegative, contains only the frozen trial fields, and has no unknown Maxwell solution. The derivative coupling through c is included. q² is its exact frozen rational value, not a floating-point tiny-eigenvalue approximation.

Thus the sufficient exact scalar criterion is

    F_EM >= Qtrial - 2 I_grav - 2 I_psi > 0.

An Arb certificate of this inequality is a continuous theorem for every physical Maxwell source, not only psi=0. It is enough to integrate or bound I_psi jointly with the existing rational trial; no independent arbitrary-source search is required. A positive lower bound greater than 15 would preserve a strong quantitative margin.

## Why this closes the actual physical Schur sign

After eliminating the zero-trace lapse by its concave maximum, eliminate zeta by its positive minimum. The remaining form on (A,psi,t) has positive t=0 block T_phys and auxiliary unit-trace coefficient F_aux>0, already proved in the scalar auxiliary theorem. Its full trace Schur scalar after minimizing (A,psi) is F_EM. If F_EM>0, the augmented form is strictly positive. Eliminating the remaining auxiliary t by its stationary minimum therefore leaves a strictly positive physical form on (A,psi). Equivalently its loss against T_phys is a rank-one correction with coercivity factor F_EM/F_aux>0.

All operators here are on the actual kinetic/form domains established in global_evolution_structural_closure.md. The auxiliary source is bounded from the physical kinetic Hilbert space into its auxiliary graph dual, so the resulting physical form is closed and semibounded. Once the exact inequality above is supplied, it is nonnegative and has no additional physical zero mode. The complete global weak energy/orbital evolution theorem then follows, retaining the finite charged neutral end pairs.

## Conservative explicit finite-mode coercivity

The existing exact scalar bounds |mt|<=H, 0<h<=H and 6<r0<=H with H=10^6 apply to the L=6 lapse form. Take l=x². On the full bridge,

    Dn[l]=2 integral_0^1 h sqrt(B)(2x)² dx <=8H/3,
    integral_0^1 dx/sqrt(B) on both ends <=4.

There is no use of the false pointwise bound x² sqrt(P)<=1. The actual proved B<=1 is sufficient for the first inequality.

Write V=mt-sigma r0/2+6h/x² and m=(1-sigma/2)r0+6h/x²>=3. The ground-state identity gives both P0>=Dn/32 and P0>=integral m w² dx/sqrt(B). Thus

    |P[l]|<33H,
    integral V² l²/(m sqrt(B)) dx on both ends <=149H²,
    ||P[l,.]||_(P0*)² <=64Dn[l]+298H² <299H².

The auxiliary scalar F_aux is at most the value obtained by fixing zeta=0 and maximizing the zero-trace lapse, namely

    F_aux <= ||P[l,.]||_(P0*)²-P[l] <10^16.

The loose 10^16 bound is valid in either consistently normalized half or full convention. If the joint Maxwell scalar certificate establishes F_EM>=10, the rank-one physical Schur inequality yields

    E_phys >= (F_EM/F_aux) T_phys >=10^-15 T_phys.

The zero-trace base obeys T_phys>=(TTref+M)/4000 from the positive joint graph. Hence a safe explicit continuous bound is

    E_phys >=10^-20 (TTref+M).

This number is deliberately conservative and is not a fitted eigenvalue. Its role is to make the finite exceptional-mode reconstruction estimate explicit. The sign criterion itself only requires F_EM>0.
