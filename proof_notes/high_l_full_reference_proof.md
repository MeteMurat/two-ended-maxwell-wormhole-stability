# Uniform full conformal graph reference, L≥110

The new exact certificate `high_l_full_reference_certificate.json` extends the
positive physical graph theorem without changing it. Ten scalar Bernstein
tests certify

    Gref_zeta_full + R_TT <= 10^10 Qgraph,

uniformly for every real L≥110. Here

    R_TT = integral [R²Phi |gradTT|² + Phi normTT] dr,
    Gref_zeta_full = integral [16R²w zeta_rr²+R²f zeta_r²+zeta²
             +R²c1 C1zeta²+R²c2 C2zeta²+R²cJ scalar_zeta²] dr,
    scalar_zeta=(4L/R²−2S)zeta−8k zeta_r−4zeta_rr.

As everywhere in this calculation, stored g_L is already the coefficient of
zeta_r², with no additional R² factor.

## Lower derivatives and C1/J references

The exact tests first show g_110 x²≥f globally. Since g_L increases with L,
and m_L≥1 by the prior theorem, the reference without penalties is bounded
by Gcore. The penalties require the actual switch: sigma=0 for x≤1/20.
The unswitched eta is unbounded at x=0, so simply replacing sigma by one over
the whole interval would be invalid. On x≥1/20, sigma≤1 is valid. All
inside-only scalar checks use the exact substitution x=(1+19t)/20,
0≤t≤1, and their denominators have nonnegative polynomial coefficients.

Write E=2tau−Qs and dric=rho−tau. Then

    C1zeta=a2 zeta_rr+a1 zeta_r+a0 zeta,
    a2=−4dric−4E,
    a1=k(−4dric−8E),
    a0=2dric(Lx²−2rho)+E(4Lx²−2S).

Using (u+v+w)²≤3(u²+v²+w²), c1≤8/5 and cJ≤eta gives diagonal reference
coefficient upper bounds

    E2=16w/x²+(24/5)a2²/x²+48eta/x²,
    E1=f/x²+(24/5)a1²/x²+192eta B,
    E0=1+(24/5)a0²/x²+3eta(4Lx²−2S)²/x².

The exact inside checks certify

    E2≤10^8(16w/x²), E1≤10^8 g_L, E0≤10^8 m_L.

For E0 the difference is quadratic in T=L−110, and all three coefficient
functions have nonnegative exact Bernstein numerators. For E1 the left side
is L-independent and g_L increases; for E2 both sides are L-independent.
Thus

    Gref_zeta_withoutC2 ≤10^8 Gcore.

## Recovering the third derivative C2 reference

The TT contribution contains no L dependence once expressed in A,A_r:

    C2TT=b0 A+b1 A_r,
    b0=−4x^4 B S_x dric_x−2x^4 B S_x²+2Zs dric,
    b1²=16x^4 B S_x² dric²,
    Zs=(x^4 B S_x²)_x/S_x.

The square inequality yields

    integral R² sigma C2TT²/1000 dr
       ≤integral [b0² A²/(500x²)+b1² A_r²/(500x²)] dr.

Two exact scalar checks certify

    b0²/(500x²) ≤(3/2)10^6 Phi,
    b1²/500 ≤(3/2)10^6 Phi.

Because normTT≥3A²/2 and |gradTT|²≥3A_r²/2, this gives the uniform bound

    integral R²c2 C2TT² dr ≤10^6 R_TT.

The actual graph retains the entire joint square

    J2=integral R²sigma(C2zeta+C2TT)²/1000 dr.

Therefore the triangle inequality in the weighted square gives

    integral R²c2 C2zeta² dr ≤2J2+2*10^6 R_TT.

Finally Phi≤2 is certified exactly. The positive high-L graph theorem,
restoring J2 with coefficient one, consequently gives

    Qgraph≥(Gcore+R_TT)/100+J2.

Combining the reference inequalities gives

    Gref_zeta_full+R_TT
       ≤10^8 Gcore+2000001 R_TT+2J2
       ≤10^10 Qgraph.

The constant is intentionally broad and independent of L. It establishes the
needed norm comparison, including the conformal third derivative, rather
than an optimized spectral gap. It does not assert a positive spectral gap
in the massless physical kinetic Hilbert space.

The proof is on the existing smooth full-bridge parity cores and extends by
quadratic form closure. No new throat condition or restriction on asymptotic
ADM charges is imposed. Maxwell coupling and the lapse minmax theorem are
combined separately with this positive graph estimate.
