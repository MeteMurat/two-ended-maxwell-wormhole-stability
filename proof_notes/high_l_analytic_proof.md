# Fixed R16: physical polar TT/conformal graph for all L≥110

This is a static potential graph theorem, not the full global evolution theorem.
The action and background are unchanged. All exact rational coefficients include
Qm²=10^-60. The 19 scalar Bernstein checks in
`high_l_analytic_certificate.json` and the independent symbolic identities in
`high_l_analytic_audit.json` certify the following statement.

Let L=ell(ell+1)≥110, h=2ζγ+TT(A), n=−ζ, and

    C=R/L (A_r+3kA),
    D=[2R²/L (A_rr+7kA_r+(9k²−3rho/2)A)−A]/(L−2),
    normTT=3A²/2+2LC²+[L(L−2)/2]D².

On either smooth radial parity core, and then by quadratic form closure,

    Qgraph ≥ (1/100)Gcore[ζ]
             +(1/10)∫R²Phi |∇TT|² dr
             +(391/30)∫normTT dr,

where

    Gcore=∫[16R²w ζ_rr²+g_L ζ_r²+m_L ζ²]dr,
    Phi=f−2wS≥3/5,     m_L≥1.

Important convention: stored g_L is already the coefficient of ζ_r² in the
radial density including volume R². It must NOT receive another factor R².
The initial diagnostic with that extra factor was withdrawn; the current exact
certificate uses the corrected cross cost and passed again.

The ENTIRE joint C1²,C2²,J² squares are dropped before the estimate. They remain
nonnegative in the actual action and can be restored with coefficient one.
There is no use of a truncated Galerkin eigenvalue.

## Angular TT bound

Write κ=Rk, J=L(L−2)/2 and normalize independent TT components by
(√(3/2)A, √(2L)C, √J D). The angular part of R²|∇TT|² has matrix

    diag(L+6κ²,L−1+5κ²,L−4+2κ²)

with offdiagonals −2√(3L)κ and −2√(L−2)κ. Its offdiagonal part has eigenvalues
0 and ±2|κ|√(4L−2). Exact Bernstein checks establish 0≤κ²=B≤1. Therefore

    R²|∇TT|² ≥ angular ≥ [L−4−2√(4L−2)]normTT ≥ (L/2)normTT.

The last inequality holds for every L≥110: setting T=L−110 gives
(L/2−4)²−4(4L−2)=T²/4+35T+849≥0, and L/2−4>0.

## Exact scalar bounds

The canonical conformal coefficients are

    g_L=g_110+32wT,
    m_L=m_110+[Dangular+32w(110−2)x²]T+16wx²T².

Each coefficient of g_L x² and m_L is nonnegative on [0,1] by exact scalar
Bernstein arithmetic; m_110−1 is positive as well. Denominators have
nonnegative coefficients and are positive for x>0; only the explicit outer
x powers may vanish at the compactified endpoint.

Let dric=rho−tau, and let Vmix be exactly the coefficient in
`physical_ell1_TT_joint_graph.py`. The nonpenalty mixed term is

    A (a2 ζ_rr+a1 ζ_r+a0 ζ),
    a2=16R²w dric,
    a1=32R²w dric k,
    a0=R²Vmix−16w dric L.

Young's inequality retaining 1/100 of Gcore gives the adverse coefficient

    Ccross=[a2²/(16R²w)+a1²/g_L+a0²/m_L]/(99/25)
           −4R²w dric² ≤10.

The subtracted term is the positive w(δR_TT)² term in the original TT core.
After multiplying the inequality by positive (99/25)g_Lm_L, it becomes

    [(198/5)−(4/25)w dric²/x²]g_Lm_L
       −1024w² dric² B m_L/x²−a0²g_L ≥0.

This is cubic in T. Every one of its four exact rational coefficient
functions has a nonnegative numerator Bernstein expansion on the whole [0,1]
(one interval each, degrees45,36,25,16). This is uniform in all real T≥0.

The remaining TT curvature/lapse terms cost at most 10 normTT. The certified
upper bound is

    Ccurv=Phi[2tau−rho−(8/3)dric]/x²
          +(4/3)h x² B N_x² ≤10.

This uses 2tau−rho≥0, dric≤0 and Srr=A²+LC²≤(2/3)normTT, all with exact
coefficient signs. The nonnegative N Qm² term is dropped. Exact h≥0, N≥0,
w/x²>0 are separately checked.

Retain one tenth of the TT gradient term. The other nine tenths, the angular
bound, and Phi≥3/5 give

    (9/10)(3/5)(L/2)−10−(2/3)10 ≥391/30>0.

This proves the displayed uniform graph estimate.

## Boundary/domain scope

The conformal canonicalization uses the existing exact R16 g_L,m_L identity,
not new boundary conditions. Its raw mixed derivative flux is
b ζ_r²/2+c ζ_r ζ+(e−c_r)ζ²/2. At the throat, b,e,c_r carry an odd background
factor and vanish. The remaining ζ_r ζ vanishes for either smooth even or
smooth odd scalar parity. At the asymptotic ends it vanishes on the compact
core; extension uses the closed energy form. The TT weighted curvature
identity is interpreted on the complete smooth two-ended bridge. No ADM
charge is fixed to zero by this estimate.

The theorem gives high-angular static graph positivity. Full physical Schur
positivity still uses the lapse minmax theorem, and global reconstruction /
canonical evolution require their actual domains. In the low ell2-even sector,
a separate free-throat physical scalar still needs its own proof.
