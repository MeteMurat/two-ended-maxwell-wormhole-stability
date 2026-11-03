# Fixed R16: all-angular physical polar graph and Schur theorem

This is a continuum static graph theorem with exact polynomial certificates.
It does not assert full global physical stability. The ell2-even free physical
trace, monopole physical scalar, actual canonical boundary domain, and global
reconstruction must be checked separately against the current master record.
No action, background, asymptotic charge sector or model parameter changed.
The convention is Q=quadratic energy coefficient, not the literal doubled Hessian.

## Variables and domain

F=b=1, q²=10^-60; L=ell(ell+1), x=1/R=1-z²,
alpha=dz/dr=x²sqrt(P)/2. Use the proper polar TT realization:
metric perturbation 2ζγ+TT(A), lapse n=-ζ+v. The normalized TT coordinates are
T_rr=2AY, T_rA=c D_A Y, T_AB=2R²[-AΩY/2+D Y_AB],
c=2R²(A_r+3kA)/L, C=c/(2R),
D=(c_r+2kc-A)/(L-2).
Start with smooth compact proper-gauge data of each radial parity, then close
in the proved positive graph norm. No end charge is set tozero.

## Exact graph positivity for every ell>=2

The graph is G(ζ,A)=Q(ζ,A,n=-ζ). For ell2..9,

G >= (1/2000)[Grefζ(noC2)+R_TT] + original_joint_C2_square,

where R_TT=int[R²Phi|gradTT|²+Phi||TT||²]dr and
||TT||²=3A²/2+2LC²+L(L-2)D²/2. The whole joint C2 square was dropped in each
seven-jet matrix certificate and is restored with its full coefficient1.
Degree42 exact Bernstein matrices are PSD by integer fraction-free
Bareiss/LDL, with exact zero-row handling. Smooth switch sigma is bounded
outward at interval endpoints and the matrix is affine in sigma.

The polynomial flux is boundary safe for both radial parities: every lower-jet
pair has odd total throat parity. Highest-jet indices are absent from the flux.
The scalar canonicalization uses an independent boundary-safe integration by
parts. The independent reviewer checked the candidate/source hashes,
Bernstein conversion, subdivisions, congruence and all15 fluxpair parities.

For every real L>=110, the corrected analytic certificate proves

G >= (1/100)Gcoreζ +(1/10)int R²Phi|gradTT|²dr
     +(391/30)int||TT||²dr + all_original_joint_penalty_squares,

Gcoreζ=int[16R²w ζ_rr² +g_L ζ_r² +m_L ζ²]dr.
The stored g_L ALREADY includes R²; it must not be multiplied by R² again.
The proof uses19 exact scalar rational Bernstein tests, an exact normalized
angular3x3 matrix, and L-4-2sqrt(4L-2)>=L/2 for L>=110.
All joint C1,C2,J squares are dropped as whole nonnegative squares, then restored.

A second exact certificate recovers the complete conformal reference uniformly:

Grefζ(fullC2)+R_TT <=10^10 G, for every real L>=110.

Here Grefζ(noC2)<=10^8Gcore, C2TT<=10^6R_TT, and
C2ζ=C2joint-C2TT. The sigma=0 region x<=1/20 and sigma<=1 interior are treated
separately because eta~x^-4; it is invalid to discard that cutoff globally.
This proves uniform lower coercivity; upper source continuity is a separate
reconstruction statement and must not be inferred merely from this lower bound.

## Physical Schur implication and the ell2-even exception

Write Q=G+2R(ζ,A;v)-P_L[v], including the Maxwell physical coordinate when present.
For L>=12 the full free-throat P_L is positive. Therefore, for every fixed
physical A (and Maxwell field),

Ephys(A,psi)=min_ζ max_v Q(ζ,A,psi;v) >= min_ζ Q(ζ,A,psi;v=0).

The graph lower bound and small-q Maxwell Young estimate imply a nonnegative
and coercive physical static potential for ell>=3, both radial parities.
For L6 odd parity the same argument uses the positive zero-throat P_L and closes
that physical sector. For ell2 EVEN, v(0) remains a free scalar with the opposite
sign: it cannot be discarded. The graph theorem alone does NOT prove that
physical sector; a separate retained-trace Schur certificate is required.

The uniform Maxwell estimate uses M_L=(L/2)int N(psi_r²+L psi²/R²)dr and
Qmix=q L int{[-(N+1)ζ+2NA]psi/R²+N c psi_r/R²}dr.
With N>=627/1000, N<=1, Phi>=3/5 and R>=1, Cauchy-Schwarz gives
|Qmix|<=|q|sqrt(M_L)[a sqrt(Gzeta)+b sqrt(R_TT)], a²+b²<100.
For an explicit rational overbound, a²=8/Nmin<13 and
b=(4/sqrt(3)+2)/sqrt(Phimin), so b²<100/3 and a²+b²<100.
The additional exact1leaf certificate physical_tt_Phi_upper_certificate.json
proves Phi<=2. Hence the highL graph and each finite certificate control this
same mass reference with c=1/2000. The graph-specific Young inequality is

|Qmix| <= Qgraph/2 +10^-55 M_L,
Qgraph_total >= Qgraph/2 +(1-10^-55)M_L.

Thus half the ACTUAL graph remains available for full reference recovery;
the highL full-reference constant is1/(2*10^10), with the displayed positive
Maxwell coefficient. This is an analytic uniform-in-L small-coupling
bound, not a floating-point tiny eigenvalue claim.

## Independent formula audit

The generic TT/conformal graph density was independently derived in the frozen
exponential metric normalization, including all f,w,h,magnetic cross terms.
The nonzero-c angular lapse contribution is present in the graph after IBP.
An old test A=x³ has c=0 and cannot alone verify that term. Nine extra full frozen
RW comparisons A=x²,x4,zx³ at L6,12,110 gave integrated differences below4.1e-15
as formula diagnostics; the exact analytic generic identity and exact positivity
certificates are the proof inputs.

## Internal reproducibility and provenance

Machine-readable theorem/certificate metadata and SHA256 values are in
PHYSICAL_POLAR_ALL_L_GRAPH_SUMMARY.json. Finite exact certs are under
physical_ell1_tt_exact_work/L*_JOINT_GRAPH_CERTIFICATE.json. The corrected
high-L proofs are high_l_analytic_proof.md, high_l_analytic_audit.md and
high_l_full_reference_proof.md; certificates have matching filenames.

The exact positive local L6 metric used for the remaining even trace is exported
in physical_ell1_tt_exact_work/L6_POSITIVE_GRAPH_METRIC.pkl, by
physical_tt_positive_metric.py. Its whole jointC2 square is omitted and must
be restored separately. Exact sigma0/sigma1 inverse branches are built by
physical_tt_build_positive_inverse.py. These are internal proof intermediates.
