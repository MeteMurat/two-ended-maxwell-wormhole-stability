# Global linear energy and orbital stability of the fixed R16 bridge

29 October 2026. Unified theorem and proof on the actual constrained finite-energy phase space. All physical static signs and the required auxiliary inverse, gauge, domain, reconstruction and evolution statements cited below are now supplied. This document concerns the unchanged R16 action and its frozen bridge, not a tuned or enlarged model.

## 1. Model and conventions

The spatial manifold is the complete smooth two-ended bridge Sigma=R times S², with

    gamma_bar=dr²+R(r)² dOmega²,  r in R,
    R>=b>0,  R'²=(1-x)P(x),  x=b/R,
    P=1+x/2+d2 x²,  0<d2<1/2.

The frozen lapse is even, positive and asymptotically one, with 627/1000<N<=1. The magnetic background has q_m²/(F b²)=10^-60. The asymptotic lapse-gradient parameter is a_flat=10^-8. The physical b=2*10^9 m is unchanged. F=b=1 below is only a unit normalization.

The gravitational action is

    S_g=integral dt d³x sqrt(gamma) [
       N A_c(N)(K_ij K^ij-K²/3)
       +f(N) Rsc-w(N) Rsc²+h(N)|DN|²-U(N)
       -c1 C1²-c2 C2²-cJ J²],

with the normal Maxwell action -1/4 integral sqrt(-g4) F_munu F^munu. Here Rsc is the live spatial scalar curvature, not the area radius R. The kinetic coefficient is A_c=Phi_bar(N)/N, Phi_bar=f-2w Sbar with Sbar the frozen curvature profile as a function of lapse. The functions f,w,h,U,c1,c2,cJ and the extensions in C1,C2,J are exactly those of the frozen sources. In particular f=FN; the kinetic degeneracy is lambda=1/3. No coefficient, source, charge, background or parameter has been modified to obtain the theorem.

For static perturbations Q is the quadratic energy coefficient, with polarization B and Q(y)=B(y,y). The literal Hessian is 2B. Thus the dynamical stiffness below represents 2Q in the actual kinetic metric. Confusing Q with twice Q would change frequency normalization, though not its sign; that confusion is avoided here.

L=ell(ell+1), with scalar harmonics normalized by integral Y_lm² dOmega=1. Rotational invariance makes the statements valid for every m. Angular axial/polar parity and even/odd reflection in r are distinct. Both angular sectors and both radial reflection classes are included. The throat is an interior smooth surface, never an imposed external boundary.

## 2. Phase space and theorem

Let P be the Hilbert space of tracefree gravitational and Maxwell momenta with the frozen positive kinetic inner product normalized by ||p||_P²=2K2[p], satisfying the linear momentum and Maxwell Gauss constraints distributionally against all compact smooth tests. This is a closed subspace of the ambient weighted L2 momentum space. Its actual configuration kinetic dual is H=P*, with the dual norm; the kinetic Riesz map sends momentum p to velocity v and gives ||v||_H²=||p||_P², so K2=||v||_H²/2. Canonical pairing identifies smooth configurations modulo the closed zero-canonical-charge gauge directions. Charged end symmetries are retained. Componentwise decay of a generator is not a universal definition of proper gauge: in the spherical homogeneous extension a bounded radial generator can have zero canonical end pairing and is then proper.

The fixed-time asymptotic frame has leading lapse one, shift zero and Maxwell temporal potential zero at both ends, as for the frozen background. These fix the time/frame normalization and electric chemical potentials, not their conjugate charges. Perturbations are variations of connections on the same magnetic U(1) bundle. Consequently delta F=d(delta A) globally and the magnetic flux is fixed topologically. Electric flux is free.

First define the reduced potential form on the smooth regular constrained core, using the actual global lapse/trace inverses, proper spatial/Maxwell quotient and all retained finite end modes. Close it in H with its form graph. Its homogeneous extension is the completion of the radiative configuration space modulo the zero-potential kernel in the Q^(1/2) norm, with the finite neutral coordinates retained separately. Velocities remain in the actual kinetic Hilbert space. Equivalently the energy space is

    E = dot D(A^(1/2))_rad directsum H_velocity
          directsum N_position,

where A is the dynamical selfadjoint stiffness and N=ker A. The graph estimates below give a continuous reconstruction into local metric, Maxwell, lapse and curvature/invariant distributions. This defines the homogeneous extension independently of an unjustified global volume-L2 restriction on the configuration. In particular the allowed finite-ADM 1/R tails are included.

**Theorem.** On this phase space the full fixed-R16 constrained quadratic Hamiltonian is

    H2(q,v)=||v||_H²/2+Q_red[q]>=0.

The reduced form is densely defined, closed and nonnegative. Its dynamical representative A>=0 is selfadjoint. All angular multipoles, all m, both radial reflection classes, the throat and both complete asymptotic ends are included. All linear primary/secondary Dirac, spatial momentum and Maxwell Gauss constraints are satisfied by reconstruction and preserved by evolution.

The potential kernel N has exactly ten configuration directions, giving ten genuine finite canonical end pairs:

    six independent end translations;
    three relative end rotations;
    one relative U(1) Wilson coordinate with electric flux momentum.

Their momenta have strictly positive kinetic energy. No ADM linear momentum, angular momentum or electric flux is fixed to zero. Geometric ADM mass is not set to zero; its admissible constrained tails remain in the reconstructed fields.

For every admissible initial state there is a unique global weak finite-energy linear evolution. H2 is conserved for every time. The radiative quotient is stable in its energy norm, and the full system is linearly energy/orbitally stable modulo the exact neutral end symmetries. The neutral coordinates can drift linearly when their conserved momenta are nonzero. Uniform boundedness of these coordinates in a fixed frame is therefore not asserted. The theorem also does not assert nonlinear stability, decay, finite propagation, a uniform physical-volume L2 spectral gap or pointwise asymptotic limits for every weak state.

## 3. Actual Dirac and kinetic reduction

The static background has pi=E=0 and zero shift. The kinetic-conformal primary constraint is tr_gamma pi=0. Linear lapse/trace secondary constraints depend only on configuration variables: configuration or lapse dependence of a kinetic coefficient multiplies a quadratic momentum expression and first contributes cubically. Momentum and Gauss constraints are linear in momenta. Accordingly the quadratic Hamiltonian separates as K2+Q without an omitted pq or gyroscopic term.

Pulling back the canonical one-form after solving the conformal factor adds no trace term, because pi^ij gamma_ij=0. This remains true when the solved conformal factor is a nonlocal linear function of the physical variables. The auxiliary equations are not treated as extra physical propagating coordinates.

The frozen kinetic theorem gives

    K2=integral sqrt(gamma_bar)[(N/A_c)|p_TF|²+(N/2)|E_can|²]
       >=1/(100F) integral sqrt(gamma_bar)|p_TF|²
          +1/100 integral sqrt(gamma_bar)|E_can|².

These deliberately loose lower constants follow directly from the exact N>=627/1000 and Phi<=2F certificates, since N/A_c=N²/Phi and N/2>1/100. They do not import an unverified tighter historical constant. The upper bounds are finite as well. Every distributional momentum/Gauss test is continuous in this norm, so P is closed. A_c>=F follows from f=FN, w>=0 and Sbar<0. All relevant coefficient weights are bounded above and below on x in [0,1].

There is a uniformly q-regular identification with ordinary geometric TT metric and physical Maxwell coordinates. The ordinary TT complement is defined in an unweighted reference L2 metric; it is not incorrectly identified with the orthogonal complement of the variable A_c/N kinetic weight. Actual and reference quotient norms are uniformly equivalent.

For polar generators put dt/dr=1/R, u=RU, v=R² eta. Their conformal strain norm is

    K_L=integral R³[(2/3)(U_t+L eta/2)²
          +(L/2)(U+eta_t)²+L(L-2)eta²/2]dt.

For L>=6 its last term directly bounds the magnetic Maxwell gauge velocity. For L=2, (-d_t²+1)eta=X-T_t, where X=U_t+eta and T=U+eta_t. Its Green kernel is exp(-|t-s|)/2. Since |(log R)_t|<=1, weighted Young gives integral eta² dr<=12K_2. Therefore the Maxwell part of the spatial gauge map is bounded by epsilon times its gravitational strain, with epsilon²<=12q²/(Nmin F)<2*10^-59. No division by q is used.

The combined gauge range is thus the closed graph of a bounded map on the closed proper gravitational strain range. Its reference quotient norm is equivalent to TT plus Maxwell and hence to the actual constrained kinetic dual. In the axial sector the exact strain identity is

    K_ax=integral [(L/2)R⁴ f'²+L(L-2)R² f²/2]dr.

After the proper Maxwell compensation the magnetic gauge velocity is -qf'Y dr and its kinetic norm is at most q²/(2 A_c,min b²) times the gravitational norm. The L=2 proper completion is controlled by the weighted Hardy estimate; its missing finite relative-rotation channel is retained. The proper U(1) monopole gradient closure is precisely ker W, W[a]=integral a_r dr. Its orthogonal complement is the normalizable radial representative N/(C_E R²), where C_E=integral N/R²dr>0. Thus the electric flux pair is an actual Hilbert-space channel, not an appended formal variable.

## 4. Every auxiliary inverse is supplied on the natural two-ended domain

The scalar lapse/trace graph domain contains the allowed 1/R tails. Smooth full-line parity cores are closed in the actual weighted graph norms. Even lapse fields have a free H1 throat value; no derivative condition is imposed on them merely because a smooth representative would have zero odd derivative. Metric H2 parity supplies its genuine first-derivative matching. The C2 coefficient degeneracy at the throat is respected; no independent artificial zeta''(0) condition is added.

The exact zero-throat lapse theorem gives P_L>=Dn/32 for every L, and the full free-throat theorem gives P_L>=Dn/4 for L>=12. Positive auxiliary graph certificates, finite free-trace scalars and the monopole minmax certificate close every remaining mode. In particular:

* ell=1: the exact graph constant is 1/6 and its even free-trace scalar is greater than 47; the native Windows result independently reproduced that already closed theorem.
* ell=2: the same graph method and Arb continuum scalar give an auxiliary even free-trace value greater than 71.
* ell=3,...,9: exact graph and full-positive lapse estimates apply in both radial parities.
* ell>=10: the uniform high-angular auxiliary theorem applies.
* ell=0 odd: the balanced graph n=-zeta/(1+h/F), with exact constant 1/20, and zero-trace lapse theorem give the inverse.
* ell=0 even: the boundary-safe regular graph constant 1/20 and the exact monopole minmax matrix prove its remaining scalar positive simultaneously with the physical stiffness.

Each inverse is a bounded symmetric inverse from the natural auxiliary graph dual into that graph space. An extra constrained homogeneous 1/R mass branch would be a kernel vector in this very domain and is excluded by the proof; it is not removed by a fast-decay basis choice.

## 5. Physical static energy in every sector

### Spherical gravity and electric charge

The exact proper spherical quotient is

    I[s]=integral s/R dr,
    s_gauge=(2/3)(xi'-R'xi/R),
    I[s_gauge]=(2/3)[xi/R]_-infinity^+infinity.

Its tracefree constrained momentum is p=C/R³ and the canonical pairing is 3C delta I. Thus Pi=3C is retained, with positive kinetic term K0 Pi²/2, K0=(1/3)integral N/(A_c R⁴)dr>0. The complete physical potential is

    Q_0= kappa0 I²/2,
    kappa0>2.241798205>2.

The exact rational monopole certificate uses 1762 disjoint Arb cells, 5948 evaluations, 85 decimal digits and depth at most 13. Its lower matrix, determinant and Schur sign are rational endpoint calculations. The normalization is Q_full=kappa0 I_full²/2; older reported Q/I² values differ by a factor of two and are not substituted for this theorem.

The electric monopole satisfies Gauss P'=0, P=Qe, and

    Theta_E=Qe delta W,
    H_E=(C_E/2)Qe²,
    C_E=integral N/R²dr>0,
    Wdot=C_E Qe,  Qedot=0.

Its outward end charges are opposite by Gauss. Neither is forced to vanish. This is the one neutral Wilson pair.

### Angular axial sector

The original fixed R17 all-multipole analytic theorem gives exactly

    Q_ax=(1/2)integral [
       R² Phi L(L-2)(beta-G')²
       +N L(chi'-a_r-q_m beta)²]dr >=0.

It holds for every ell>=1, both radial reflection classes and every m; G is absent at ell=1. The exact radial ADM curvature identity has no beta' term. The determinant and gamma^rr are unchanged, all first axial invariant variations vanish, and direct Maxwell inverse-metric contraction gives the second square. This is an exact full physical factorization, not a finite Ritz computation. The recovered original source hash is 09b083329aab299b669ce04bb9873b3010ae5e5bea2a99eed229ba2dc11ceb75; its sixteen exact checks were rerun successfully.

The two invariant first-order differential expressions form a closable operator on the actual kinetic quotient: convergence of kinetic-orthogonal representatives to zero implies distributional convergence of the expressions to zero. Its closure gives the nonnegative physical form. At ell>=2, zero energy implies beta=G' and a_r=chi'-q_mG'. The resulting spatial/Maxwell generators lie in their proper completions, so the physical kernel is zero. At ell=1 zero energy leaves precisely one relative rotation per m. Explicit global TT spin momentum witnesses p_hat_rA=J X_A/R³ have finite positive kinetic energy and nonzero canonical pairing with those three angles. The diagonal compensated rotation is a background stabilizer, so only the relative rotations remain.

### Polar dipole

The q-regular cylinder Green reduction takes arbitrary compact dipole data into conformal metric gauge plus its six actual charged end translations. The two global Bowen--York momentum witnesses per m are normalizable, have independent end momenta and span the two-dimensional ordinary TT dipole space. No end momentum is set to zero.

The exact arbitrary-Maxwell source estimate is

    Q_red,ell1 >=(1-10^-46) M_1[psi_bar],
    M_L=(L/2)integral N(psi_r²+L psi²/R²)dr.

The six end translations have zero potential and no potential cross terms by spatial covariance and boundary-safe form closure. They have actual finite kinetic dual coordinates. Direct cutoffs of their field amplitudes establish form-domain membership; cutoffs of their nonproper generators are used only in the static nullity argument, not falsely claimed to converge in kinetic norm. The kernel is exactly those six directions, since M_1 has no nonzero finite-form kernel.

### Polar ell>=2 graph and the remaining free throat trace

Use metric h=2zeta gamma_bar+TT(A), lapse n=-zeta+v, and the q-regular physical Maxwell amplitude psi. For ell=2,...,9 the exact rational Bernstein matrix certificates give the gravitational joint graph constant 1/2000 over Gref_zeta without C2 plus TTgradient plus TTmass. The entire joint C2 square was dropped only while proving a lower bound and is restored with its original coefficient in the action.

For every real L>=110, the analytic exact scalar Bernstein proof gives

    Q_graph,grav >= Gcore/100+TTgradient/10
                          +(391/30) integral normTT dr.

It drops all three entire joint invariant squares, which remain nonnegative and are restored. Nineteen exact scalar Bernstein sign checks, exact angular TT inequalities and the independent corrected cross audit establish the bound uniformly in L. The full-reference comparison is

    Gref_zeta,full+TTref <=10^10 Q_graph,grav.

Phi<=2 and the uniform mass-only small-q coupling estimate give

    Q_graph,EM >=Q_graph,grav/2+(1-10^-55)M_L.

For full-positive lapse P_L or zero-trace odd lapse, stationary elimination yields the exact identity

    E_L=Q_graph,EM(zeta*,A,psi)+P_L[v*].

This proves positivity for both radial parities at ell>=3 and odd radial ell=2. It also supplies uniform reconstruction bounds, rather than only a formal modewise sign.

For even radial ell=2 the last scalar is now supplied. Write t=v(0). The positive variables are u=(zeta,A,psi), while the zero-trace lapse is maximized. At t=1, a fixed rational trial with psi=0 gives

    F_EM >=Q_trial-2I_grav-2I_psi >15.26318018591036>61/4,
    I_psi=q_m² integral_0^1 [W²/N+L N x²c²]/sqrt(P)dz,
    W=n-Nzeta+2NA, c=2R²(A_r+3kA)/L.

The one-half polarization factor in the Maxwell residual is included, as is its derivative coupling through c. The variational inequality certifies arbitrary Maxwell form fields, not just the psi=0 trial. The corrected free-v density includes the angular lapse-gradient term 2LhN'cv. Five original 85-digit Arb chunks provide 2346 disjoint cells, 8272 evaluations and depth at most 13. Exact rational sums and full [0,1] coverage were independently checked. The upper endpoint of the enclosed lower-bound expression is not misreported as an upper bound on F_EM.

The auxiliary scalar is positive and has the conservative upper bound F_aux<10^16 from the already exact h,mt,r0 bounds. The rank-one Schur inequality therefore gives the explicit safe physical estimate

    Q_red,ell2even >=10^-20(TTref+M_2).

Thus the final even quadrupole physical sign, including all Maxwell sources, is closed. No polar physical zero mode remains at ell>=2.

## 6. Closed forms and reconstruction, including the homogeneous domain

For fixed L>=6, the ordinary TT kinetic norm is equivalent to

    integral [R²A²+R⁴A_r²+R⁶A_rr²]dr,

by C=R(A_r+3kA)/L and D=[2R²(A_rr+7kA_r+(9k²-3rho/2)A)/L-A]/(L-2). Its pure metric form has positive principal radial integral R²Phi|nabla TT|²; curvature terms are bounded in that kinetic norm. Switched C1TT,C2TT,JTT use at most A_rr,A_r,A respectively and are bounded there for fixed L. Maxwell's exterior-derivative form is closed; the magnetic derivative cross is infinitesimally form bounded. Every auxiliary source is a bounded map from this physical Hilbert space into the auxiliary graph dual. Hence the exact auxiliary Schur correction is a bounded symmetric Hilbert operator. The reduced physical form is therefore closed and semibounded before its sign is used; the sign proofs above make it nonnegative. The finite monopole and dipole constructions give the corresponding actual closed low-mode forms.

For high modes E=Q_graph+P[v*] with the uniform full-reference inequality directly controls solved zeta and v, and n=v-zeta. In detail Dn[n]<=2Dn[v]+2sup(h/f)Gref[zeta], and the global Hardy estimate supplies n in L2(dr). Restored joint C1,C2 squares are their actual physical squares. J_actual=J_graph,total-Mv, whose additional term is uniformly bounded by the proved lapse mass estimate integral R²cJ M²v²<=32P[v]. The conformal second derivatives/angular mass plus the TT curvature contraction control the actual scalar-curvature square. Thus the complete natural mixed curvature/invariant/lapse graph norm is reconstructed continuously.

Locally the positive L² zeta² growth in Gcore and radial second derivative term give scalar elliptic H2 control; the lapse angular mass and derivative term give local H1 control. The retained weighted C2 square supplies exactly the higher degenerate regularity of the model, without falsely imposing nondegenerate H3 conditions at the throat. The finite exceptional modes use their certified positive scalars and the finite coercivity bounds, including 10^-20 for the even quadrupole. These bounds justify the angular sum and homogeneous completion, not merely separate formal harmonic solutions.

For allowed finite-ADM spherical data s~1/R, I remains finite. The raw metric need not be ambient volume-L2, but it is a bounded functional on the actual constrained momentum p=C/R³ via 3CI. Compact cutoffs converge in the physical kinetic dual. The explicit proper zero-charge radial generator maps s-I s* to gauge, and the auxiliary inverse reconstructs its unique permitted 1/R mass/lapse tails. No independent mass coefficient is added or removed by hand. Higher radiative non-L2 tails are included by the homogeneous energy completion with the local reconstruction just established.

## 7. Canonical boundary energy and charges

The differentiable time Hamiltonian contains the ADM curvature boundary term. For 1/R metric and lapse variations, it cancels the sole nonvanishing linear curvature flux. The Df, wS and lapse-gradient variation fluxes vanish at the ends, and invariant penalties vanish identically outside R=20b. Along the frozen additive or exponential perturbation path the quadratic ADM correction at surviving asymptotic order vanishes. The explicit mixed curvature boundary flux is O(1/R). Thus Q is the quadratic coefficient of the actual differentiable total canonical energy, not an unreconciled bulk expression.

Geometric ADM mass is not by itself that total energy. If Ppen=sum c_j C_j² and X=|DN|², the exact static lapse-constraint identity is

    H_static=E_ADM-2 sum_ends integral N h partial_nu N dS
      +integral sqrt(gamma)[
         (Nf_N-f)Rsc+(w-Nw_N)Rsc²+(h+Nh_N)X
         +U-NU_N+Ppen-N Ppen_N].

The f defect is zero because f=FN; the other frozen nonlinear lapse defects generally remain. The penalty defect must be included even though its background value is zero: its linear variation need not vanish. For general momenta there is also the bulk term K_g-N partial_N K_g. Therefore kappa0 I=-6F(Aa+An) and time-dependent I are compatible with conservation of the total H2. No unsupported conservation of geometric Aa alone is asserted.

The spatial end momenta, compensated angular momenta and electric flux are the genuine conserved canonical charges of the neutral symmetries. Their bounded canonical pairings agree with the usual end fluxes for smooth asymptotically regular fields and define them on the Hilbert completion without requiring pointwise flux limits for every weak state. All are retained. Fixed magnetic cohomology follows from the same-bundle tangent condition, not from setting the electric charge to zero. An extension allowing magnetic bundle changes or nonnormalizable angular large-U(1) boundary sectors is a different phase space and is not silently included in this theorem.

## 8. Global evolution and stability conclusion

The spherical harmonics and parity blocks form an orthogonal decomposition in the actual positive kinetic realization. The Hilbert direct sum of their nonnegative closed physical forms is closed and nonnegative; its dynamical representative A>=0 is selfadjoint. No uniform spectral gap is required. On H-valued form data,

    q(t)=cos(t sqrt(A))q0
          +[sin(t sqrt(A))/sqrt(A)]v0,

with the second operator taking value t at lambda=0. The spectral theorem gives a unique global weak wave evolution and exact conservation of

    H2=||v||²/2+||sqrt(A)q||²/2.

The same unitary energy evolution extends to the homogeneous radiative completion; local reconstruction recovers the fields and the solved constraints continuously. A nonzero negative spectral mode, and hence exponential Hamiltonian growth, is excluded.

The ten-dimensional kernel is a reducing subspace in the actual kinetic metric. In its orthogonal canonical basis the finite block is H_end=P_end^T G^-1 P_end/2 with G>0, and

    X_end(t)=X_end(0)+t G^-1 P_end(0),
    P_end(t)=P_end(0).

This is the precise neutral motion retained by the theorem. The radiative energy quotient is stable for all times and all initially small finite energies remain equally small there. A claim of uniformly bounded neutral positions in a fixed frame would contradict these equations; it is not made. Neither nonlinear stability nor decay follows from a quadratic energy proof.

Accordingly the supplied fixed-R16 certificates and analytic domain arguments establish complete global linear energy and orbital stability on the stated physical phase space, across the entire bridge and every angular/radial mode, with the genuine charges and admissible ADM tails preserved.

## 9. Main evidence map

All paths below are internal scientific evidence; no deliverable is released by this document.

* R16_GLOBAL_PHYSICAL_PROOF_GATE.py and R16_FULL_GLOBAL_LINEAR_STABILITY_VERDICT.json: exact rational aggregation, full interval coverage, source preservation and reviewed-argument hashes. Passing the gate is an audit of the stated proofs, not a substitute for their analytic hypotheses.
* monopole_root_work/EVEN_MONOPOLE_MINMAX_CERTIFICATE.json: continuous monopole minmax matrix and kappa0 sign.
* ell2_even_physical_work/ELL2_EVEN_FULL_PHYSICAL_CERTIFICATE.json and ell2_even_physical_proof.md: final quadrupole trace, arbitrary Maxwell source and exact chunk aggregation.
* physical_ell1_tt_exact_work/L{L}_JOINT_GRAPH_CERTIFICATE.json for L=6,12,20,30,42,56,72,90: finite low-angular exact matrix inequalities.
* high_l_analytic_certificate.json, high_l_full_reference_certificate.json, physical_tt_Phi_upper_certificate.json and PHYSICAL_POLAR_ALL_L_GRAPH_THEOREM.md: uniform high-angular graph and full-reference reconstruction.
* physical_ell1_conformal_bound.json and physical_ell1_conformal_proof.md: arbitrary-source dipole energy and end translations.
* global_evolution_axial_source_verification.json and the recovered fixed R17 source: exact complete axial factorization.
* global_evolution_structural_closure.md, global_evolution_charges_proof.md, global_evolution_boundary_mass_audit.md, physical_boundary_energy_independent.json and global_evolution_ell2_maxwell_trace.md: actual Dirac/gauge Hilbert domains, neutral charges, canonical boundary energy, homogeneous ADM tails and the final Maxwell variational extension.

The nine frozen R16 scientific inputs retain their original SHA256 values, as recomputed by the proof gate. Numerical candidate optimization and finite Galerkin spectra are not used as continuum sign evidence. The decisive inequalities are exact rational Bernstein/PSD certificates or outward-rounded Arb integral enclosures with exact rational final comparisons.
