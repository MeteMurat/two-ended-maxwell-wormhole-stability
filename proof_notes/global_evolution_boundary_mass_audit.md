# Fixed R16 boundary time energy and admissible ADM tails

Internal boundary/domain audit. No geometric ADM mass or ADM momentum is set to zero. The canonical time generator uses lapse tending to one and shift and Maxwell temporal potential tending to zero at both asymptotic ends; their conjugate charges remain free. The Maxwell perturbation is a connection variation on the same magnetic bundle.

## The geometric mass is not the whole canonical time energy

The static Hamiltonian density before the differentiating boundary term is

    e_static = -f(N) S + w(N) S² - h(N)|DN|² + U(N)
                +P(N,gamma)+N |B|²/2,
    P=sum_j c_j(N) C_j².

Here S is the live spatial scalar curvature. Its lapse variational derivative divided by sqrt(gamma) is

    C_N=-f_N S+w_N S²-h_N|DN|²+U_N
           +2 div(h DN)+P_N+|B|²/2.

Subtracting N C_N and integrating by parts gives the exact identity, on the static lapse constraint C_N=0,

    H_static = E_ADM -2 sum_ends integral N h partial_nu N dS
      + integral sqrt(gamma) [
          (N f_N-f)S +(w-Nw_N)S²
          +(h+N h_N)|DN|² +U-N U_N +P-N P_N].

For the frozen model f=FN exactly, so the first bulk term vanishes. The other functions are not homogeneous of the reparametrization-invariant special form that would remove all remaining bulk terms. The penalty defect P-NP_N must also be retained: although P=P_N=0 on the exact background, its first variation need not vanish. In particular J=S-Sbar(N) gives delta(P-NP_N)=2N cJ M delta J for the J square. One must not claim that the bare w/h/U defects alone cancel the linear ADM variation on the full constraints. In particular one cannot identify H with geometric ADM mass or with a guessed mass-plus-lapse surface term alone.

For the full Hamiltonian, one adds the exact bulk term K_g-N partial_N K_g to the right side. In density notation K_g=N/A_c times the momentum square, this is N² A_c,N/A_c² times that square. Maxwell electric energy is linear in N and cancels in this subtraction, like the magnetic energy. This on-constraint identity is not a replacement for the manifestly positive frozen quadratic kinetic Hamiltonian.

The conserved canonical perturbation time charge is H2=K2+Qred. A monopole I oscillating under kappa0>0 is therefore compatible with the exact endpoint force identity kappa0 I=-6F(Aa+An). That identity does not say Aa+An is a conserved Hamiltonian charge. Geometric Aa alone need not be conserved in this R16 theory.

## Differentiability and why the frozen Q is the quadratic canonical energy

For orthonormal metric perturbation h=O(1/R), derivative O(1/R²), lapse variation delta N=O(1/R), and the corresponding asymptotically flat Maxwell variations, the only nonvanishing first-variation surface term is the usual -F times the linear ADM curvature flux. It is canceled by adding E_ADM with the matching sign. The pieces involving Df are O(1/R); wS and its derivative decay faster; the C1,C2,J penalty coefficients vanish identically outside R=20b. The lapse-gradient surface term is -2 integral h partial_nu N delta N dS=O(1/R). The Maxwell surface term similarly vanishes for normalizable asymptotically flat variations; the genuine electric flux pair is retained through its finite radial kinetic representative, not deleted.

Thus the on-shell static background is a critical point of the differentiable TOTAL Hamiltonian on this asymptotic domain. Its first total energy variation vanishes, including variations with nonzero geometric mass coefficient. The linear bulk variation cancels the linear ADM variation; this is not an extra constraint Aa=0.

Along the additive linear metric path, the ADM boundary functional is linear at the asymptotic order that survives. Along the frozen exponential path its quadratic path correction is O(1/R²), so its quadratic ADM contribution still vanishes. The explicit monopole curvature flux F2 is O(1/R) for a,b,n~1/R and hence has zero limiting quadratic boundary value. Consequently the frozen quadratic bulk coefficient Q, with the already-used integrations by parts and actual constraints, is exactly the quadratic canonical time energy. One must not equate it to the change of geometric ADM mass alone. Along an exact nonlinear solution family second-order mass tails can appear; their path contribution cancels by criticality of the total Hamiltonian.

## No independent allowed mass branch is discarded

Both zeta~A/R and n~B/R belong to the proved auxiliary domain: the outer contributions to integral zeta² dr, integral R² zeta_r² dr and Dn are O(1/Rcut), and the weighted higher derivatives are finite. The global auxiliary inverse was proved on a domain containing these tails. Therefore an independent homogeneous constrained mass tail at fixed physical source would be an auxiliary kernel vector and is excluded by that inverse. This excludes an actual constraint kernel, rather than imposing an extra zero-mass boundary condition.

For spherical s~C/R, I[s]=integral s/R dr remains finite. Subtract I[s] times a normalized compact representative s*. The explicit gauge generator

    xi=(3/2)R integral_{-infinity}^r (s-I[s]s*)/R dr

has xi/R tending to zero at both ends; with 1/R data it may tend to finite constants. This is proper in the extended CANONICAL spherical sense: its boundary pairing with p=Cp/R³ vanishes as O(1/R). Here proper means zero canonical end generator, not literal componentwise convergence xi->0. The compact-strain kinetic closure and its zero-functional extension to homogeneous finite-energy data must be distinguished. It preserves the radial mass coefficient Aa while changing the gauge-dependent tangential coefficient. Thus every intended smooth finite-ADM spherical perturbation maps to the same physical coordinate I, with its mass tail determined by the solved auxiliary response.

Although raw s~1/R is not in the ambient metric L2 norm, it defines a bounded functional on the ACTUAL spherical constrained momentum space: that space is one-dimensional with p=Cp/R³, and its pairing is 3Cp I. Hence it belongs to the physical kinetic dual. A compact cutoff of s converges in this physical dual because I of the omitted tail tends to zero. After the bounded constraint projection, its auxiliary tails converge to the unique allowed constrained solution. No non-L2 spherical mass branch is silently lost by using the kinetic quotient.

Higher-multipole 1/R radiative tails can instead require the homogeneous potential-energy completion. The uniform graph reference controls local TT, Maxwell, lapse and conformal distributions, so their global weak energy evolution is well-defined. A pointwise ADM coefficient is not continuous on an unrestricted unconstrained graph completion, nor is such a coefficient asserted to exist for every weak state. On smooth asymptotically regular solutions the canonical momentum/angular/electric charges coincide with the bounded bulk pairings already constructed. Their conservation follows from the genuine neutral symmetries. The conserved time charge is the total H2 above.

## Scope kept explicit

This establishes why finite geometric ADM tails are allowed and why geometric mass need not be separately frozen or separately conserved. It does not extend the model to varying magnetic cohomology or add arbitrary angular large-U(1) soft boundary sectors with no normalizable kinetic dual; those are different phase-space choices. It also does not claim nonlinear asymptotic mass evolution from the linear energy theorem. The global statement remains linear weak energy/orbital stability after every physical static sign is certified.
