# Fixed R16 ell=1 conformal-source static energy bound (scratch proof)

Scope: this is a static Schur-energy theorem in a q-regular conformal metric gauge. It does not yet complete the full charged physical phase space or time evolution. Dimensionless frozen units F=b=1; q²=10^-60. Q is the quadratic energy coefficient; literal Hessian is2B.

## q-regular spatial reduction and the two end channels

Write d=a-b, k=R'/R, and t'=1/R. Spatial gauge acts by
δa=α', δb=kα-η, δc=α+R²η', δn=N'α, δψ=-qη.
Set u=α/R. Then a*=b*, c*=0 is exactly

(-∂t²+1)u=d_t-c/R,  η=-d-u_t.

The q-independent Green operator is (1/2)e^{-|t-s|}. For compact metric data its two tail coefficients are
Cplus=-(1/2)∫e^t(d+c/R)dt,
Cminus=+(1/2)∫e^-t(d-c/R)dt.
Proper compact conformal gauge exists exactly when both vanish. Otherwise α=Ru tends to independent constants at the two asymptotic ends and η~signedα/R: these are asymptotic Cartesian translations. They must be retained as charged end variables when ADMmomenta are free.

## Exact physical source in conformal gauge

The correctly angular-integrated Maxwell energy is integrated against dr (not R²dr):

M[ψ]=∫N(ψ_r²+2ψ²/R²)dr,
Qmix=2q∫(n-Nζ)ψ/R²dr

when a=b=ζ,c=0. The entire q² metric/lapse block is already included in the proved auxiliary form.
Put v=n+ζ. Let G be its positive ζ-graph, C the cross block, and N=-P the lapse block. Then

Qaa=G[ζ]+2C[ζ,v]-P[v],
G>=Gref/6, and P>=Dn/5 on v(0)=0.

Eliminate ζ. The v-form is W=-P-C*G^-1C, negative coercive on v(0)=0. Let vstar be its W-orthogonal trace-one lifting, ζstar=-G^-1Cvstar, and F=W[vstar]>47. For source functionals

fζ[η]=-q∫(N+1)ψη/R²dr,
fv[w]=q∫ψw/R²dr,
g=fv-C*G^-1fζ,

stationary elimination gives the exact identity

Ered=M-<fζ,G^-1fζ>-g[vstar]²/F
     +<g0,(-W0)^-1g0>.

The last term is nonnegative. This identity uses the already-proved auxiliary inverse and does not estimate its full inverse norm.

## A uniform bound for the one positive trace response

The exact rational certificate physical_ell1_conformal_bound.json proves
0<h<=H, |mt|<=H, 6<r0<=H with H=10^6, 627/1000<N<=1, R>=1, B<=1, B=(1-x)Pgeom with Pgeom>=1.
All rational numerator and denominator signs were checked on64 Bernstein cells.

Take the trace-one lapse lift l=x² on the full bridge. Let Dn=∫R²h n_r²dr and m=(1-σ/2)r0+2h/x². Then

Dn[l]<=8H/3,  ∫l²/R²dr<=4,
P[w]>=3∫w²/R²dr for every zero-trace w,
|P[l]|<=18H.

The derivative part of P[l,w] is bounded by sqrt(5Dn[l])*sqrt(P[w]). For its potential part use V=mt-σr0/2+2h/x² and

∫ V²l²/(m sqrt(B)) dx <=21H²

on the full bridge. Indeed V²x⁴/m <=x⁴mt²+x⁴r0²/4+4h² and the two-ended integral of1/sqrt(B) is <=4. Thus

||P[l,.]||_(P0*)² <=10Dn[l]+42H² <43H²=:K.

Write vstar=l+w. Since F=-P[vstar]-G[ζstar]>=0,

P[w]<=4(K+18H),
G[ζstar]<=K+18H=:Ktot.

Therefore

∫ζstar²/R²dr<=6Ktot,
∫vstar²/R²dr<=8Ktot/3+8,
∫(vstar-(N+1)ζstar)²/R²dr<=160Ktot/3+16=:Mh.

Cauchy-Schwarz now gives

<fζ,G^-1fζ><=12q² M/Nmin,
g[vstar]²/F<=q² M Mh/(2 Nmin F).

Using F>47 conservatively even for the full bridge yields

Ered >= [1-q²(12+Mh/94)/Nmin]M
     >= (1-10^-46)M.

The computed exact rational coefficient is3440001440001716000/88407<10^14. This is a continuous bound for arbitrary Maxwell-form source ψ, not a finite-eigenvalue or tiny-q floating test.

## What remains for the full physical ell=1 theorem

The two end-translation channels are not proper gauge when their ADMmomentum partners are allowed. Compact spatial covariance gives B(gξ,u)=0 for compact generators on the exactly on-shell background. Translation-like generators are static-form limits of compact cutoffs: annular metric amplitudes O(1/R), derivatives O(1/R²), so their static graph squared difference is O(1/R); switched invariant penalties vanish for R>20b. This supports static nullity and zero bulk cross terms after proving the precise completion. It does not remove the canonical end pairs: symplectic pairing with normalizable ADMmomentum π~R^-2 is discontinuous in that static configuration norm. Explicit boundary Hamiltonian / Dirac phase-space treatment and orbital evolution modulo translations remain required.

## Extension to all compact dipole configurations with charged translations retained

The restriction of zero conformal-gauge end moments can be removed without classifying an end translation as proper gauge.

For any compact smooth dipole data, let ξCG be the unique cylinderGreen solution above. Its transformed conformal fields satisfy ζbar,nbar=O(R^-2), ψbar=O(q/R), and its radial generator approaches C±. On each asymptotic end choose an actual Cartesian-coordinate translation of X±=R n: α=±A/√B, η=A/R, smoothly cut off before reaching the throat. Choose A to match the signed constants C±. The difference ξCG−ξend has radial and physical angular components O(1/R), hence is proper and has vanishing canonical surface charge. Thus the original data are properly equivalent to conformalCG data minus the charged neutral mode gξend.

The Maxwell coordinate ψbar is unchanged by such an end translation. For pure translation data gξend, the cylinder source is -K(αend/R), where K=-∂t²+1. Since αend/R belongs to H1(dt), uniqueness implies ξCG=-ξend; the full transformed perturbation is zero. Therefore ψbar is an invariant local dipole coordinate while the six end-translation positions remain separate charged coordinates X.

Full-action spatial covariance on the exactly on-shell background implies Bpot(gξcompact,v)=0 on the compact smooth core. For a translation generator and its compact cutoff at radiusR, the metric cutoff error has amplitudes O(1/R) and firstderivatives O(1/R²) on annuli of lengthR; the lapse error is O(R^-2), Maxwellψ error O(q/R). The squared static strong-graph error is O(1/R). All C1,C2,J penalties vanish identically on sufficiently far cutoff annuli (σ=0 forR>=20b); the R²w curvature term has still faster decay. This supplies Bpot(gξend,v)=0 and Qpot(gξend)=0 by continuity in the static form graph. The ADM/lapse boundary mass variations also decay tozero: translation-induced metric/lapse perturbations are O(R^-2), so their derivative surface flux is O(R^-1).

This static nullity does NOT justify discarding the end modes. The independent global Bowen-York TT momentum witnesses carry each end's ADMmomentum separately, have finite positive kinetic energy, and pair with the end translations by their canonical surface charges. They pair identicallyzero with conformalCG fields (metric puretrace, electricmomentumzero). Consequently X is extracted by six bounded canonical pairings in the actual kinetic-dual configuration Hilbert space. The physical splitting is Hconf ⊕ R6_end in that Hilbert topology; closure must use the corresponding form/graphnorm, not assume the moments are continuous in Maxwellbulk energy alone.

On the compact constrained core, spatial covariance and unique auxiliary inversion give

Epot,phys(ψbar,X)=Econf(ψbar)>=(1-10^-46)M[ψbar],

with no X-stiffness or mixed potential terms. The semibounded form extends to the closure in the actual Hilbert/formnorm and retains all six neutral charged translations. The image of compact data is dense in the directsum realization: two compact metricbumps at distinct cylinderlocations realize arbitrary CG end moments for eachm, and compactψ fields are dense in the Maxwellform domain. If a background kinetic L2 realization is used, intersect with that Hilbert formdomain before closing.

This closes the dipole static potential on the specified proper-gauge/charged-end realization, with positivity modulo neutral endtranslations. The full canonical reduction and orbital/global evolution theorem must still retain their momentum partners; static form nullity alone gives neither strict position control nor an evolution proof.
