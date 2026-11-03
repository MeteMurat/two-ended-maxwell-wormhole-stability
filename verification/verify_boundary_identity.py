"""Independent exact time-energy and surface-flux identities.

Intermediate symbolic verification for the Hamiltonian derivation.
No background coefficient tuning, numerical spectrum, or stability assertion.
"""
from pathlib import Path
import json
import sympy as s

r=s.symbols("r",positive=True)
N=s.Function("N")(r)
R=s.Function("R")(r)
Sc=s.Function("Sc")(r)
rho=s.Function("rho")(r)
Ppi=s.Function("Ppi")(r)
f=s.Function("f")(N)
w=s.Function("w")(N)
h=s.Function("h")(N)
U=s.Function("U")(N)
A=s.Function("A")(N)
pen=s.Function("pen")(N,Sc)
nr=s.diff(N,r)
measure=R**2
Kg=N*Ppi/A
static=measure*(-f*Sc+w*Sc**2-h*nr**2+U+pen+N*rho)
bulk=Kg+static
lapse=s.diff(bulk,N)-s.diff(s.diff(bulk,nr),r)
defects=measure*((N*s.diff(f,N)-f)*Sc
    +(w-N*s.diff(w,N))*Sc**2
    +(h+N*s.diff(h,N))*nr**2
    +U-N*s.diff(U,N)+pen-N*s.diff(pen,N))
kinetic_defect=N**2*s.diff(A,N)/A**2*Ppi
flux=-2*measure*N*h*nr
checks={}
checks["bulk_minus_N_constraint_equals_defects_plus_surface_divergence"] = (
    s.simplify(bulk-N*lapse-defects-kinetic_defect-s.diff(flux,r))==0)
checks["kinetic_defect_sign"] = (
    s.simplify(Kg-N*s.diff(Kg,N)-kinetic_defect)==0)
checks["Maxwell_linear_N_terms_cancel"] = (
    s.simplify(measure*N*rho-N*s.diff(measure*N*rho,N))==0)

v,eps,ds,dn=s.symbols("v eps ds dn")
Sc0=s.Function("Sbar")(v)
c=s.Function("cJ")(v)
Sarg=s.symbols("Sarg")
penJ=c*(Sarg-Sc0)**2
defJ=penJ-v*s.diff(penJ,v)
firstJ=s.diff(defJ,Sarg).subs(Sarg,Sc0)*ds+s.diff(defJ,v).subs(Sarg,Sc0)*dn
expect=2*v*c*s.diff(Sc0,v)*(ds-s.diff(Sc0,v)*dn)
checks["J_penalty_defect_first_variation"] = s.simplify(firstJ-expect)==0

mu,theta,nu,F0,a0=s.symbols("mu theta nu F0 a0")
aa=mu/r
bb=theta/r
nn=nu/r
ADM_per_solid_angle=r**2*(-4*s.diff(bb,r)+4*(aa-bb)/r)
lapse_per_solid_angle=-2*a0*F0*r**2*s.diff(nn,r)
checks["ADM_flux_independent_of_tangential_coefficient"] = s.simplify(ADM_per_solid_angle-4*mu)==0
checks["lapse_flux_outward_normal_sign"] = s.simplify(lapse_per_solid_angle-2*a0*F0*nu)==0

out={
 "scope":"Exact canonical energy/constraint/flux identities; no global stability claim.",
 "checks":{k:bool(v) for k,v in checks.items()},
 "all_checks_pass":all(checks.values()),
 "canonical_surface_charge":"F0 sum_ends int (partial_j gamma_ij-partial_i gamma_jj) outward_normal^i dS",
 "static_lapse_flux":"-2 sum_ends int N h(N) partial_outward N dS",
 "kinetic_defect":"N^2 A_N/A^2 times pi_ij pi^ij/sqrt(gamma)",
 "J_defect_linearization":"2 N cJ Sbar_N (delta_Rscalar-Sbar_N delta_N)",
 "linear_spherical_ADM_surface_per_end":"16 pi F0 mu",
 "linear_spherical_lapse_surface_per_end":"8 pi a0 F0 nu"
}
target=Path(__file__).with_name("boundary_identity_checks.json")
target.write_text(json.dumps(out,indent=2)+"\n")
print(json.dumps(out,indent=2))
if not out["all_checks_pass"]: raise SystemExit(1)
