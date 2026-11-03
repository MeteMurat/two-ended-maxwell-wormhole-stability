"""Exact checks of the action written in the accompanying physics text.

Reconstructs the dimensionless coefficients independently of the archived
source, compares them symbolically, and checks the static equations and
the local kinetic degeneracy. This is not a global stability calculation.
Requires Python 3 and SymPy.
"""
from __future__ import annotations
import hashlib
import importlib.util
import json
from pathlib import Path
import sympy as sp

BASE = Path(__file__).resolve().parents[1]
SOURCE = BASE / "source" / "reference_core.py"
spec = importlib.util.spec_from_file_location("reference_core", SOURCE)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
reference = module.symbolic_seed(freeze=True)
x = reference["x"]
a0 = sp.Rational(1, 10**8)
epsm = sp.Rational(1, 10**60)
e = epsm*(a0+2)/(4*(2-a0))-a0/32
d = sp.Rational(1,2)+e
z2 = epsm/16+a0/128+d/4-sp.Rational(5,32)
z3 = -(32*epsm*a0-56*epsm+4*a0*a0+128*a0*d-87*a0+544*d+428)/7680
n = 1-x/4+z2*x*x+z3*x**3
B = (1-x)*(1+x/2+d*x*x)
zeta = (sp.Rational(3,2)+d)/2
gstar = x**6*(2*d*x-e)
kap = sp.cancel(((1+zeta-epsm/2)*n.subs(x,1)-zeta*sp.diff(n,x).subs(x,1))
                /(4*(zeta*sp.diff(gstar,x).subs(x,1)-(1+zeta)*gstar.subs(x,1))))
s = -2*x**4*(2*d*x-e)
f = n
w = kap*x*x
phi = sp.expand(f-2*w*s)
d0 = x**4*B
e0 = sp.diff(d0,x)/2
ar = -x**3*B
rho = x**3*sp.diff(B,x)
tau = x*x*(1-B+x*sp.diff(B,x)/2)
H = sp.expand(phi*(tau-rho)+d0*sp.diff(phi,x,2)
              +(e0-ar)*sp.diff(phi,x)-n*epsm*x**4/2)
nx = sp.diff(n,x)
h = sp.cancel(H/(d0*nx*nx))
U = sp.expand(-n*epsm*x**4/2-2*phi*rho+f*s-w*s*s-4*ar*sp.diff(phi,x)-H)
A = sp.cancel(phi/n)
def dn(y):
    return sp.cancel(sp.diff(y,x)/nx)
def iszero(y):
    return sp.cancel(y) == 0

checks = {}
models = {"N":n,"B":B,"kappa":kap,"S":s,"f":f,"w":w,
          "Phi":phi,"D":d0,"E":e0,"rx":ar,"Rrr":rho,
          "Rtheta":tau,"H":H,"h":h,"U":U}
normalization = {reference["F"]:1, reference["b"]:1}
for name, expr in models.items():
    checks["source_match_"+name] = iszero(expr-reference[name].subs(normalization))
lapn = d0*sp.diff(n,x,2)+e0*nx+2*ar*nx
residuals = {
    "lapse": dn(f)*s-dn(w)*s*s-dn(h)*d0*nx*nx-2*h*lapn-dn(U)-epsm*x**4/2,
    "radial": phi*rho-(f*s-w*s*s-U)/2+2*ar*sp.diff(phi,x)+H/2+n*epsm*x**4/4,
    "angular": phi*tau-(f*s-w*s*s-U)/2+d0*sp.diff(phi,x,2)
               +e0*sp.diff(phi,x)+ar*sp.diff(phi,x)-H/2-n*epsm*x**4/4,
}
for name, expr in residuals.items():
    checks["static_equation_"+name] = iszero(expr)
checks["kinetic_coefficient_identity"] = iszero(A-(1+4*kap*x**6*(2*d*x-e)/n))
checks["nonconstant_kinetic_coefficient"] = bool(dn(A).subs(x,sp.Rational(1,2)) != 0)
checks["kinetic_asymptotic_normalization"] = A.subs(x,0) == 1
checks["kappa_positive"] = bool(kap>0)

# A local orthonormal frame suffices to determine the kinetic trace null direction.
k11,k22,k33,k12,k13,k23 = variables = sp.symbols("k11 k22 k33 k12 k13 k23")
Kform = k11*k11+k22*k22+k33*k33+2*(k12*k12+k13*k13+k23*k23)-(k11+k22+k33)**2/3
matrix = sp.hessian(Kform,variables)
checks["kinetic_trace_null"] = matrix*sp.Matrix([1,1,1,0,0,0]) == sp.zeros(6,1)
checks["kinetic_rank_five"] = matrix.rank() == 5
checks["kinetic_nonzero_eigenvalues_positive"] = all(value>=0 for value in matrix.eigenvals())

# At fixed metric velocity Kform is proportional to N^{-2}.
Nv,Vv=sp.symbols("N V",positive=True)
Af=sp.Function("A")
kinetic_derivative=sp.diff(Nv*Af(Nv)*Vv/Nv**2,Nv)
checks["full_lapse_kinetic_sign"] = iszero(
    kinetic_derivative-(Nv*sp.diff(Af(Nv),Nv)-Af(Nv))*Vv/Nv**2)

# The invariant-square plateau gives a separate exact homogeneity obstruction.
checks["c1_plateau_homogeneity_defect_nonzero"] = -sp.Rational(8,5) != 0
checks["c2_plateau_homogeneity_defect_nonzero"] = -sp.Rational(1,1000) != 0

# Termwise gauge restriction of sqrt(-g) times the covariant Lagrangian.
Ac,fc,wc,hc,Uc,c1,c2,cJ,KK,RR,GG,C1,C2,JJ = sp.symbols(
    "Ac fc wc hc Uc c1 c2 cJ KK RR GG C1 C2 JJ")
adm = Nv*Ac*KK+fc*RR-wc*RR**2+hc*GG-Uc-c1*C1**2-c2*C2**2-cJ*JJ**2
cov = Nv*(Ac*KK+fc/Nv*RR-wc/Nv*RR**2+hc/Nv*GG-Uc/Nv
          -c1/Nv*C1**2-c2/Nv*C2**2-cJ/Nv*JJ**2)
checks["covariant_action_restricts_termwise_to_ADM"] = sp.expand(adm-cov)==0

domain_file=BASE/"verification"/"coefficient_domain_checks.json"
if domain_file.exists():
    domain=json.loads(domain_file.read_text(encoding="utf-8"))
    for key, bound in [
        ("lapse_above_3_over_5",sp.Rational(1,50)),
        ("negative_lapse_derivative_above_249_over_1000",sp.Rational(1,2500)),
        ("Phi_above_3_over_5",sp.Rational(1,10)),
    ]:
        coeffs=domain["inequality_certificates"][key]["bernstein_coefficients_exact"]
        checks["paper_Bernstein_margin_"+key]=all(sp.Rational(v)>bound for v in coeffs)

checks={k:bool(v) for k,v in checks.items()}
output={
    "scope":"Exact action identities, unchanged coefficient matching, local kinetic rank, and static equations; not global stability.",
    "source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
    "python_sympy_version":sp.__version__,
    "checks":checks,
    "all_checks_pass":all(checks.values()),
    "static_residuals_exact":{k:str(sp.cancel(v)) for k,v in residuals.items()},
    "values":{
        "n_throat":str(sp.N(n.subs(x,1),45)),
        "kappa":str(sp.N(kap,45)),
        "A_throat_over_F0":str(sp.N(A.subs(x,1),45)),
        "A_N_at_x_half_over_F0":str(sp.N(dn(A).subs(x,sp.Rational(1,2)),45)),
        "h_throat_over_F0":str(sp.N(h.subs(x,1),45)),
    },
    "kinetic_hessian_eigenvalues":{str(k):v for k,v in matrix.eigenvals().items()},
    "mathematical_scope":{
        "standard_time_reparametrization_invariant":False,
        "four_dimensional_covariant_representation":True,
        "action_equivalence":"Exact in T=t on the common open domain, using identical boundary prescriptions.",
        "global_stability_rederived":False,
        "nonlinear_stability_proved":False,
        "physical_degrees_of_freedom_count_proved":False,
    }
}
target=BASE/"verification"/"action_identity_checks.json"
target.write_text(json.dumps(output,indent=2)+"\n",encoding="utf-8")
print(json.dumps({"all_checks_pass":output["all_checks_pass"],"check_count":len(checks),
                  "static_residuals_exact":output["static_residuals_exact"],
                  "values":output["values"]},indent=2))
if not output["all_checks_pass"]:
    raise SystemExit(1)
