"""Bind an independent conformal expansion to actual general-L weak sources.

The derivation uses the exact conformal curvature transformation and the
standard Maxwell magnetic energy, and compares the full quadratic jet
polynomial with the archived all-term general-L source and its original
ell=1 compact weak ancestor. L is symbolic: no finite sample is used.
No spectral/inverse calculation is performed. Requires only SymPy and the
three source files supplied in source/ (or explicit CLI source arguments).
"""
from pathlib import Path
import argparse
import ast
import importlib.util
import json
import hashlib
import sympy as sp

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
archive=BASE/"stability_source/R16_FULL_GLOBAL_LINEAR_20261029"
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--weak-source",type=Path)
parser.add_argument("--general-source",type=Path)
parser.add_argument("--angular-source",type=Path)
parser.add_argument("--output",type=Path,default=HERE/"conformal_source_binding_checks.json")
args=parser.parse_args()
def pick_source(explicit,bundled,original):
    return explicit or (bundled if bundled.is_file() else original)
SOURCE=pick_source(args.weak_source,HERE/"source/R25F_WEAK_OPERATOR.py",archive/"prior/R25F2L_R2/SCIENCE/R25F_WEAK_OPERATOR.py")
GENERAL=pick_source(args.general_source,HERE/"source/monopole_root_general_form.py",archive/"research/monopole_root_general_form.py")
ANGULAR=pick_source(args.angular_source,HERE/"source/lowell_graph_generalize.py",archive/"research/lowell_graph_generalize.py")
def load_module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    result=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result
module=load_module("archived_weak_form",SOURCE)
general_module=load_module("archived_general_form",GENERAL)
record=module.compact_jet_form()
names=record["background_parameters"]+record["jet_variables"]
symbols={name:sp.Symbol(name,real=True) for name in names}
R,k,rho,tau,S,Sp,Zs,Qs,M,N,Np,f,w,h,U,fn,wn,hn,Un,fnn,wnn,hnn,Unn,c1,c2,cJ,q2 = [
    symbols[name] for name in record["background_parameters"]
]
z,z1,z2,z3,n,n1,s,s1,s2,s3 = [symbols[name] for name in record["jet_variables"]]
L=sp.Symbol("L",nonnegative=True)
lap=z2+2*k*z1-L*z/R**2
lapprime=z3+2*k*z2+2*(-rho/2-k*k)*z1-L*z1/R**2+2*L*k*z/R**2
gradz=z1*z1+L*z*z/R**2
gradn=n1*n1+L*n*n/R**2
X0=Np*Np
dR=-2*S*z-4*lap
dRp=-2*Sp*z-2*S*z1-4*lapprime
dRrr=-2*z2-2*k*z1+(L/R**2-2*rho)*z
C1=2*(rho-tau)*dRrr+(2*tau-Qs)*dR
C2=2*Sp*dRp-2*z*Sp**2-Zs*dR
J=dR-M*n

# Independent expansion using gamma(e)=exp(2e*z) gamma_bar:
# R(e)=exp(-2e*z)[S-4e*Delta(z)-2e^2|Dz|^2],
# sqrt gamma(e)=exp(3e*z)sqrt gamma_bar,
# |DN(e)|^2=exp(-2e*z)[X0+2e*Np*n1+e^2|Dn|^2].
ep=sp.Symbol("epsilon")
trunc=lambda expr:sp.series(expr,ep,0,3).removeO().expand()
curvature=trunc(sp.exp(-2*ep*z)*(S-4*ep*lap-2*ep**2*gradz))
gradient=trunc(sp.exp(-2*ep*z)*(X0+2*ep*Np*n1+ep**2*gradn))
coef=lambda a,a1,a2:a+ep*a1*n+ep**2*a2*n*n/2
V=coef(f,fn,fnn)*curvature-coef(w,wn,wnn)*curvature**2+coef(h,hn,hnn)*gradient-coef(U,Un,Unn)
I2=trunc(sp.exp(3*ep*z)*V).coeff(ep,2)
Qmag=q2/(4*R**4)*(N*z*z-2*n*z)
independent=sp.expand(R**2*(-I2+c1*C1*C1+c2*C2*C2+cJ*J*J+Qmag))
archived=sp.sympify(record["energy_density_expression"],locals=symbols).subs({s:0,s1:0,s2:0,s3:0})
_,general_L,_,general_s,_,general_form=general_module.form()
general_aux=general_form.subs({q:0 for q in general_s})
residual_general=sp.expand(independent-general_aux)
residual_ell1=sp.expand(independent.subs(L,2)-archived)
general_full_ell1_residual=sp.expand(general_form.subs(general_L,2)-sp.sympify(record["energy_density_expression"],locals=symbols))

# Bind the canonical graph's arbitrary-L increment to the actual lowell source.
# We evaluate only nine transparent algebraic assignments from its AST;
# no imports, coefficient construction, pickle loads, integration, or numerical
# verification in that module run. The source's exact graph proof uses these
# very g_L,m_L formulas, also reused by its high-L certificate.
delta=sp.Symbol("delta_L",real=True)
graph=general_aux.subs({n:-z,n1:-z1,c1:0,c2:0,cJ:0})
graph_increment=sp.expand(graph.subs(L,2+delta)-graph.subs(L,2))
A=fn-2*wn*S
D0=-2*f+4*A-h-12*w*S+64*w/R**2
raw_increment=delta*(-32*w*z*z2-64*w*k*z*z1+D0*z*z)+16*w*delta**2*z*z/R**2
residual_raw_increment=sp.expand(graph_increment-raw_increment)

x=sp.Symbol("x",positive=True)
beta=sp.Symbol("beta",real=True)
Bx=sp.Function("B")(x)
Nx=sp.Function("N")(x)
fx=sp.Function("f")(x)
Sx=sp.Function("S")(x)
hx=sp.Function("h")(x)
wx=beta*x*x # exact frozen source w=kappa*F*b^2*x^2
g0,m0=sp.symbols("g_2 m_2",real=True)
env={"s":sp,"x":x,"B":Bx,"N":Nx,"f":fx,"w":wx,"S":Sx,"h":hx,
     "dn":lambda v:sp.diff(v,x)/sp.diff(Nx,x),"delta":delta,"old":{"g":g0,"m":m0}}
source_tree=ast.parse(ANGULAR.read_text(encoding="utf-8"))
source_fn=next(node for node in source_tree.body if isinstance(node,ast.FunctionDef) and node.name=="coefficients")
selected={"Phi","A","Dr2","dcc","dee","D","Dsimple","g","m"}
seen=set()
for node in source_fn.body:
    if isinstance(node,ast.Assign) and len(node.targets)==1 and isinstance(node.targets[0],ast.Name) and node.targets[0].id in selected:
        name=node.targets[0].id
        env[name]=eval(compile(ast.Expression(node.value),str(ANGULAR),"eval"),env)
        seen.add(name)
assert seen==selected, (seen,selected)
dr=lambda value:-x*x*sp.sqrt(Bx)*sp.diff(value,x)
mapping={R:1/x,k:x*sp.sqrt(Bx),w:wx,f:fx,h:hx,S:Sx,
         fn:env["dn"](fx),wn:env["dn"](wx)}
# Integrating a*z*z_rr+b*z*z_r gives -a*z_r^2+(a_rr-b_r)*z^2/2.
Dcanonical=sp.expand(D0.subs(mapping,simultaneous=True)+dr(dr(-32*wx))/2-dr(-64*wx*x*sp.sqrt(Bx))/2)
residual_angular=sp.simplify(Dcanonical-env["D"])
checks={
    "independent_conformal_density_equals_archived_all_term_symbolic_L_density":residual_general==0,
    "independent_conformal_density_equals_archived_all_term_ell1_density":residual_ell1==0,
    "full_general_L_diagonal_form_at_L2_equals_original_compact_form":general_full_ell1_residual==0,
    "raw_arbitrary_L_graph_increment_matches_general_source":residual_raw_increment==0,
    "canonical_angular_mass_matches_actual_lowell_source_D":residual_angular==0,
    "actual_lowell_source_Dsimple_is_exact_for_frozen_w":sp.simplify(env["D"]-env["Dsimple"])==0,
    "actual_lowell_g_L_equals_g2_plus_32w_delta":sp.simplify(env["g"]-g0-32*wx*delta)==0,
    "actual_lowell_m_L_equals_m2_plus_D_delta_plus_16wx2_delta2":sp.simplify(env["m"]-m0-env["D"]*delta-16*wx*x*x*delta**2)==0,
    "conformal_curvature_first_variation":sp.expand(curvature.coeff(ep,1)-dR)==0,
    "lapse_gradient_coefficient_is_negative_in_energy":sp.expand(independent).coeff(n1,2)==-R**2*h,
    "no_lapse_derivative_times_third_metric_derivative":sp.expand(independent).coeff(n1,1).coeff(z3,1)==0,
    "highest_metric_jet_is_weighted_C2":sp.expand(independent).coeff(z3,2)==64*R**2*c2*Sp**2,
}
result={
    "scope":"Exact source binding of conformal/lapse quadratic energy on a compact smooth core for symbolic arbitrary L=ell(ell+1), hence all ell. No global inverse or spectral assertion.",
    "sources":[{"file":path.name,"sha256":hashlib.sha256(path.read_bytes()).hexdigest()} for path in (SOURCE,GENERAL,ANGULAR)],
    "checks":{k:bool(v) for k,v in checks.items()},
    "all_checks_pass":all(checks.values()),
    "residual_symbolic_L_exact":str(residual_general),
    "residual_ell1_exact":str(residual_ell1),
    "residual_full_general_form_at_L2_exact":str(general_full_ell1_residual),
    "residual_arbitrary_L_graph_increment_exact":str(residual_raw_increment),
    "residual_canonical_angular_mass_exact":str(residual_angular),
    "normalization":"Q is epsilon^2 coefficient. Its literal Hessian is 2 times its polarization matrix.",
    "full_bridge_measure":"r in R and integral |Y_lm|^2 dOmega=1",
}
target=args.output
target.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
print(json.dumps(result,indent=2))
if not result["all_checks_pass"]:
    raise SystemExit(1)
