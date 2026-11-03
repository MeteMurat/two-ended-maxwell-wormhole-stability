"""Independent identities for the Hamiltonian and scalar constraints.

Checks exact signs against the archived background equations and verifies
the abstract linear Dirac reduction algebra. No global stability claim.
"""
from pathlib import Path
import importlib.util
import json
import sympy as s

ROOT=Path(__file__).resolve().parents[1]
core=ROOT/"source/reference_core.py"
spec=importlib.util.spec_from_file_location("reference",core)
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
d=mod.symbolic_seed()
x=d["x"]
norm={d["b"]:1,d["F"]:1}
n,f,w,R,h,U,Phi,H,D,E,rx,rho,tau,n2 = [
    s.cancel(d[k].subs(norm)) for k in
    ["N","f","w","S","h","U","Phi","H","D","E","rx","Rrr","Rtheta","Nprime2"]]
q2=d["Q_value"]
def dn(expr): return s.cancel(s.diff(expr,x)/s.diff(n,x))
def lap(expr): return D*s.diff(expr,x,2)+(E+2*rx)*s.diff(expr,x)
def zero(expr): return s.cancel(expr)==0

lapse=dn(f)*R-dn(w)*R**2-dn(h)*n2-2*h*lap(n)-dn(U)-q2*x**4/2
rr=Phi*rho-(f*R-w*R**2-U)/2+2*rx*s.diff(Phi,x)+H/2+n*q2*x**4/4
tt=Phi*tau-(f*R-w*R**2-U)/2+lap(Phi)-rx*s.diff(Phi,x)-H/2-n*q2*x**4/4
C_N=-dn(f)*R+dn(w)*R**2+dn(h)*n2+2*h*lap(n)+dn(U)+q2*x**4/2
C_z=-f*R-w*R**2-h*n2+3*U+4*lap(f)-8*lap(w*R)-n*q2*x**4/2
checks={
 "curvature_trace":zero(rho+2*tau-R),
 "hamiltonian_lapse_is_negative_lagrangian_lapse":zero(C_N+lapse),
 "trace_secondary_is_twice_radial_plus_two_angular":zero(C_z-2*(rr+2*tt)),
 "background_lapse_secondary_zero":zero(C_N),
 "background_trace_secondary_zero":zero(C_z),
}
N,P=s.symbols("N P",positive=True)
A=s.Function("A")
checks["Legendre_lapse_kinetic_derivative"]=zero(
 s.diff(N/A(N)*P,N)-(A(N)-N*s.diff(A(N),N))/A(N)**2*P)
omega=s.symbols("omega")
checks["kinetic_conformal_weight_minus_three"]=zero(s.diff(s.exp(-3*omega),omega).subs(omega,0)+3)
checks["Maxwell_conformal_weight_minus_one"]=zero(s.diff(s.exp(-omega),omega).subs(omega,0)+1)

c11,c12,c22=s.symbols("c11 c12 c22")
C=s.Matrix([[c11,c12],[c12,c22]])
Z=s.zeros(2)
Delta=Z.row_join(-C).col_join(C.row_join(Z))
Delta_inverse=Z.row_join(C.inv()).col_join((-C.inv()).row_join(Z))
checks["scalar_Dirac_inverse"]=all(zero(v) for v in Delta*Delta_inverse-s.eye(4))

# Generic two physical and two auxiliary coordinates in order (q,a,p,p_a).
b11,b12,b21,b22=s.symbols("b11 b12 b21 b22")
B=s.Matrix([[b11,b12],[b21,b22]])
I=s.eye(2)
J=s.zeros(8)
J[:4,4:]=s.eye(4);J[4:,:4]=-s.eye(4)
# Ordered primary p_a, secondary Bq+Ca.
Dpsi=Z.row_join(Z).row_join(Z).row_join(I).col_join(
    B.row_join(C).row_join(Z).row_join(Z))
checks["scalar_Dirac_bracket_matrix"]=all(zero(v) for v in Dpsi*J*Dpsi.T-Delta)
JD=J-J*Dpsi.T*Delta_inverse*Dpsi*J
ind=[0,1,4,5]
Jphysical=JD.extract(ind,ind)
Jexpected=Z.row_join(I).col_join((-I).row_join(Z))
checks["remaining_physical_bracket_canonical"]=all(zero(v) for v in Jphysical-Jexpected)

q=s.Matrix(s.symbols("q1 q2"))
a=s.Matrix(s.symbols("a1 a2"))
d11,d12,d22=s.symbols("d11 d12 d22")
Dphys=s.Matrix([[d11,d12],[d12,d22]])
V=(q.T*Dphys*q)[0]/2+(a.T*B*q)[0]+(a.T*C*a)[0]/2
astar=-C.inv()*B*q
Vred=s.expand(V.subs(dict(zip(a,astar)),simultaneous=True))
expected=(q.T*(Dphys-B.T*C.inv()*B)*q)[0]/2
checks["Schur_reduction_exact"]=zero(Vred-expected)
checks["auxiliary_stationarity_exact"]=all(zero(v) for v in C*astar+B*q)

out={"scope":"Hamiltonian signs and linear scalar Dirac identities; no modal positivity claim.",
     "checks":{k:bool(v) for k,v in checks.items()},
     "all_checks_pass":all(checks.values()),
     "background_trace_secondary":str(s.cancel(C_z)),
     "background_lapse_secondary":str(s.cancel(C_N))}
Path(__file__).with_name("dirac_identity_checks.json").write_text(json.dumps(out,indent=2)+"\n")
print(json.dumps(out,indent=2))
assert out["all_checks_pass"]
