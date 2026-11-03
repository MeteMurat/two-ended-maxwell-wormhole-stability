"""Exact local expansion checks; no spectral or numerical stability computation."""
from pathlib import Path
import json
import sympy as s

eps = s.symbols('eps')
h11,h22,h33,h12,h13,h23=s.symbols('h11 h22 h33 h12 h13 h23')
H=s.Matrix([[h11,h12,h13],[h12,h22,h23],[h13,h23,h33]])
B=s.Matrix(s.symbols('B1 B2 B3')); b=s.Matrix(s.symbols('b1 b2 b3'))
N,n=s.symbols('N n')
def skew(v):
    return s.Matrix([[0,v[2],-v[1]],[-v[2],0,v[0]],[v[1],-v[0],0]])
F=skew(B); fpert=skew(b)
I=s.eye(3)
g0,g1,g2=I,-H,H*H/2
F0,F1=F,fpert
tr=H.trace()
# F_ij F_kl g^ik g^jl. Coefficients formed directly, without a cofactor shortcut.
def contract(A,C,G,J):
    return sum(A[i,j]*C[k,l]*G[i,k]*J[j,l]
               for i in range(3) for j in range(3)
               for k in range(3) for l in range(3))
c0=contract(F0,F0,g0,g0)
c1=(contract(F1,F0,g0,g0)+contract(F0,F1,g0,g0)
    +contract(F0,F0,g1,g0)+contract(F0,F0,g0,g1))
c2=(contract(F1,F1,g0,g0)
    +contract(F1,F0,g1,g0)+contract(F1,F0,g0,g1)
    +contract(F0,F1,g1,g0)+contract(F0,F1,g0,g1)
    +contract(F0,F0,g2,g0)+contract(F0,F0,g0,g2)
    +contract(F0,F0,g1,g1))
direct=N*(c2+tr*c1/2+tr**2*c0/8)/4+n*(c1+tr*c0/2)/4
D=H-tr*I/2
formula=N*(b.dot(b)+2*b.dot(D*B)+B.dot(D*D*B)/2)/2+n*(2*B.dot(b)+B.dot(D*B))/2
checks={'full_symmetric_metric_Maxwell_quadratic_expansion':s.expand(direct-formula)==0}
zeta=s.symbols('zeta')
conformal={h11:2*zeta,h22:2*zeta,h33:2*zeta,h12:0,h13:0,h23:0,**dict.fromkeys(b,0)}
checks['magnetic_conformal_restriction']=s.expand(formula.subs(conformal)-N*B.dot(B)*zeta**2/4+n*B.dot(B)*zeta/2)==0
S,r1,r2,X0,X1,X2,d1,d2=s.symbols('S r1 r2 X0 X1 X2 d1 d2')
f,fN,fNN,w,wN,wNN,h,hN,hNN,U,UN,UNN=s.symbols('f fN fNN w wN wNN h hN hNN U UN UNN')
ft=f+eps*fN*n+eps**2*fNN*n**2/2
wt=w+eps*wN*n+eps**2*wNN*n**2/2
ht=h+eps*hN*n+eps**2*hNN*n**2/2
Ut=U+eps*UN*n+eps**2*UNN*n**2/2
Rt=S+eps*r1+eps**2*r2
Xt=X0+eps*X1+eps**2*X2
volume=1+eps*d1+eps**2*d2
expanded=s.expand(volume*(ft*Rt-wt*Rt**2+ht*Xt-Ut)).coeff(eps,2)
Phi=f-2*w*S
V0=f*S-w*S**2-U
VN=fN*S-wN*S**2-UN
VNN=fNN*S-wNN*S**2-UNN
expected=Phi*r2-w*r1**2+(fN-2*wN*S)*n*r1+VNN*n**2/2+h*X2+hN*n*X1+hNN*X0*n**2/2+d1*(Phi*r1+(VN+hN*X0)*n+h*X1)+d2*(V0+h*X0)
checks['full_gravitational_configuration_density']=s.expand(expanded-expected)==0
cv,cvN,j1,j2=s.symbols('cv cvN j1 j2')
pen=s.expand(volume*(cv+eps*cvN*n)*(eps*j1+eps**2*j2)**2)
checks['invariant_square_epsilon2_coefficient']=s.expand(pen.coeff(eps,2)-cv*j1**2)==0
checks['literal_Hessian_factor_two']=s.diff(pen,eps,2).subs(eps,0)==2*cv*j1**2
detexpand=s.expand((I+eps*H+eps**2*H*H/2).det())
checks['exponential_metric_volume_coefficient']=s.expand(detexpand.coeff(eps,2)-tr**2/2)==0
out={'scope':'Exact arbitrary symmetric metric / arbitrary Maxwell magnetic expansion, generic coefficient jets, invariant-square normalization. No mode inequality rerun.','checks':{k:bool(v) for k,v in checks.items()},'all_checks_pass':all(checks.values())}
Path(__file__).with_name('full_quadratic_expansion_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
assert out['all_checks_pass']
