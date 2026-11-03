"""Exact L-dependent diagonal static R16 energy coefficient, scratch derivation.

This is an unreduced static energy, not a physical stability certificate.
All equations are transcribed from the frozen polar_static_galerkin assembler.
"""
from pathlib import Path
import sys
import sympy as sp

BASE = Path(__file__).resolve().parents[1] / 'prior/R25F2L_R2/SCIENCE'
sys.path.insert(0, str(BASE))

def form():
    names = 'R k rho tau S Sp Qs Zs M N Np f fn fnn w wn wnn h hn hnn U Un Unn c1 c2 cJ Qm2'
    d = {name: sp.Symbol(name, real=True) for name in names.split()}
    L = sp.Symbol('L', nonnegative=True)
    z = sp.symbols('z z1 z2 z3', real=True)
    s = sp.symbols('s s1 s2 s3', real=True)
    n, n1 = sp.symbols('n n1', real=True)
    R,k,rho,tau,S,Sp,Qs,Zs,M,N,Np,f,fn,fnn,w,wn,wnn,h,hn,hnn,U,Un,Unn,c1,c2,cJ,Qm2 = [d[key] for key in names.split()]
    a, a1 = z[0]+s[0], z[1]+s[1]
    b, b1, b2 = z[0]-s[0]/2, z[1]-s[1]/2, z[2]-s[2]/2
    dr1 = (2*L/R**2-2*(S-2/R**2))*a + 4*k*a1 + (2*L-4)/R**2*b-12*k*b1-4*b2
    # Along the fixed background R'=kR, k'=-rho/2-k², S'=Sp.
    kp = -rho/2-k*k
    D = lambda e: sp.diff(e,R)*k*R+sp.diff(e,k)*kp+sp.diff(e,S)*Sp+sum(sp.diff(e,z[j])*z[j+1]+sp.diff(e,s[j])*s[j+1] for j in range(3))
    dr1p = D(dr1)
    drr = -2*b2-4*k*b1+2*k*a1+(-2*rho+L/R**2)*a
    C1 = 2*(rho-tau)*drr+(2*tau-Qs)*dr1
    C2 = 2*Sp*dr1p-2*Sp**2*a-Zs*dr1
    J = dr1-M*n
    X1 = 2*Np*n1-2*Np**2*a
    Phi = f-2*w*S
    Ir2 = Phi*((4-4*L)/R**2*b*b-4*L/R**2*a*b+(-2*L/R**2+2*(S-2/R**2))*a*a-6*b1*b1+4*a1*b1+24*k*a*b1+8*a*b2-8*k*a*a1)
    V0=f*S-w*S*S-U
    Vn=fn*S-wn*S*S-Un
    Vnn=fnn*S-wnn*S*S-Unn
    d1=a+2*b
    P0=V0+h*Np*Np
    P1=Phi*dr1+(Vn+hn*Np*Np)*n+h*X1
    I=Ir2-w*dr1**2+(fn-2*wn*S)*n*dr1+Vnn*n*n/2
    I+=h*n1*n1-4*h*Np*a*n1+2*h*Np*Np*a*a+h*L*n*n/R**2+hn*n*X1+hnn*Np*Np*n*n/2
    I+=d1*P1+P0*d1*d1/2
    Imag=-Qm2*N*(a-2*b)**2/(4*R**4)-Qm2*n*(a-2*b)/(2*R**4)
    density=sp.expand(R**2*(-I-Imag+c1*C1**2+c2*C2**2+cJ*J**2))
    return d,L,z,s,(n,n1),density

def verify_ell1():
    from R25F_WEAK_OPERATOR import compact_jet_form
    d,L,z,s,n,energy=form();known=compact_jet_form()
    allsyms={**d,**{str(q):q for q in z+s+n}}
    original=sp.sympify(known['energy_density_expression'],locals=allsyms)
    difference=sp.expand(energy.subs(L,2)-original)
    assert difference==0, sp.factor(difference)
    print('GENERAL_L_EXACT_FORM_MATCHES_FROZEN_ELL1',flush=True)

if __name__=='__main__':verify_ell1()
