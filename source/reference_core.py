"""One Maxwell-budget core at fixed Q=1e-60; no parameter scan.

This uses the polynomial-w structural variant, fixed a=1e-8, and the same
B,N reconstruction. b remains a fixed length in the action; the numerical
physical budget uses b=2e9 m. Maxwell is normal and nonzero but negligible;
the modified-gravity sector supports the geometry. The geometric mass is
not removed. Full constrained stability is NOT certified by this module.
All older seed modules and numerical witnesses remain unchanged.
"""
import sys
try:
    import sympy as sp
except ImportError:
    sys.path.insert(0,'/tmp/wormhole_symbolics')
    import sympy as sp

def symbolic_seed(freeze=True):
    x=sp.symbols('x',nonnegative=True)
    a,Q,b,F=sp.symbols('a Q b F',positive=True)
    aa=sp.Rational(1,10**8) if freeze else a
    qq=sp.Rational(1,10**60) if freeze else Q
    B2=qq*(aa+2)/(4*(2-aa))-aa/32
    d2=sp.Rational(1,2)+B2
    B=(1-x)*(1+x/2+d2*x**2)
    z2=qq/16+aa/128+d2/4-sp.Rational(5,32)
    z3=-(32*qq*aa-56*qq+4*aa**2+128*aa*d2-87*aa+544*d2+428)/7680
    N=1-x/4+z2*x**2+z3*x**3
    flare=(sp.Rational(3,2)+d2)/2
    g=x**6*(2*d2*x-B2)
    numerator=(1+flare-qq/2)*N.subs(x,1)-flare*sp.diff(N,x).subs(x,1)
    kappa=sp.factor(numerator/(4*(flare*sp.diff(g,x).subs(x,1)-(1+flare)*g.subs(x,1))))
    f=F*N
    S=-2*x**4*(2*d2*x-B2)/b**2
    w=kappa*F*b*b*x*x
    Phi=sp.factor(f-2*w*S)
    D=x**4*B/b**2
    E=sp.diff(D,x)/2
    rx=-x**3*B/b**2
    Rrr=x**3*sp.diff(B,x)/b**2
    Rtheta=(1-B+x*sp.diff(B,x)/2)*x**2/b**2
    Nprime2=sp.diff(N,x)**2*D
    Phi2=sp.diff(Phi,x,2)*D+sp.diff(Phi,x)*E
    H=sp.factor(Phi*(Rtheta-Rrr)+Phi2-rx*sp.diff(Phi,x)-N*qq*F*x**4/(2*b**2))
    h=sp.factor(sp.cancel(H/Nprime2))
    U=sp.factor(-N*qq*F*x**4/(2*b**2)-2*Phi*Rrr+f*S-w*S*S-4*rx*sp.diff(Phi,x)-H)
    return dict(x=x,a=a,Q=Q,b=b,F=F,a_value=aa,Q_value=qq,B=B,B2=B2,d2=d2,
                flare=flare,N=N,z2=z2,z3=z3,g=g,kappa=kappa,f=f,S=S,w=w,Phi=Phi,
                D=D,E=E,rx=rx,Rrr=Rrr,Rtheta=Rtheta,Nprime2=Nprime2,
                Phi2=Phi2,H=H,h=h,U=U)

# Compatibility with the independent original-constraint evaluation.
def structural_variant():
    return symbolic_seed(freeze=True)

if __name__=='__main__':
    from pathlib import Path
    import json,hashlib
    d=symbolic_seed();x,b,F,Q=d['x'],d['b'],d['F'],d['Q_value']
    N,f,S,w,Phi,h,U=(d[k] for k in ['N','f','S','w','Phi','h','U'])
    Nx=sp.diff(N,x);dN=lambda e:sp.diff(e,x)/Nx
    lapN=sp.diff(N,x,2)*d['D']+Nx*d['E']+2*d['rx']*Nx
    lapse=sp.factor(dN(f)*S-dN(w)*S*S-dN(h)*d['Nprime2']-2*h*lapN-dN(U)-Q*F*x**4/(2*b*b))
    rr=sp.factor(Phi*d['Rrr']-(f*S-w*S*S-U)/2+2*d['rx']*sp.diff(Phi,x)+d['H']/2+N*Q*F*x**4/(4*b*b))
    theta=sp.factor(Phi*d['Rtheta']-(f*S-w*S*S-U)/2+d['Phi2']+d['rx']*sp.diff(Phi,x)-d['H']/2-N*Q*F*x**4/(4*b*b))
    hnum,hden=sp.fraction(sp.cancel(h/F))
    checks={
      'radial_equation':rr==0,'angular_equation':theta==0,'lapse_equation':lapse==0,
      'B2_negative':d['B2']<0,'d2_positive':d['d2']>0,
      'throat_flare_positive':d['flare']>0,'kappa_positive':d['kappa']>0,
      'N_x_all_coefficients_negative':all(c<0 for c in sp.Poly(Nx,x).all_coeffs()),
      'N_min_above_627_over_1000':N.subs(x,1)>sp.Rational(627,1000),
      'h_numerator_all_coefficients_positive':all(c>0 for c in sp.Poly(hnum,x).all_coeffs()),
      'h_denominator_all_coefficients_positive':all(c>0 for c in sp.Poly(hden,x).all_coeffs()),
      'h_flat':sp.factor(sp.limit(h,x,0)-d['a_value']*F)==0,
      'h_N_flat':sp.factor(sp.limit(dN(h),x,0)+d['a_value']*F)==0,
      'w_at_flat':sp.limit(w,x,0)==0,'w_N_at_flat':sp.limit(dN(w),x,0)==0,
      'U_terms_through_x5_zero':all(sp.expand(U*b*b/F).coeff(x,j)==0 for j in range(6)),
    }
    assert all(checks.values()),checks
    output={'scope':'One fixed Maxwell-budget core. Exact background/continuous signs only. Full constrained stability is not certified; the separate invariant-square addition needs its own physical-energy analysis.',
      'fixed_parameters':{'a':'1e-8','Q':'1e-60','b_physical_m':'2e9'},
      'selection_reason':'Joint budgets on actual total Maxwell proper energy and flux, not a geometry or coefficient scan. The modified-gravity sector supports the throat; Maxwell is nonzero, normal, and negligible.',
      'numbers':{'N0':str(sp.N(N.subs(x,1),45)),
          'kappa_w':str(sp.N(d['kappa'],45)),
          'Phi0_over_F':str(sp.N((Phi/F).subs(x,1),45)),
          'h0_over_F':str(sp.N((h/F).subs(x,1),45)),
          'U6':str(sp.N(sp.expand(U*b*b/F).coeff(x,6),45))},
      'formulas':{k:str(d[k]) for k in ['B','B2','d2','N','g','kappa','w','Phi','h','U']},
      'checks':{k:bool(v) for k,v in checks.items()},'all_static_checks_pass':True,
      'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (Path(__file__).resolve().parent/'PHYSICAL_BUDGET_CORE_STATIC_CHECKS.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({'numbers':output['numbers'],'checks':output['checks']},indent=2))
