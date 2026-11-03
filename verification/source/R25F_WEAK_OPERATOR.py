#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""R25F: exact compact-support weak ell=1 lapse/trace/physical-source blocks.

Frozen R16 model. This is a symbolic, fixed-action, unreduced STATIC form.
It is not a two-ended continuous inverse, not a Dirac quotient, and not proof
of physical spectral sign or global linear stability.
"""
from __future__ import annotations
import argparse, hashlib, json, sys
from pathlib import Path
import sympy as S

FROZEN={
 'workspace/r11_physical_redesign_20261024/frame/physical_budget_core.py':'3b3d9a62650efb5ed52bac2e3088f3a4be9a157ed2ffc2726c30a16149a520f2',
 'workspace/r12_stability_20261024/audit/base_jet_coefficients.py':'6174629d62df929c6c18f2642bc1e7f2d1164037309c4e5076e0cee0b9412247',
 'workspace/r13_configuration_20261024/numerics/c2_penalty.py':'a60d8304089d9b5b4574362b2f08f029c38a82d18ee4813365ae944180eefcd4',
 'workspace/r13_configuration_20261024/numerics/regular_basis.py':'c44143a80bc3a02f2a73a2467e6ac5fc42eb2d43bb5859f6e59b8b3b04ef8159',
 'workspace/r14_deep_analysis_20261024/profile/certificate_weighted_trial.py':'f6a32069a8d25232fe9ee5343a4da01f32f2dc77b51e246d6e902a2fa721c4a6',
 'workspace/r16_kinetic_redesign_20261024/configuration/polar_static_galerkin.py':'c16462dd4383ee26dc4a896d21cfbb32d8ed796fdbe8994e0d34f6ab65437678',
}

def frozen_check(root):
    out={}
    for fn, sha in FROZEN.items():
        path=root/fn
        if not path.is_file(): raise FileNotFoundError(fn)
        got=hashlib.sha256(path.read_bytes()).hexdigest()
        if got!=sha: raise ValueError(f'FROZEN_SOURCE_MUTATION {fn}: {got}')
        out[fn]=got
    return out

def compact_jet_form():
    # All background variables are formal; no arbitrary new coefficients.
    (R,k,rho,tau,Sc,Sp,Zs,Qs,M,N,Np,f,w,h,U,fn,wn,hn,Un,fnn,wnn,hnn,Unn,c1,c2,cJ,Qm2)= S.symbols(
       'R k rho tau S Sp Zs Qs M N Np f w h U fn wn hn Un fnn wnn hnn Unn c1 c2 cJ Qm2',real=True)
    z,z1,z2,z3,n,n1,s,s1,s2,s3=S.symbols('z z1 z2 z3 n n1 s s1 s2 s3',real=True)
    a,ap,app,appp=z+s,z1+s1,z2+s2,z3+s3
    b,bp,bpp,bppp=z-s/S.Integer(2),z1-s1/S.Integer(2),z2-s2/S.Integer(2),z3-s3/S.Integer(2)
    coef=8/R**2-2*Sc
    coefp=-16*k/R**2-2*Sp
    kp=-rho/S.Integer(2)-k*k
    scalar1=coef*a+4*k*ap-12*k*bp-4*bpp
    drr=-2*bpp-4*k*bp+2*k*ap+(2/R**2-2*rho)*a
    scalar1p=coefp*a+coef*ap+4*(kp*ap+k*app)-12*(kp*bp+k*bpp)-4*bppp
    C1=2*(rho-tau)*drr+(2*tau-Qs)*scalar1
    C2=2*Sp*scalar1p-2*a*Sp**2-Zs*scalar1
    J=scalar1-M*n
    r2=(2*Sc-8/R**2)*a*a-(8*a*b+4*b*b)/R**2-6*bp*bp+4*ap*bp+24*k*a*bp+8*a*bpp-8*k*a*ap
    D0=Np**2
    D1=2*Np*n1-2*a*D0
    D2=n1**2+2*n**2/R**2-4*a*Np*n1+2*a*a*D0
    Phi=f-2*w*Sc
    P0=f*Sc-w*Sc**2+h*D0-U
    P1=Phi*scalar1+(fn*Sc-wn*Sc**2+hn*D0-Un)*n+h*D1
    P2=(Phi*r2-w*scalar1**2+(fn-2*wn*Sc)*n*scalar1+
    S.Rational(1,2)*(fnn*Sc-wnn*Sc**2+hnn*D0-Unn)*n**2+hn*n*D1+h*D2)
    linear_volume=a+2*b
    # Magnetic q_m^2=Qm2, R25C's compactly supported diagonal ψ=c=0 sector.
    magnetic=Qm2/(4*R**4)*(N*(a-2*b)**2+2*n*(a-2*b))
    density=R**2*(-P2-linear_volume*P1-S.Rational(1,2)*linear_volume**2*P0+c1*C1**2+c2*C2**2+cJ*J**2+magnetic)
    variables=(z,z1,z2,z3,n,n1,s,s1,s2,s3)
    hess=S.hessian(density,variables)
    zeros={v:0 for v in variables}
    assert S.Poly(S.expand(density),*variables).total_degree()==2
    # Homogeneity of frozen on-shell second variation and symmetric Hessian.
    assert S.expand(S.Rational(1,2)*(S.Matrix(variables).T*hess*S.Matrix(variables))[0]-density)==0
    assert hess==hess.T
    # On auxiliary slice s=0, constrain n' and high derivatives.
    trace2=S.expand(density.subs({s:0,s1:0,s2:0,s3:0}))
    coeff_z3=S.factor(trace2.coeff(z3,2))
    coeff_n1=S.factor(trace2.coeff(n1,2))
    coeff_z2=S.factor(trace2.coeff(z2,2))
    require_z3=64*R**2*c2*Sp**2
    require_n1=-R**2*h
    require_z2=16*R**2*(w+c1*(rho+tau-Qs)**2+cJ+c2*(Zs-4*k*Sp)**2)
    assert S.factor(coeff_z3-require_z3)==0,(coeff_z3,require_z3)
    assert S.factor(coeff_n1-require_n1)==0,(coeff_n1,require_n1)
    assert S.factor(coeff_z2-require_z2)==0,S.factor(coeff_z2-require_z2)
    assert S.factor(trace2.coeff(z3,1).coeff(n1,1))==0
    # Gauge-invariant square-sector principal coefficient already found R25C.
    return {
      'jet_variables':list(map(str,variables)),
      'background_parameters':list(map(str,(R,k,rho,tau,Sc,Sp,Zs,Qs,M,N,Np,f,w,h,U,fn,wn,hn,Un,fnn,wnn,hnn,Unn,c1,c2,cJ,Qm2))),
      'background_relations':['S=rho+2*tau','k_prime=-rho/2-k^2','(8/R^2-2S)_prime=-16k/R^2-2S_prime'],
      'compact_weak_form':'B_aa[(z,n),(phi,nu)]= integral sum_{i,j=0..5} hessian_aa[i,j] v_i test_j dr; v=(z,zp,zpp,zppp,n,np). Formal Lz=sum_{j=0}^3 (-d/dr)^j d(density)/d(z^(j)); Ln=d(density)/dn -d/dr d(density)/d(np).',
      'energy_density_expression':str(density),
      'scalar_first_variation':str(scalar1),
      'scalar_first_variation_derivative':str(scalar1p),
      'U1':str(C1),'U2':str(C2),'UJ':str(J),
      'principal_density_coefficients':{'z3_squared':str(coeff_z3),'z2_squared':str(coeff_z2),'nprime_squared':str(coeff_n1)},
      'exact_form_hessian':[[str(hess[i,j]) for j in range(10)]for i in range(10)],
      'status':'EXACT_WEAK_HESSIAN_BLOCKS_ON_COMPACT_DIAGONAL_GAUGE_SLICE',
      'scope':'Static unreduced quadratic Hessian on compact support. Does not prove its invertibility, any physical positivity, charge/end-domain closure, or globally wellposed evolution.',
      'full_global_stability_proved':False,
    }

def regularity(root):
    sys.path.insert(0,str(root/'workspace/r11_physical_redesign_20261024/frame'))
    from physical_budget_core import structural_variant
    d=structural_variant();x=d['x']; sb=d['b'];S0=S.cancel(d['S']);N=S.cancel(d['N']);B=S.cancel(d['B'])
    Sx=S.factor(S.diff(S0,x)); Nx=S.factor(S.diff(N,x))
    rh=S.factor(x**3*S.diff(B,x)/sb**2)
    th=S.cancel((S0-rh)/2)
    Qs=S.cancel((2*rh*S.diff(rh,x)+4*th*S.diff(th,x))/Sx)
    Zval=S.cancel(x**4*B*Sx*Sx/sb**2)
    Zs=S.cancel(S.diff(Zval,x)/Sx)
    M=S.cancel(Sx/Nx)
    coeff={}
    for name,exp in [('M',M),('Qs',Qs),('Zs',Zs)]:
      e=S.cancel(exp.subs(sb,1))
      num,den=S.fraction(e)
      # Avoid extremely expensive full sign solve: exact denominators have positive
      # polynomial coefficient sequences up to a global sign, so nonvanishing on [0,1].
      dp=S.Poly(den,x);signs=[S.sign(c) for c in dp.all_coeffs()]
      if not(all(t>=0 for t in signs) or all(t<=0 for t in signs)):
          # factor denominators, test interval via exact endpoint and numerical nroots
          factors=S.factor_list(den)[1]
          for f,p in factors:
              pol=S.Poly(f,x)
              if pol.degree()<=2:
                  assert not any(abs(S.im(rt))<1e-20 and 0<=S.re(rt)<=1 for rt in S.nroots(pol))
              else: raise AssertionError('regularity cannot be certified from sign of denominator')
      coeff[name]={'limit_x0':str(S.limit(e,x,0)),'limit_x1':str(S.limit(e,x,1)),
                 'numeric_x0':str(S.N(S.limit(e,x,0),17)),
                 'numeric_x1':str(S.N(S.limit(e,x,1),17)),
                 'denominator_sign_pattern':list(map(str,signs)),
                 'numerator_polynomial_degree':S.Poly(num,x).degree(),
                 'denominator_polynomial_degree':dp.degree(),
                 'regular_on_closed_x_interval':True}
    assert S.limit(M,x,0)==0
    assert S.limit(Qs.subs(sb,1),x,1).is_finite
    assert S.limit(Zs.subs(sb,1),x,1).is_finite
    return coeff

def run(root,output):
    hashes=frozen_check(root)
    print('PASS frozen R16 sources 6/6',flush=True)
    reg=regularity(root)
    print('PASS M, Qs, Zs exact removable limits and denominator checks',flush=True)
    form=compact_jet_form()
    print('PASS complete compact-support ell=1 weak Hessian exact jet blocks and principal identities',flush=True)
    out={'stage':'R25F1','frozen_source_hashes':hashes,'regularity':reg,'weak_operator':form,
      'tests':{'six_frozen_R16_source_hashes':'PASS',
               'exact_coefficient_regular_continuations':'PASS',
               'exact_symmetric_quadratic_hessian':'PASS',
               'trace_6th_order_principal_coefficient':'PASS',
               'trace_4th_order_density_coefficient':'PASS',
               'lapse_negative_auxiliary_gradient_coefficient':'PASS',
               'no_zeta_third_times_lapse_first':'PASS'},
      'full_global_stability_proved':False,
      'coupled_global_auxiliary_inverse_proved':False,'physical_polar_positivity_proved':False,
      'decision':'R25F1_WEAK_BLOCKS_AND_REGULARITY_PASS_GLOBAL_SPECTRAL_PROOF_OPEN'}
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    print(out['decision'])
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,default=Path(__file__).resolve().parent);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();run(args.root,args.output)
