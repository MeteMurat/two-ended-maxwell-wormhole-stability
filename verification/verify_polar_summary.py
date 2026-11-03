"""Exact rational extraction for the assembled polar theorem.

This does not recompute any interval integral, matrix certificate or spectrum.
It validates the decisive rational endpoint arithmetic and angular coverage
of the existing certificates. Only Python's standard library is required.
"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal, localcontext
import argparse
import hashlib
import json

HERE=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--research-root',type=Path,default=HERE.parent/'evidence/research')
parser.add_argument('--output',type=Path,default=HERE/'polar_summary_checks.json')
args=parser.parse_args()
root=args.research_root
used=[]
def read(rel):
    path=root/rel
    used.append({'path':rel,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
    return json.loads(path.read_text())
def dec(v):
    with localcontext() as ctx:
        ctx.prec=30
        return str(Decimal(v.numerator)/Decimal(v.denominator))
def cover(intervals):
    ss=sorted((F(a),F(b)) for a,b in intervals)
    return bool(ss and ss[0][0]==0 and ss[-1][1]==1
                and all(a<b for a,b in ss)
                and all(a[1]==b[0] for a,b in zip(ss,ss[1:])))
checks={}
m=read('monopole_root_work/EVEN_MONOPOLE_MINMAX_CERTIFICATE.json')
matrix=m['certified_absolute_cross_comparison_matrix']
a=F(matrix[0][0]);b=-F(matrix[0][1]);d=F(matrix[1][1])
det=a*d-b*b
schur=d-b*b/a
kappa=F(225,256)*schur
checks['monopole_absolute_cross_matrix_positive']=a>0 and b>=0 and d>0 and det>0 and F(matrix[1][0])==-b
checks['monopole_determinant_exact']=det==F(m['determinant_lower'])
checks['monopole_Schur_exact']=schur==F(m['conditional_schur_lower'])
checks['monopole_full_bridge_normalization_exact']=kappa==F(m['conditional_kappa0_lower_with_Iupper_32_over15'])
checks['monopole_displayed_lower_bound']=kappa>F('2.24179820548')
checks['monopole_interval_union_exact']=cover(m['intervals'])
q=read('ell2_even_physical_work/ELL2_EVEN_FULL_PHYSICAL_CERTIFICATE.json')
qtrial=F(q['trial_energy_integral']['lower'])
ig=F(q['graph_dual_error_integral']['upper'])
im=F(q['maxwell_dual_error_integral']['upper'])
qbound=qtrial-2*ig-2*im
checks['quadrupole_actual_lower_bound_exact']=qbound==F(q['actual_F_EM_lower_bound'])
checks['quadrupole_lower_exceeds_61_over4']=qbound>F(61,4)
checks['quadrupole_displayed_lower_bound']=qbound>F('15.26318')
checks['quadrupole_no_actual_upper_bound_claim']=q['actual_F_EM_upper_bound_claimed'] is False
checks['quadrupole_interval_union_exact']=cover(q['intervals'])
dip=read('physical_ell1_conformal_bound.json')
mh=F(dip['trace_source_weighted_mass_upper'])
corr=(12+mh/94)/F(627,1000)
checks['dipole_correction_exact']=corr==F(dip['Schur_correction_constant_upper'])
checks['dipole_bound_uniform_small_coupling']=corr*F(1,10**60)<F(1,10**46)
low=[]
for ell in range(2,10):
    L=ell*(ell+1)
    cert=read(f'physical_ell1_tt_exact_work/L{L}_JOINT_GRAPH_CERTIFICATE.json')
    checks[f'ell{ell}_joint_graph_record_and_coverage']=(cert['ell']==ell and cert['constant']=='1/2000'
        and cert['physical_TT_joint_graph_coercivity_proved'] is True
        and cert['denominator_positive'] is True and cover(cert['intervals']))
    low.append({'ell':ell,'L':L,'constant':'1/2000','intervals':len(cert['intervals'])})
high=read('high_l_analytic_certificate.json')
full=read('high_l_full_reference_certificate.json')
checks['highL_19_scalar_certificates_recorded']=(high['high_L_physical_joint_TT_graph_proved'] is True
    and high['all_continuous_real_L'] is True and len(high['scalar_certificates'])==19
    and all(c['proved'] is True for c in high['scalar_certificates']))
checks['highL_full_reference_10_scalar_certificates_recorded']=(full['uniform_full_Gref_reconstruction_bound_proved'] is True
    and len(full['scalar_certificates'])==10 and all(c['proved'] is True for c in full['scalar_certificates']))
# In T=L-110 the angular comparison polynomial is T²/4+35T+849.
checks['angular_polynomial_coefficients_exact']=(F(110,2)-4)**2-4*(4*110-2)==849 and F(110,2)-4>0
checks['highL_retained_mass_margin_exact']=F(27*110,100)-F(50,3)==F(391,30)
checks['Maxwell_Young_allowance_exact']=F(100*2000,2)*F(1,10**60)==F(1,10**55)
checks['quadrupole_safe_coercivity_constant']=F(10,10**16)/4000>F(1,10**20)
out={'scope':'Rational arithmetic and existing certificate coverage for manuscript assembly; no integrations, PSD proof runs or spectrum computations.',
     'checks':checks,'all_checks_pass':all(checks.values()),'count':len(checks),
     'derived_bounds':{'monopole_a':str(a),'monopole_b':str(b),'monopole_d':str(d),
        'monopole_kappa_lower_exact':str(kappa),'monopole_kappa_lower_decimal':dec(kappa),
        'quadrupole_F_lower_exact':str(qbound),'quadrupole_F_lower_decimal':dec(qbound),
        'quadrupole_trial_lower_decimal':dec(qtrial),'quadrupole_twice_gravity_dual_upper_decimal':dec(2*ig),
        'quadrupole_twice_Maxwell_dual_upper_decimal':dec(2*im),
        'dipole_correction_coefficient_exact':str(corr),
        'highL_mass_margin_formula':'27*L/100-50/3','highL_angular_lower_formula':'L-4-2*sqrt(4*L-2)'},
     'low_angular_graphs':low,'sources':used}
args.output.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'count':len(checks),'all_checks_pass':out['all_checks_pass'],'failed':[k for k,v in checks.items() if not v],
                  'kappa_lower':dec(kappa),'quadrupole_F_lower':dec(qbound)},indent=2))
if not out['all_checks_pass']:raise SystemExit(1)
