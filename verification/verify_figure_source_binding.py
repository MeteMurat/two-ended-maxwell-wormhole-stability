"""Check the plotting formulas against the unchanged symbolic action source.

Optional lightweight symbolic check (requires SymPy 1.14.0). The ordinary
figure runner does not need SymPy. No interval proof or spectrum is run.
"""
from pathlib import Path
from fractions import Fraction
import argparse
import hashlib
import importlib.util
import json

try:
    import sympy as sp
except ImportError as exc:
    raise SystemExit('This optional symbolic check requires sympy==1.14.0.') from exc

ROOT = Path(__file__).resolve().parents[1]


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    value = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(value)
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path,
                        default=ROOT/'verification/figure_source_binding_checks.json')
    args = parser.parse_args()
    core_path = ROOT/'source/reference_core.py'
    plots_path = ROOT/'reproduce/make_figures.py'
    core = module('original_reference_core', core_path).symbolic_seed()
    plots = module('reproducible_figure_formulas', plots_path)
    params = json.loads((ROOT/'reproduce/figure_parameters.json').read_text())
    a0, q2 = Fraction(params['a0']), Fraction(params['magnetic_ratio'])
    c = plots.coefficients(a0, q2)
    to_sympy = lambda v: sp.Rational(v.numerator, v.denominator)
    checks = {
        'a0_exact': to_sympy(a0) == core['a_value'],
        'magnetic_ratio_exact': to_sympy(q2) == core['Q_value'],
    }
    for new, old in [('e','B2'),('d','d2'),('z2','z2'),('z3','z3'),('kappa','kappa')]:
        checks[new+'_exact'] = sp.cancel(to_sympy(c[new])-core[old]) == 0
    x = core['x']
    n = 1-x/4+to_sympy(c['z2'])*x**2+to_sympy(c['z3'])*x**3
    phi = n+4*to_sympy(c['kappa'])*x**6*(2*to_sympy(c['d'])*x-to_sympy(c['e']))
    checks['lapse_polynomial_exact'] = sp.cancel(n-core['N']) == 0
    checks['Phi_polynomial_exact'] = sp.cancel(phi-core['Phi']/core['F']) == 0
    T = sp.Symbol('T', nonnegative=True)
    L = 110+T
    checks['all_high_L_comparison_polynomial_exact'] = sp.expand(
        (L/2-4)**2-4*(4*L-2)-(T**2/4+35*T+849)) == 0
    checks['retained_mass_endpoint_exact'] = sp.Rational(27,100)*110-sp.Rational(50,3) == sp.Rational(391,30)
    report = {
        'scope':'Exact formula binding and analytic identities only; no new continuous certificate, integral or spectrum computation.',
        'sympy_version':sp.__version__,
        'source_sha256':hashlib.sha256(core_path.read_bytes()).hexdigest(),
        'plotting_script_sha256':hashlib.sha256(plots_path.read_bytes()).hexdigest(),
        'checks':{k:bool(v) for k,v in checks.items()},
        'count':len(checks),'all_checks_pass':all(checks.values()),
    }
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'count':len(checks),'all_checks_pass':report['all_checks_pass']},indent=2))
    if not report['all_checks_pass']:
        raise SystemExit(1)


if __name__=='__main__':
    main()
