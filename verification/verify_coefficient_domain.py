"""Exact local-domain check for the reconstructed coefficient functions.

This checks a smooth open domain for the action coefficients.  It does not
test global perturbative stability, solve a boundary-value problem, or
change any parameter or coefficient in the supplied source.

Run with Python 3 and SymPy:
  python verify_coefficient_domain.py --core physical_budget_core.py
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import sympy as sp


def load_core(path: Path):
    spec = importlib.util.spec_from_file_location("verified_background_core", path)
    if spec is None or spec.loader is None:
        raise RuntimeError("Cannot load coefficient source")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.symbolic_seed(freeze=True)


def bernstein_coefficients(poly, x, left, right):
    """Exact power-to-Bernstein conversion on one closed interval."""
    t = sp.Symbol("bernstein_parameter")
    transformed = sp.Poly(sp.expand(poly.subs(x, left + (right-left)*t)), t)
    degree = transformed.degree()
    powers = list(reversed(transformed.all_coeffs()))
    return [sp.cancel(sum(powers[k]*sp.binomial(j,k)/sp.binomial(degree,k)
                         for k in range(j+1))) for j in range(degree+1)]


def denominator_factors(expr, x, allowed):
    """Divide out a declared list of known nonzero polynomial factors."""
    numerator, denominator = sp.fraction(sp.cancel(expr))
    remainder = sp.Poly(denominator, x)
    powers = {}
    for name, factor in allowed:
        divisor = sp.Poly(factor, x)
        multiplicity = 0
        while remainder.degree() >= divisor.degree():
            quotient, rest = sp.div(remainder, divisor)
            if not rest.is_zero:
                break
            remainder = quotient
            multiplicity += 1
        if multiplicity:
            powers[name] = multiplicity
    if remainder.degree() != 0 or remainder.is_zero:
        raise AssertionError("Unaccounted denominator factor")
    return {"numerator_degree": int(sp.Poly(numerator,x).degree()),
            "denominator_factors": powers,
            "nonzero_constant_remainder": str(remainder.as_expr())}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--core", type=Path,
                        default=Path(__file__).resolve().parents[1] / "source" / "reference_core.py")
    parser.add_argument("--output", type=Path,
                        default=Path(__file__).with_name("coefficient_domain_checks.json"))
    args = parser.parse_args()
    core = args.core.resolve()
    data = load_core(core)
    x = data["x"]
    # Dimensionless rational normalization; dimensions are restored by F,b.
    normalization = {data["F"]: 1, data["b"]: 1}
    names = ("N", "B", "H", "h", "U", "Phi", "S", "w", "f")
    N,B,H,h,U,Phi,S,w,f = [sp.cancel(data[k].subs(normalization)) for k in names]
    e, d = data["B2"], data["d2"]
    Nx = sp.diff(N,x)
    P = 1+x/2+d*x*x
    left, right = sp.Rational(-1,100), sp.Rational(101,100)
    checks = {}
    certificates = {}
    inequalities = {
        "lapse_above_3_over_5": N-sp.Rational(3,5),
        "negative_lapse_derivative_above_249_over_1000": -Nx-sp.Rational(249,1000),
        "Phi_above_3_over_5": Phi-sp.Rational(3,5),
        "P_above_199_over_200": P-sp.Rational(199,200),
    }
    for name, polynomial in inequalities.items():
        coefficients = bernstein_coefficients(polynomial,x,left,right)
        checks[name] = all(c>0 for c in coefficients)
        certificates[name] = {
            "degree": len(coefficients)-1,
            "bernstein_coefficients_exact": list(map(str,coefficients)),
            "minimum_exact": str(min(coefficients)),
            "minimum_decimal": str(sp.N(min(coefficients),35)),
        }

    H_reduced = sp.cancel(H/(x**4*(1-x)))
    checks["H_divisible_by_x4_times_1_minus_x"] = not sp.denom(H_reduced).has(x)
    checks["U_is_polynomial"] = not sp.denom(U).has(x)
    checks["U_starts_at_x6_or_higher"] = all(sp.expand(U).coeff(x,j)==0 for j in range(6))
    checks["h_flat_value"] = sp.cancel(h.subs(x,0)-data["a_value"])==0
    checks["h_flat_N_derivative"] = sp.cancel((sp.diff(h,x)/Nx).subs(x,0)+data["a_value"])==0
    checks["w_flat_value_and_first_N_derivative_zero"] = (
        w.subs(x,0)==0 and (sp.diff(w,x)/Nx).subs(x,0)==0)
    checks["e_negative_d_positive"] = bool(e<0 and d>0)
    checks["curvature_derivative_identity"] = sp.expand(sp.diff(S,x)+4*x**3*(5*d*x-2*e))==0
    factor_sets = {"h": denominator_factors(h,x,[("P",P),("N_x",Nx)])}
    checks["h_denominator_exactly_P_times_Nx_squared"] = (
        factor_sets["h"]["denominator_factors"]=={"P":1,"N_x":2})

    # The switch sets c_J identically to zero for x<=1/20.  Only the
    # rational branch on x>1/20 needs denominator analysis.
    def dn(expr):
        return sp.cancel(sp.diff(expr,x)/Nx)
    m = sp.cancel(sp.diff(S,x)/Nx)
    n_s = x**4*B*Nx*Nx
    mt = sp.cancel((dn(dn(f))*S-dn(dn(w))*S*S+dn(dn(h))*n_s-dn(dn(U)))/(2*x**4)
                   -B*sp.diff(h,x,2)-sp.diff(B,x)*sp.diff(h,x)/2)
    r0 = sp.cancel(mt-(h*sp.diff(B,x,2)+sp.diff(h,x)*sp.diff(B,x))/2
                   -3*(sp.Rational(3,2)*h*sp.diff(B,x)+B*sp.diff(h,x))-9*B*h)
    eta_bare = sp.cancel(x**4*r0/(2*m*m))
    factor_sets["r0"] = denominator_factors(r0,x,[("P",P),("N_x",Nx)])
    factor_sets["bare_cJ"] = denominator_factors(
        eta_bare,x,[("P",P),("N_x",Nx),("x",x),("5d_x_minus_2e",5*d*x-2*e)])
    checks["r0_regular_on_extended_interval"] = True
    checks["bare_cJ_regular_for_x_above_1_over_20"] = True
    checks["N1_strictly_inside_lapse_interval"] = N.subs(x,right)<N.subs(x,1)<N.subs(x,left)
    checks["asymptotic_lapse1_strictly_inside_lapse_interval"] = N.subs(x,right)<1<N.subs(x,left)
    checks = {key: bool(value) for key,value in checks.items()}
    result = {
        "scope": "Exact coefficient regularity and local off-background definition; no stability claim.",
        "source_filename": core.name,
        "source_sha256": hashlib.sha256(core.read_bytes()).hexdigest(),
        "fixed_parameters": {"a":str(data["a_value"]),"Q":str(data["Q_value"])},
        "x_domain_open": [str(left),str(right)],
        "lapse_domain_open_exact": [str(N.subs(x,right)),str(N.subs(x,left))],
        "lapse_domain_open_decimal": [str(sp.N(N.subs(x,right),40)),str(sp.N(N.subs(x,left),40))],
        "inequality_certificates": certificates,
        "denominator_factorizations": factor_sets,
        "endpoint_limits_dimensionless": {
            "h_at_x0":str(h.subs(x,0)),
            "h_N_at_x0":str((sp.diff(h,x)/Nx).subs(x,0)),
            "h_at_x1_decimal":str(sp.N(h.subs(x,1),35)),
            "Ac_at_x0":str((Phi/N).subs(x,0)),
            "Ac_at_x1_decimal":str(sp.N((Phi/N).subs(x,1),35)),
            "r0_at_x0_decimal":str(sp.N(r0.subs(x,0),35)),
        },
        "analytic_arguments": {
            "inverse_lapse": "N_x<-249/1000 and N>3/5 throughout the closed enlarged x interval; hence the inverse is analytic on its open lapse image.",
            "core": "After exact cancellation h is rational with denominator constant*P*N_x^2; all remaining core coefficients are polynomial or rational with certified nonzero denominators.",
            "kinetic": "A_c=Phi/N>0 on the extended interval.",
            "curvature_inverse": "S_x=-4*x^3*(5*d*x-2*e)<0 for all x>0; S ranges from 0 to minus infinity, so X_S exists for every negative curvature.",
            "curvature_cutoff": "Q_ext and Z_ext are zero at and above S_c<0; the C-infinity flat switch joins their X_S expressions smoothly at S_c and S_d and avoids the singular inverse at curvature zero.",
            "cJ_switch": "c_J is exactly zero for x<=1/20; on x>1/20 its rational denominator has only listed nonzero factors. Flat switch derivatives at the endpoints imply a C-infinity coefficient.",
            "coefficient_matching": "This continuation uses the identical rational functions and switches on 0<=x<=1, preserving every available coefficient derivative there; it makes no assertion about a unique continuation to all positive lapse values.",
        },
        "checks": checks,
        "all_checks_pass": all(checks.values()),
    }
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"all_checks_pass":result["all_checks_pass"],
                      "check_count":len(checks),
                      "lapse_domain_open_decimal":result["lapse_domain_open_decimal"],
                      "denominator_powers":{k:v["denominator_factors"] for k,v in factor_sets.items()},
                      "output":str(args.output)},indent=2))
    if not result["all_checks_pass"]:
        raise SystemExit(1)


if __name__=="__main__":
    main()
