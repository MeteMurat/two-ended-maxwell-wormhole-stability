# Exact conformal and auxiliary source binding

Run `python verify_conformal_source_binding.py` with Python 3 and SymPy
(verified with SymPy 1.14.0). The script writes
`conformal_source_binding_checks.json` beside itself. It uses the three small
unaltered source copies in `source/`; no other research-tree files are needed.
Explicit `--weak-source`, `--general-source`, and `--angular-source` paths are
also accepted, together with `--output`.

The check derives the complete conformal/lapse quadratic energy independently
from the conformal curvature law and Maxwell magnetic energy. It compares the
result, with symbolic arbitrary `L`, to the frozen general diagonal source on
its physical-source-zero restriction. It separately checks the original
ell=1 compact source and the complete general diagonal form at `L=2`.

The arbitrary-L graph increment is then canonicalized by the exact identity
`a*z*z'' + b*z*z' -> -a*z'^2 + (a''-b')*z^2/2`, with its boundary flux understood.
Only nine algebraic assignments from `lowell_graph_generalize.py` are evaluated
through its parsed syntax tree. Its imports, pickle loads, full coefficient
builder, verification driver, integrals and numerical routines never run.
The resulting arbitrary-L `g_L,m_L` match exactly. Every test is symbolic;
there is no finite sampling of angular modes.

All 12 checks pass. Five complete comparison residuals are identically zero.
The source SHA-256 hashes are recorded in the output JSON.

## Minimal source copies and original provenance

The common archive prefix is
`stability_source/R16_FULL_GLOBAL_LINEAR_20261029/`.

| Portable file | Original path below the archive prefix | Purpose |
|---|---|---|
| `source/R25F_WEAK_OPERATOR.py` | `prior/R25F2L_R2/SCIENCE/R25F_WEAK_OPERATOR.py` | Original all-term ell=1 compact weak form and literal Hessian convention. |
| `source/monopole_root_general_form.py` | `research/monopole_root_general_form.py` | Exact symbolic-L diagonal form used by the physical joint-graph construction. |
| `source/lowell_graph_generalize.py` | `research/lowell_graph_generalize.py` | Actual arbitrary-L canonical graph coefficient formulas. |

The three source files total 14,893 bytes. Their original main programs are
not intended to be run from this minimal package. Only the verifier is the
portable entry point.

## What this verifies

The complete auxiliary energy polynomial, the L dependence of its graph
restriction, the coefficient/Hessian factor of two, and its highest-derivative
structure. The equality is on the smooth core for every `L=ell(ell+1)`.

## What it does not independently prove

The global inverse inequalities, finite free-throat Schur bounds, positivity
of the reduced physical potential, or global linear evolution. Those remain
the mathematical content of the corresponding existing continuous proofs.
The file `auxiliary_domain.tex` states the graph-domain/inverse foundation
and its precise role in constraint reduction, without source-workflow names.
