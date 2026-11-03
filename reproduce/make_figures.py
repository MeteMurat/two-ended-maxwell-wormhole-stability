"""Regenerate the two manuscript figures from their defining physical formulas.

Requires Python 3.11+, matplotlib 3.10.8 and numpy 2.3.5.
The release report records the actual Python version used for validation.
No spectral solver, interval integrator, or legacy scientific driver is run.
All background constants are derived with rational arithmetic. Plot data are
written separately from the rendered PNG, PDF and SVG files.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sys
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def coefficients(a0: F, magnetic_ratio: F) -> dict[str, F]:
    e = magnetic_ratio * (a0 + 2) / (4 * (2 - a0)) - a0 / 32
    d = F(1, 2) + e
    z2 = magnetic_ratio / 16 + a0 / 128 + d / 4 - F(5, 32)
    z3 = -(32 * magnetic_ratio * a0 - 56 * magnetic_ratio + 4 * a0**2
           + 128 * a0 * d - 87 * a0 + 544 * d + 428) / 7680
    flare = (F(3, 2) + d) / 2
    n1 = 1 - F(1, 4) + z2 + z3
    nx1 = -F(1, 4) + 2 * z2 + 3 * z3
    g1, gx1 = 2 * d - e, 14 * d - 6 * e
    kappa = ((1 + flare - magnetic_ratio / 2) * n1 - flare * nx1) / (
        4 * (flare * gx1 - (1 + flare) * g1))
    return dict(e=e, d=d, z2=z2, z3=z3, kappa=kappa)


def kinetic_rows(params: dict, constants: dict[str, F]) -> list[list[float]]:
    count = int(params['kinetic_points'])
    if count < 3 or count % 2 != 1:
        raise ValueError('kinetic_points must be odd and at least three.')
    rows = []
    for j in range(count):
        z = -1 + F(2 * j, count - 1)
        x = 1 - z * z
        n = 1 - x / 4 + constants['z2'] * x*x + constants['z3'] * x**3
        phi = n + 4 * constants['kappa'] * x**6 * (2 * constants['d'] * x - constants['e'])
        if n <= 0 or phi <= 0:
            raise ValueError('Nonpositive background coefficient.')
        rows.append([float(z), float(x), float(n), float(phi), float(n*n/phi), float(n/2)])
    return rows


def high_l_rows(params: dict) -> list[list[float]]:
    count = int(params['angular_points'])
    low, high = F(params['angular_L_min']), F(params['angular_L_max'])
    if count < 2 or low < 110 or high <= low:
        raise ValueError('Invalid high-angular plotting interval.')
    rows = []
    with localcontext() as ctx:
        ctx.prec = 70
        for j in range(count):
            ell = low + (high-low) * F(j, count-1)
            ld = Decimal(ell.numerator) / Decimal(ell.denominator)
            alpha = ld - 4 - 2 * (4 * ld - 2).sqrt()
            mass = F(27, 100) * ell - F(50, 3)
            rows.append([float(ell), float(alpha), float(alpha/ld), 0.5,
                         float(mass), float(F(391, 30))])
    return rows


def write_csv(path: Path, columns: list[str], rows: list[list[float]]) -> str:
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(columns)
        writer.writerows([[format(v, '.17g') for v in row] for row in rows])
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=ROOT/'figures')
    parser.add_argument('--data-dir', type=Path, default=ROOT/'figure_data')
    args = parser.parse_args()
    output = args.output_dir.resolve(); data = args.data_dir.resolve()
    output.mkdir(parents=True, exist_ok=True); data.mkdir(parents=True, exist_ok=True)
    mpl_cache = output/'.mplconfig'; mpl_cache.mkdir(exist_ok=True)
    os.environ.setdefault('MPLCONFIGDIR', str(mpl_cache))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np

    params_path = ROOT/'reproduce/figure_parameters.json'
    params = json.loads(params_path.read_text(encoding='utf-8'))
    constants = coefficients(F(params['a0']), F(params['magnetic_ratio']))
    kinetic = kinetic_rows(params, constants)
    angular = high_l_rows(params)
    data_hashes = {
        'kinetic_weights.csv': write_csv(data/'kinetic_weights.csv',
            ['z_signed','x_b_over_R','lapse_N','Phi_over_F0','F0_N_over_A','N_over_2'], kinetic),
        'uniform_angular_bounds.csv': write_csv(data/'uniform_angular_bounds.csv',
            ['L','alpha_L','alpha_L_over_L','angular_lower_ratio','mass_remainder','mass_lower_391_over_30'], angular)
    }
    expected = params.get('expected_data_sha256', {})
    if expected and data_hashes != expected:
        raise RuntimeError('Regenerated numerical CSV differs from the supplied reference.')

    plt.rcParams.update({
        'font.family':'serif', 'font.serif':['DejaVu Serif'], 'mathtext.fontset':'stix',
        'font.size':10, 'axes.labelsize':11, 'axes.titlesize':11,
        'legend.fontsize':9.5, 'xtick.labelsize':9, 'ytick.labelsize':9,
        'axes.spines.top':False, 'axes.spines.right':False, 'axes.linewidth':0.7,
        'grid.linewidth':0.45, 'grid.alpha':0.25, 'savefig.dpi':240,
        'pdf.fonttype':42, 'ps.fonttype':42, 'svg.fonttype':'none',
        'svg.hashsalt':'wormhole-physical-stability-20261030',
    })
    colors = {'gravity':'#156B7D','maxwell':'#B75B24','bound':'#59616B'}
    files = []
    def save(fig, name, title):
        for ext in ('png','pdf','svg'):
            path = output/f'{name}.{ext}'
            metadata = ({'Title':title,'Author':'Murat Metehan Turkoglu',
                         'Creator':'Physical formula figure reproduction',
                         'CreationDate':None,'ModDate':None} if ext=='pdf'
                        else {'Title':title,'Creator':'Physical formula figure reproduction','Date':None}
                        if ext=='svg' else {'Title':title,'Author':'Murat Metehan Turkoglu'})
            fig.savefig(path, bbox_inches='tight', metadata=metadata)
            files.append({'file':path.name,'bytes':path.stat().st_size,
                          'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
        plt.close(fig)

    k = np.array(kinetic)
    fig, ax = plt.subplots(figsize=(6.9,3.7), layout='constrained')
    ax.plot(k[:,0], k[:,4], color=colors['gravity'], lw=2.2,
            label=r'Gravitational weight $F_0\bar N/\bar A$')
    ax.plot(k[:,0], k[:,5], color=colors['maxwell'], lw=2.0,
            label=r'Maxwell weight $\bar N/2$')
    ax.axhline(0.01, color=colors['bound'], lw=1.1, ls='--',
               label=r'Common conservative bound $1/100$')
    ax.axvline(0, color='#BEC4CA', lw=0.8, ls=':')
    ax.set_xlim(-1.02,1.02); ax.set_ylim(0,1.07)
    ax.set_xticks([-1,-0.5,0,0.5,1],
        [r'$-1$'+'\nleft end',r'$-1/2$',r'$0$'+'\nthroat',r'$1/2$',r'$1$'+'\nright end'])
    ax.set_xlabel(r'$z=\mathrm{sgn}(r)\sqrt{1-b/R}$',labelpad=8)
    ax.set_ylabel('Dimensionless kinetic weight')
    ax.grid(axis='y'); ax.legend(loc='upper center',frameon=False)
    save(fig,'positive_kinetic_weights','Positive kinetic weights on the complete bridge')

    a = np.array(angular)
    fig, axes = plt.subplots(1,2,figsize=(7.4,3.2),layout='constrained')
    left,right=axes
    left.plot(a[:,0],a[:,2],color=colors['gravity'],lw=2.1,
              label=r'$\alpha(L)/L$')
    left.axhline(0.5,color=colors['bound'],ls='--',lw=1.1,label=r'$1/2$')
    left.fill_between(a[:,0],0.5,a[:,2],color=colors['gravity'],alpha=0.08)
    left.set_title('(a) Angular tensor estimate',loc='left')
    left.set_ylabel('Angular coefficient divided by $L$')
    left.set_ylim(0.45,1.01);left.legend(loc='upper left',frameon=False)
    right.plot(a[:,0],a[:,4],color=colors['maxwell'],lw=2.1,
               label=r'$27L/100-50/3$')
    right.axhline(float(F(391,30)),color=colors['bound'],ls='--',lw=1.1,
                  label=r'$391/30$')
    right.fill_between(a[:,0],float(F(391,30)),a[:,4],color=colors['maxwell'],alpha=0.08)
    right.set_title('(b) Tensor potential term',loc='left')
    right.set_ylabel('Zeroth-order tensor coefficient')
    right.set_ylim(0,float(a[-1,4])*1.08)
    right.legend(loc='upper left',frameon=False)
    for ax in axes:
        ax.set_xlim(float(a[0,0]),float(a[-1,0]));ax.set_xlabel(r'$L=\ell(\ell+1)$')
        ax.set_xticks([110,400,700,1000]);ax.grid(axis='y')
    save(fig,'uniform_angular_bounds','Uniform positive high-angular estimates')

    report = {
        'scientific_scope':'Exact background kinetic weights and analytic high-angular lower-bound functions. No spectrum, time evolution or interval integral is recomputed.',
        'parameters_sha256':hashlib.sha256(params_path.read_bytes()).hexdigest(),
        'rational_coefficients':{key:str(value) for key,value in constants.items()},
        'python_version':sys.version.split()[0],
        'matplotlib_version':matplotlib.__version__,'numpy_version':np.__version__,
        'data_sha256':data_hashes,'rendered_files':files,
        'data_reproduced_exactly':bool(expected) and data_hashes==expected,
        'rendering_note':'Numerical CSV files are deterministic. Vector/bitmap file hashes may vary with platform rendering libraries.'
    }
    (output/'FIGURE_REPRODUCTION.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'figures':2,'rendered_files':6,'data_sha256':data_hashes,
                      'output_directory':str(output),'data_directory':str(data)},indent=2))
    return 0


if __name__=='__main__':
    raise SystemExit(main())
