"""Render every figure in the consolidated wormhole manuscript.

Seven optical/trajectory CSVs are retained byte-for-byte from completed
calculations. The two stability datasets are recalculated from exact rational
formulas by make_figures.py. Tidal and embedding profiles are evaluated from
the same fixed background. No stability solver or ray-boundary solver runs.
"""
from __future__ import annotations
import argparse, csv, hashlib, json, os, platform, shutil, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGURE_NAMES = [
    'positive_kinetic_weights', 'uniform_angular_bounds', 'deflection',
    'embedding', 'frequency_speed', 'ray_profiles', 'images_and_delays',
    'other_end_delays', 'angular_mapping', 'transit_tides_stations',
    'deflection_high_precision',
]

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def read_rows(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output-dir', type=Path, default=ROOT/'figures')
    ap.add_argument('--data-dir', type=Path, default=ROOT/'figure_data')
    args = ap.parse_args()
    out, data = args.output_dir.resolve(), args.data_dir.resolve()
    out.mkdir(parents=True, exist_ok=True); data.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault('MPLCONFIGDIR', str(out/'.mplconfig'))
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    spec = json.loads((ROOT/'reproduce/all_figure_inputs.json').read_text(encoding='utf-8'))
    validation = []
    for name, expected in spec['input_sha256'].items():
        source = ROOT/'source_data'/name
        actual = sha(source)
        if actual != expected:
            raise RuntimeError('Input checksum mismatch: '+name)
        validation.append({'input':name,'sha256':actual,'passed':True})
        if name.endswith('.csv'):
            shutil.copyfile(source, data/name)

    subprocess.run([sys.executable, '-I', str(ROOT/'reproduce/make_figures.py'),
                    '--output-dir', str(out), '--data-dir', str(data)], check=True)
    stability = json.loads((out/'FIGURE_REPRODUCTION.json').read_text(encoding='utf-8'))
    if stability.get('data_reproduced_exactly') is not True:
        raise RuntimeError('Exact stability CSV comparison failed.')

    plt.rcParams.update({
        'font.family':'serif', 'font.serif':['DejaVu Serif'],
        'mathtext.fontset':'stix', 'font.size':10.5,
        'axes.spines.top':False, 'axes.spines.right':False,
        'axes.labelsize':11, 'axes.titlesize':11,
        'legend.fontsize':9, 'pdf.fonttype':42, 'ps.fonttype':42,
        'svg.fonttype':'none', 'svg.hashsalt':'wormhole-complete-20261030',
        'savefig.dpi':240, 'grid.alpha':0.23,
    })
    colors = {'R16':'#156B7D','Schwarzschild':'#B75B24'}
    labels = {'R16':'Wormhole','Schwarzschild':'Schwarzschild'}
    def save(fig, name):
        for ext in ('png','pdf','svg'):
            metadata = {'Title':name.replace('_',' '), 'Creator':'Wormhole figure reproduction'}
            if ext=='pdf': metadata.update({'CreationDate':None,'ModDate':None})
            if ext=='svg': metadata['Date']=None
            fig.savefig(out/(name+'.'+ext), bbox_inches='tight', metadata=metadata)
        plt.close(fig)
        print('Rendered: '+name, flush=True)
    def col(rows, key):
        return np.array([float(r[key]) for r in rows])
    def write_numeric(name, header, rows):
        path=data/name
        with path.open('w',encoding='utf-8',newline='') as f:
            w=csv.writer(f,lineterminator='\n'); w.writerow(header)
            for row in rows: w.writerow([format(float(v),'.17g') for v in row])
        reference=ROOT/'figure_reference'/name
        if reference.exists():
            x=np.loadtxt(path,delimiter=',',skiprows=1)
            y=np.loadtxt(reference,delimiter=',',skiprows=1)
            ok=x.shape==y.shape and np.allclose(x,y,rtol=5e-12,atol=5e-14)
            if not ok: raise RuntimeError('Numerical reference comparison failed: '+name)
            validation.append({'input':name,'comparison':'rtol=5e-12, atol=5e-14','passed':True})
        return path

    curves=read_rows(data/'deflection_infinity.csv')
    fig,ax=plt.subplots(figsize=(7,4.4),layout='constrained')
    for model in colors:
        rr=[r for r in curves if r['model']==model]
        ax.plot(col(rr,'impact_over_b'),col(rr,'deflection_rad'),label=labels[model],color=colors[model],lw=2)
    ax.set(xlabel=r'Impact parameter $u/b$',ylabel=r'Asymptotic deflection $\alpha_\infty$ (rad)',xlim=(1.2,8))
    ax.grid();ax.legend();save(fig,'deflection')

    rows=read_rows(data/'same_end_images.csv')
    fig,axs=plt.subplots(1,2,figsize=(10,4.2),layout='constrained')
    for ax,model in zip(axs,colors):
        for r in [r for r in rows if r['model']==model]:
            ax.scatter(float(r['sky_angle_rad']),float(r['relative_arrival_s']),
                       label=rf"$n={r['winding']},\ \theta{'>' if int(r['side'])>0 else '<'}0$",s=48)
        ax.set(title=labels[model],xlabel='Signed local image angle (rad)',ylabel='Arrival delay (s)')
        ax.grid();ax.legend(fontsize=8)
    save(fig,'images_and_delays')

    rows=read_rows(data/'r16_other_end_images.csv')
    fig,ax=plt.subplots(figsize=(7,4.2),layout='constrained')
    ax.bar([r['turns'] for r in rows],col(rows,'observer_time_s')-float(rows[0]['observer_time_s']),color=colors['R16'])
    ax.set(xlabel='Full revolutions (opposite-end aligned source)',ylabel='Delay relative to radial ray (s)')
    ax.grid(axis='y');save(fig,'other_end_delays')

    rows=read_rows(data/'angular_mapping.csv')
    fig,axs=plt.subplots(1,2,figsize=(11.5,4.3),sharex=True,layout='constrained')
    for ax,wind in zip(axs,(0,1)):
        for model in colors:
            for side in (1,-1):
                rr=[r for r in rows if r['model']==model and int(r['winding'])==wind and int(r['side'])==side]
                ax.plot(col(rr,'beta_rad'),col(rr,'jacobian'),color=colors[model],ls='-' if side==1 else '--',
                        label=labels[model]+(r' | $\theta>0$' if side==1 else r' | $\theta<0$'))
        ax.set(yscale='log',xlabel=r'Source offset $\beta$ (rad)',title=r'Primary images ($n=0$)' if wind==0 else r'First additional winding ($n=1$)')
        ax.grid(which='both')
    axs[0].set_ylabel(r'Solid-angle Jacobian $J$');axs[1].legend(fontsize=8)
    save(fig,'angular_mapping')

    a=1e-8;Q=1e-60;b=2e9;c=299792458.;g0=9.80665
    d=.5+Q*(a+2)/(4*(2-a))-a/32
    z2=Q/16+a/128+d/4-5/32
    z3=-(32*Q*a-56*Q+4*a*a+128*a*d-87*a+544*d+428)/7680
    def N(x): return 1-x/4+z2*x*x+z3*x*x*x
    def P(x): return 1+x/2+d*x*x
    def geom(x):
        n=N(x);nx=-.25+2*z2*x+3*z3*x*x;nxx=2*z2+6*z3*x
        B=(1-x)*P(x);bx=-P(x)+(1-x)*(.5+2*d*x)
        A=(x**4*B*nxx+(2*x**3*B+x**4*bx/2)*nx)/n
        C=-x**3*B*nx/n;D=x**3*bx/2
        return n,nx,B,A,C,D
    trajectories=read_rows(data/'trajectory_samples.csv')
    names=['photon_through','photon_return','massive_radial_E1']
    paths=[ [r for r in trajectories if r['trajectory']==name] for name in names ]
    zmax=np.sqrt(1-1/6);z=np.linspace(0,zmax,24001);x=1-z*z
    integrand=2*np.sqrt(np.maximum(0,1-z*z*P(x)))/(x*x*np.sqrt(P(x)))
    Z=np.concatenate(([0.],np.cumsum((integrand[:-1]+integrand[1:])*.5*np.diff(z))))
    write_numeric('embedding_profile.csv',['z','R_over_b','embedding_Z_over_b'],zip(z,1/x,Z))
    js=np.linspace(-zmax,zmax,220);theta=np.linspace(0,2*np.pi,180)
    radius=1/(1-js*js);zs=np.sign(js)*np.interp(np.abs(js),z,Z)
    rr,aa=np.meshgrid(radius,theta,indexing='ij');zz=np.broadcast_to(zs[:,None],rr.shape)
    fig=plt.figure(figsize=(9,7.5));ax=fig.add_subplot(111,projection='3d',computed_zorder=False)
    ax.plot_surface(rr*np.cos(aa),rr*np.sin(aa),zz,rstride=2,cstride=2,color='#8395ac',alpha=.15,
                    linewidth=.16,edgecolor='#8b9eaf',shade=False,zorder=1,rasterized=True)
    cs=['#D68A00','#C23F67','#168A91']
    for rows,co in zip(paths,cs):
        xx,yy,zzp=(col(rows,k) for k in ['embedding_X_over_b','embedding_Y_over_b','embedding_Z_over_b'])
        ax.plot(xx,yy,zzp,lw=2.8,color=co,zorder=10)
        i=int(len(rows)*.36);j=i+12
        ax.quiver(xx[i],yy[i],zzp[i],xx[j]-xx[i],yy[j]-yy[i],zzp[j]-zzp[i],length=1,normalize=False,
                  color=co,linewidth=2,arrow_length_ratio=.5,zorder=12)
    th=np.linspace(0,2*np.pi,300);ax.plot(np.cos(th),np.sin(th),np.zeros_like(th),color='#443562',lw=2,zorder=11)
    ax.set(xlabel=r'$X/b$',ylabel=r'$Y/b$')
    ax.text2D(0.93, 0.63, r'$Z/b$', transform=ax.transAxes, rotation=90, va='center')
    ax.view_init(elev=22,azim=-61);ax.set_box_aspect((12,12,2*Z[-1]*1.12))
    ax.set_xlim(-6,6);ax.set_ylim(-6,6);ax.set_zlim(-Z[-1]*1.12,Z[-1]*1.12)
    ax.legend(handles=[Line2D([0],[0],color=co,lw=3,label=lab) for co,lab in zip(cs,
        [r'Transmitted photon: $u=0.90u_c$',r'Reflected photon: $u=1.10u_c$',r'Radial timelike geodesic: $E=1$'])],loc='upper left',fontsize=9)
    fig.tight_layout();save(fig,'embedding')

    fig,axs=plt.subplots(1,2,figsize=(10.8,4.2),layout='constrained')
    for rows,co,lab in zip(paths[:2],cs[:2],['Transmitted photon','Reflected photon']):
        time=col(rows,'coordinate_time_s');phi=col(rows,'phi_rad')
        axs[0].plot(time,col(rows,'R_over_b'),color=co,lw=2,label=lab)
        axs[1].plot(time,(phi-phi[0])/(2*np.pi),color=co,lw=2,label=lab)
    axs[0].axhline(1,color='#443562',ls='--',label='Throat')
    axs[0].set(xlabel='Elapsed coordinate time (s)',ylabel=r'Areal radius $R/b$')
    axs[1].set(xlabel='Elapsed coordinate time (s)',ylabel=r'Accumulated angle $\Delta\phi/(2\pi)$')
    for ax in axs:ax.grid();ax.legend(fontsize=8)
    save(fig,'ray_profiles')

    rows=read_rows(data/'frequency_and_speed.csv')
    fig,axs=plt.subplots(1,2,figsize=(10.8,4.2),layout='constrained')
    axs[0].plot(col(rows,'R_over_b'),col(rows,'static_frequency_over_emit_at_10b'),color='#B75B24',lw=2)
    axs[0].axhline(1,color='gray',ls='--')
    axs[0].set(xlabel=r'$R/b$',ylabel=r'$\nu_{\rm local}/\nu_{\rm emit}$',title=r'Static emitter at $R=10b$')
    axs[1].plot(col(rows,'R_over_b'),col(rows,'radial_E1_speed_over_c'),color='#156B7D',lw=2)
    axs[1].set(xlabel=r'$R/b$',ylabel=r'$v/c$',title=r'Radial timelike geodesic, $E=1$')
    for ax in axs:ax.grid()
    save(fig,'frequency_speed')

    travel=json.loads((ROOT/'source_data/R16_TRAVEL_RESULTS.json').read_text())
    fig,(at,ah)=plt.subplots(1,2,figsize=(10.6,4.3),layout='constrained')
    tide_rows=[]
    for scenario,co in zip(travel['scenarios'],['#B75B24','#156B7D']):
        R0=scenario['endpoint_areal_radius_over_b'];radius=np.geomspace(1,R0,600);x=1/radius
        n,nx,B,A,C,D=geom(x);E=float(scenario['geodesic_energy_display'])
        T=E*E/(n*n)*C+(E*E/(n*n)-1)*D
        acc=np.maximum(np.abs(A),np.abs(T))*2*c*c/b**2
        at.semilogx(radius,acc/g0,color=co,label=f'Endpoints {R0}b')
        tide_rows.extend(zip(np.full_like(radius,R0),radius,A,T,acc,acc/g0))
    write_numeric('radial_tidal_profiles.csv',['endpoint_R_over_b','R_over_b','b2_radial_curvature','b2_transverse_curvature','tidal_acceleration_m_s2','tidal_over_g'],tide_rows)
    at.set(xlabel=r'Areal radius $R/b$',ylabel=r'2 m tidal acceleration / $g_0$',title='Comoving tidal acceleration')
    at.grid();at.legend(fontsize=9)
    radius=np.geomspace(1.000001,2000,1000);x=1/radius;n,nx,B,*_=geom(x)
    hover=c*c/b*(-x*x*nx)*np.sqrt(B)/n
    write_numeric('static_support_profile.csv',['R_over_b','proper_acceleration_m_s2','proper_acceleration_over_g'],zip(radius,hover,hover/g0))
    ah.loglog(radius,hover/g0,color='#596776');ah.axhline(1,color='#A83232',ls='--',lw=1,label=r'$1g_0$ reference')
    for scenario,co in zip(travel['scenarios'],['#B75B24','#156B7D']):
        R0=scenario['endpoint_areal_radius_over_b'];gg=float(scenario['endpoint_hover_acceleration_over_g'])
        ah.plot(R0,gg,'o',color=co);ah.annotate(f'{R0}b: {gg:.3g} g',(R0,gg),xytext=(-8,10),textcoords='offset points',ha='right',fontsize=9)
    ah.set(xlabel=r'Areal radius $R/b$',ylabel=r'Proper acceleration / $g_0$',title='Static-observer proper acceleration')
    ah.grid(which='both');ah.legend(fontsize=9);save(fig,'transit_tides_stations')

    rows=read_rows(data/'R16_SCATTERING.csv')
    fig,ax=plt.subplots(figsize=(7.2,4.6),layout='constrained')
    ax.semilogx(col(rows,'p_over_pcrit'),col(rows,'R16_alpha_rad'),'o-',color='#156B7D',label='Wormhole')
    ax.semilogx(col(rows,'p_over_pcrit'),col(rows,'BH_alpha_rad'),'s--',color='#B75B24',label='Schwarzschild, matched geometric mass')
    ax.set(xlabel=r'Impact parameter $u/u_{c,{\rm WH}}$',ylabel=r'Asymptotic deflection $\alpha$ (rad)')
    ax.grid();ax.legend(fontsize=9);save(fig,'deflection_high_precision')

    files=[]
    for name in FIGURE_NAMES:
        for ext in ('png','pdf','svg'):
            p=out/(name+'.'+ext)
            if not p.is_file() or p.stat().st_size<100:
                raise RuntimeError('Expected figure missing: '+str(p))
            files.append({'file':p.name,'sha256':sha(p),'bytes':p.stat().st_size})
    report={
        'reproduction_complete':True,'logical_figure_count':11,'rendered_file_count':33,
        'csv_count':len(list(data.glob('*.csv'))),
        'archived_csv_copied_exactly':True,'stability_csv_recomputed_exactly':True,
        'formula_profile_reference_checks':sum('comparison' in r for r in validation),
        'scope':'Rendering authenticated completed optical data; exact stability formulas; fixed-background tidal/embedding formulas. No heavy stability replay; no fresh ray-boundary solving.',
        'python':sys.version,'platform':platform.platform(),'numpy':np.__version__,
        'matplotlib':matplotlib.__version__,'validation':validation,'figures':files,
        'data':[{'file':p.name,'sha256':sha(p)} for p in sorted(data.glob('*.csv'))],
    }
    (out/'ALL_FIGURES_REPRODUCTION.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print('All 11 figures and their data are ready.',flush=True)
    return 0

if __name__=='__main__':
    raise SystemExit(main())
