"""Ideal two-receiver timing experiment for the finite exterior path.
Numerical quadrature of the leading radial travel time only. No data or noise.
Uses the reference functions from predictions.py. Run with python -B.
Outputs are written beside this file. Add --figure to generate Timing.pdf.
"""
from pathlib import Path
import csv,sys
from predictions import N,P,m,profiles,lag,xobs,scale
out=Path(__file__).resolve().parent
if not __debug__: raise RuntimeError("Assertions must be enabled.")
alpha={j:a for _,j,a in profiles[1:3]}
def clock(r):
    return N(m.one/r)
def flight(j,rs,ro):
    """Excess coordinate time, in b/c. Integrate in dimensionless areal radius."""
    if not 1 < rs <= ro:raise ValueError("Use an outgoing path outside the throat")
    def f(r):
        x=m.one/r
        p=m.sqrt(1-alpha[j]*x**j)
        return alpha[j]*x**j/(p*(1+p)*N(x)*m.sqrt((1-x)*P(x)))
    return m.quad(f,[rs,ro])
def arrival(j,rs,ro,emit=0):
    """Local proper lag in b/c for a common coordinate emission offset in b/c."""
    return clock(ro)*(emit+flight(j,rs,ro))
def compute():
    target=arrival(4,2,10)
    rs=m.findroot(lambda r:arrival(2,r,10)-target,(6,7))
    assert abs(rs-m.mpf('6.1558859235'))<m.mpf('1e-9')
    assert abs(arrival(2,rs,10)-target)<m.mpf('1e-45')
    cases={2:rs,4:m.mpf(2)}
    rows=[]
    for j,r in cases.items():
        v=[arrival(j,r,ro) for ro in (7,10)]
        for ro,y in zip((7,10),v):
            alt=lag(j,alpha[j],m.one/ro,m.one/r,2)*clock(ro)/N(xobs)
            assert abs(alt-y)<m.mpf('1e-43')
        diff=v[1]/clock(10)-v[0]/clock(7)
        for tau in (m.mpf('-.015'), m.zero, m.mpf('.03')):
            for src in (r,m.mpf('1.8'),m.mpf('3.75')):
                t=arrival(j,src,10,tau)/clock(10)-arrival(j,src,7,tau)/clock(7)
                assert abs(t-diff)<m.mpf('1e-43')
        assert abs(flight(j,7,10)-diff)<m.mpf('1e-43')
        row=[j,r,*v,diff,*[1000*scale*y for y in v+[diff]]]
        rows.append([m.nstr(y,19) for y in row])
        print('power, Rs/b, c times / b (7,10,diff), ms (7,10,diff):',*rows[-1])
    with (out/'two_receivers.csv').open('w',newline='',encoding='ascii') as f:
        w=csv.writer(f)
        w.writerow(['power','Rs_over_b','proper7_over_b_c','proper10_over_b_c','difference_over_b_c','proper7_ms','proper10_ms','difference_ms'])
        w.writerows(rows)
    print('Matched outer lag and all 18 source and offset tests passed.')
    return cases
def draw(cases):
    import numpy as np
    from matplotlib import pyplot as plt
    from predictions import p,q,d
    # Independent vectorized 48-point Gauss-Legendre rule for the two plotted curves.
    nodes,weights=np.polynomial.legendre.leggauss(48)
    n=lambda x: 1-x/4+float(p)*x**2+float(q)*x**3
    def vector(j,start,end):
        h=(np.array(end)-np.array(start))*.5
        x=1/(np.atleast_1d(start)[:,None]+np.atleast_1d(h)[:,None]*(1+nodes))
        eps=float(alpha[j])*x**j
        v=np.sqrt(1-eps)
        rate=eps/(v*(1+v)*n(x)*np.sqrt((1-x)*(1+x/2+float(d)*x*x)))
        return 1000*float(scale)*n(1/np.asarray(end))*h*(rate@weights)
    plt.rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans','font.size':9,
                        'pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False,
                        'axes.edgecolor':'#57677a','axes.labelcolor':'#172b45','xtick.color':'#293848',
                        'ytick.color':'#293848','axes.titlepad':11})
    fig,ax=plt.subplots(1,2,figsize=(7.25,3.25))
    colors={2:'#07587a',4:'#bb4f20'}
    for a,title in zip(ax,['(a)   Receiver fixed at 10b','(b)   Sources fixed at the fitted radii']):
        a.set_title(title,loc='left',fontsize=9.7,weight='bold',color='#122a40')
        a.grid(axis='y',color='#d9e1e7',lw=.6,zorder=0)
        a.set_ylabel('Local lag (ms)')
    left,right=ax
    left.set(xlim=(1.78,10.15),ylim=(-2,83),xlabel=r'Source radius $R_s/b$',xticks=[2,4,6,8,10],yticks=range(0,81,20))
    right.set(xlim=(6.1,10.15),ylim=(-.28,12.1),xlabel=r'Receiver radius $R_o/b$',xticks=[7,8,9,10],yticks=[0,3,6,9,12])
    xs=np.linspace(2,10,321)
    xr=np.linspace(float(cases[2]),10,241)
    common=vector(4,2,10)[0]
    left.axhline(common,color='#78879b',lw=.8,ls=':',zorder=1)
    right.axvline(7,color='#78879b',lw=.85,ls=':',zorder=1)
    with (out/'timing_curves.csv').open('w',newline='',encoding='ascii') as f:
        w=csv.writer(f);w.writerow(['panel','power','Rs_over_b','Ro_over_b','proper_lag_ms'])
        for j in (2,4):
            rs=float(cases[j]); col=colors[j]; sty='-' if j==2 else '--'
            y=vector(j,xs,10); z=vector(j,rs,xr)
            for r,t in zip(xs,y):w.writerow(['a',j,r,10,t])
            for r,t in zip(xr,z):w.writerow(['b',j,rs,r,t])
            left.plot(xs,y,color=col,lw=1.85,ls=sty,label='Quadratic' if j==2 else 'Quartic')
            right.plot(xr,z,color=col,lw=1.85,ls=sty)
            for ro in (7,10):
                assert abs(vector(j,rs,ro)[0]-float(arrival(j,cases[j],ro)*scale*1000))<1e-10
            at7=vector(j,rs,7)[0]
            left.scatter(rs,common,color=col,s=30,zorder=5,ec='white',lw=.7)
            right.scatter(7,at7,color=col,s=30,zorder=5,ec='white',lw=.7)
            right.annotate(f'{at7:.2f} ms',(7,at7),xytext=(6,-14 if j==4 else -12),textcoords='offset points',color=col,weight='bold',size=8.4)
            left.annotate(f'{rs:.3f}' if j==2 else '2.000',(rs,common),xytext=(5,6),textcoords='offset points',color=col,weight='bold',size=8.4)
    left.legend(loc='upper right',frameon=False,fontsize=8.3)
    right.scatter(10,common,color='#233650',s=31,ec='white',lw=.7,zorder=6)
    right.annotate('10.88 ms',(10,common),xytext=(-4,6),textcoords='offset points',ha='right',size=8.4,weight='bold',color='#233650')
    fig.tight_layout(w_pad=1.1)
    fig.savefig(out/'Timing.pdf',bbox_inches='tight',pad_inches=.06)
    print('Plot quadrature agrees at both receivers to < 1e-10 ms.')
if __name__=='__main__':
    cases=compute()
    if '--figure' in sys.argv:draw(cases)
