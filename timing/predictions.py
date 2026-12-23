"""Dimensionless profile comparisons, prompt radial travel times and polar symbol.
Run python -B predictions.py. Requires mpmath. Add --figure for Matplotlib.
Two independent changes of integration variable check the timing quadrature.
All numbers are model calculations, with no observational fit.
"""
from mpmath import mp as m
import sys, csv
from pathlib import Path
m.dps=54
a=m.mpf('1e-8')
u=m.mpf('1e-60')
e=u*(a+2)/(4*(2-a))-a/32
d=m.mpf('.5')+e
p=u/16+a/128+d/4-m.mpf(5)/32
q=-((32*a-56)*u+4*a*a+128*a*d-87*a+544*d+428)/7680
N=lambda x:1-x/4+p*x*x+q*x**3
P=lambda x:1+x/2+d*x**2
s=(m.mpf('1.5')+d)/2
h=lambda x:x**6*(2*d*x-e)
kappa=((1+s-u/2)*N(m.one)-s*m.diff(N,1))/(4*(s*m.diff(h,1)-(1+s)*h(1)))
Phi=lambda x:N(x)+4*kappa*h(x)
H=lambda j:m.quad(lambda z:(1-z*z)**(2+j)*N(1-z*z)**2/(Phi(1-z*z)*m.sqrt(P(1-z*z))),[0,.5,1])
mu=H(2)/H(0)
nu=H(4)/H(0)
profiles=[("reference",2,m.zero),("quadratic",2,m.mpf('.05')),("quartic",4,mu/(20*nu)),("advance",2,m.mpf('-.05'))]
xobs=m.mpf('.1')
scale=m.mpf('2e9')/299792458
def lag(j,alpha,xlo,xhi,method=1):
    # g=1-alpha*x^j. Return c*delta_tau/b on one exterior.
    def dz(z):
        x=1-z*z
        aroot=m.sqrt(1-alpha*x**j)
        return 2*alpha*x**(j-2)/(aroot*(1+aroot)*N(x)*m.sqrt(P(x)))
    def dt(t):
        x=1/(1+t*t)
        return 2*(1/m.sqrt(1-alpha*x**j)-1)/(m.sqrt(x*P(x))*N(x))
    if method==1:
        return N(xobs)*m.quad(dz,[m.sqrt(1-xhi),m.sqrt(1-xlo)])
    return N(xobs)*m.quad(dt,[m.sqrt(1/xhi-1),m.sqrt(1/xlo-1)])
def compare():
    print('mu2, mu4, min lapse',*[m.nstr(v,16) for v in (mu,nu,N(m.one))])
    rows=[]
    for label,j,alpha in profiles:
        row=[alpha,m.sqrt(1-alpha*(mu if j==2 else nu)),m.sqrt(1-alpha),(1-alpha)/(1-alpha/2**j)]
        for xhi,mult in [(m.mpf('.5'),1),(m.one,2)]:
            v=mult*lag(j,alpha,xobs,xhi)
            assert abs(v-mult*lag(j,alpha,xobs,xhi,2))<m.mpf('1e-43')
            row.extend((v,scale*v))
        print(label,*(m.nstr(z,15) for z in row))
        remote=lag(j,alpha,m.zero,m.mpf('.5'))/N(xobs)
        # Independent compactified x integral, with difference rationalized.
        def kernel(x):
            r=m.sqrt(1-alpha*x**j)
            return alpha*x**(j-2)/(r*(1+r)*N(x)*m.sqrt((1-x)*P(x)))
        assert abs(remote-m.quad(kernel,[m.zero,m.mpf('.5')]))<m.mpf('1e-43')
        print("remote",m.nstr(remote,13),m.nstr(scale*remote,13))
        row.extend((remote,scale*remote))
        rows.append([label]+[m.nstr(v,21) for v in row])
    assert rows[1][2]==rows[2][2] and rows[1][5]!=rows[2][5]
    path=Path(__file__).with_name('radial_predictions.csv')
    with path.open('w',newline='',encoding='ascii') as f:
        w=csv.writer(f)
        w.writerow(['profile','alpha','frequency_ratio','throat_tensor_speed','relative_shear_shape','outward_c_lag_over_b','outward_s','crossing_c_lag_over_b','crossing_s','remote_c_lag_over_b','remote_s'])
        w.writerows(rows)
    x=m.mpf('.5')
    B=lambda v:(1-v)*P(v)
    delta=x*x*(x*m.diff(B,x)/2+B(x)-1)
    coeff=m.sqrt(2*m.mpf('1.6')*delta**2/Phi(x))
    print('x=1/2 delta, polar coefficient at g=1',m.nstr(delta,20),m.nstr(coeff,20))
    assert abs(coeff-m.mpf('0.25638967251164'))<m.mpf('1e-14')
    print('All time-lag and moment comparisons passed.')
if __name__=='__main__':
    compare()

def figure():
    import numpy as np
    from matplotlib import pyplot as plt
    from matplotlib.ticker import MaxNLocator
    plt.rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans','font.size':9.2,
                         'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,
                         'axes.edgecolor':'#4b5969','xtick.color':'#293848','ytick.color':'#293848',
                         'axes.labelcolor':'#172b45','axes.titlepad':10})
    fig,ax=plt.subplots(1,2,figsize=(7.25,3.05))
    r=np.linspace(1,5,500)
    y=np.linspace(2,10,1801)
    x=1/y
    n=1-x/4+float(p)*x*x+float(q)*x**3
    shape=(1-x)*(1+x/2+float(d)*x*x)
    for (name,j,al),col,sty in zip(profiles[1:3],['#07587a','#bb4f20'],['-','--']):
        alpha=float(al)
        ax[0].plot(r,100*(1-np.sqrt(1-alpha/r**j)),color=col,lw=2,ls=sty,label=name.capitalize())
        rate=(1/np.sqrt(1-alpha*x**j)-1)/(n*np.sqrt(shape))
        shift=n*np.r_[0,np.cumsum((rate[1:]+rate[:-1])*(y[1]-y[0])/2)]*1000*float(scale)
        ax[1].plot(y,shift,color=col,lw=2,ls=sty)
        ax[1].text(9.93,shift[-1]+3.1,'%.2f ms'%shift[-1],color=col,ha='right',weight='bold')
    ax[0].set(xlim=(1,5),ylim=(0,3.6),xlabel=r'Areal radius $R/b$',ylabel=r'$100(1-v_{T,r}/c)$')
    ax[1].set(xlim=(2,10),ylim=(0,90),xlabel=r'Receiver radius $R_o/b$',ylabel=r'Arrival lag (ms)')
    ax[0].legend(frameon=False,loc='upper right',handlelength=2.8)
    for i,(pnl,title) in enumerate(zip(ax,['(a)   Radial speed deficit','(b)   Outgoing pulses'])):
        pnl.set_title(title,loc='left',fontsize=10.2,fontweight='bold',color='#122a40')
        pnl.grid(axis='y',color='#d9e1e7',lw=.6);pnl.set_axisbelow(True)
        pnl.xaxis.set_major_locator(MaxNLocator(5,integer=True))
    fig.tight_layout(w_pad=2.1)
    fig.savefig('Response.pdf',bbox_inches='tight')
if __name__=='__main__' and '--figure' in sys.argv:
    figure()
