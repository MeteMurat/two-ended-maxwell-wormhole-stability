"""Exact L-dependence of the frozen R16 graph n=-zeta. Scratch research only."""
from pathlib import Path
import sys,pickle,json,shutil,time,argparse
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'prior/R25F2L_R2/SCIENCE/workspace/r11_physical_redesign_20261024/frame'))
from physical_budget_core import structural_variant
sys.path.insert(0,str(ROOT/'research'))
import verify_global_graph_certificate as V

def coefficients(ell):
    d=structural_variant();x=d['x'];sub={d['F']:1,d['b']:1}
    B,N,S,h,f,w,U=[s.cancel(d[k].subs(sub)) for k in ('B','N','S','h','f','w','U')]
    dn=lambda v:s.cancel(s.diff(v,x)/s.diff(N,x));P=s.cancel(B/(1-x));Px=s.diff(P,x)
    old=pickle.load((ROOT/'research/EXACT_GLOBAL_GRAPH_COEFFICIENTS.pkl').open('rb'))
    L=s.Integer(ell*(ell+1));delta=L-2
    Phi=f-2*w*S;A=dn(f)-2*dn(w)*S
    Dr2=lambda v:x**4*B*s.diff(v,x,2)+(2*x**3*B+x**4*s.diff(B,x)/2)*s.diff(v,x)
    dcc=-32*w;dee=-64*w*x
    D=s.cancel(-2*Phi+4*A-h+8*w*(8*x*x-2*S)+Dr2(dcc)/2+x*x*(B*s.diff(dee,x)+s.diff(B,x)*dee/2)/2)
    Dsimple=s.cancel(-2*f+4*A-h-12*w*S+64*w*x*x-192*w*x*x*B-32*w*x**3*s.diff(B,x))
    assert s.cancel(D-Dsimple)==0
    gamma=old['gamma'];g=s.cancel(old['g']+32*w*delta)
    m=s.cancel(old['m']+delta*D+16*w*delta**2*x*x)
    rho=x**3*s.diff(B,x);tau=(S-rho)/2
    QS=s.cancel((2*rho*s.diff(rho,x)+4*tau*s.diff(tau,x))/s.diff(S,x));M=s.cancel(s.diff(S,x)/s.diff(N,x))
    eta=s.cancel(x**4*old['r0']/(2*M*M))
    v2=s.Matrix([x*x*P/4*(3-4*x+x*(1-x)*Px/P),-x*x*P/4*(6+x*Px/P),P/4])
    scalar=s.Matrix([4*L*x*x-2*S+4*x*x*P*(1-x)-4*v2[0],-4*x*x*P-4*v2[1],-4*v2[2]])
    drr=s.Matrix([L*x*x-2*rho+x*x*P*(1-x)-2*v2[0],-x*x*P-2*v2[1],-2*v2[2]])
    C1=2*(rho-tau)*drr+(2*tau-QS)*scalar;jgraph=scalar+s.Matrix([M,0,0])
    def outer(v):return s.Matrix([v[0]**2,v[0]*v[1],v[0]*v[2],(1-x)*v[1]**2,v[1]*v[2],v[2]**2])
    t1=s.Matrix([1-x,-1,0,1,0,0]);e00=s.Matrix([1,0,0,0,0,0])
    out=dict(old)
    out.update(ell=ell,L=int(L),g=g,m=m,D_angular=D,
        Mbase=list(2*gamma*outer(v2)+g*x*x*P/2*t1+2*m*e00),
        Mpen=list(2/x**2*(s.Rational(8,5)*outer(C1)+eta*outer(jgraph))),
        Gpen=list(2/x**2*(s.Rational(8,5)*outer(C1)+eta*outer(scalar))))
    for k in ['Mbase','Mpen','Gpen']:out[k]=[s.cancel(v) for v in out[k]]
    if ell==1:
        for k in ['Mbase','Mpen','Gbase','Gpen']:
            assert all(s.cancel(a-b)==0 for a,b in zip(out[k],old[k])),k
    print('ell',ell,'g_flat_scaled',s.limit(x*x*g,x,0),'m_flat',s.limit(m,x,0),flush=True)
    return out

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--ells',default='0,1,2,3,4,5,6,7,8,9');ap.add_argument('--verify',action='store_true');args=ap.parse_args()
    results=[]
    for ell in map(int,args.ells.split(',')):
        start=time.monotonic();folder=ROOT/'research'/('lowell_graph_work_L'+str(ell));folder.mkdir(exist_ok=True)
        out=coefficients(ell)
        with (folder/'EXACT_GLOBAL_GRAPH_COEFFICIENTS.pkl').open('wb') as f:pickle.dump(out,f)
        shutil.copy2(ROOT/'research/GRAPH_COERCIVITY_CANDIDATE.json',folder/'GRAPH_COERCIVITY_CANDIDATE.json')
        if args.verify:
            V.ROOT=folder;cert=V.run(V.make_polynomials());results.append({'ell':ell,'certificate':cert,'seconds':time.monotonic()-start})
        else:results.append({'ell':ell,'seconds':time.monotonic()-start})
    (ROOT/'research/lowell_graph_transfer_results.json').write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':main()
