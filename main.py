"""Reproducible end-to-end analysis for CS 2220 PRJ-06."""
from pathlib import Path
import sys, time
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).parent))
from src.model import FinanceModel, synthetic_inputs
from src.linear_solvers import gaussian_elimination, lu_solve, jacobi, gauss_seidel
from src.root_finders import bisection, secant, newton
from src.interpolation import lagrange, newton as newton_polynomial, chebyshev_nodes, natural_cubic
from src.differentiation import forward, central, second_central, taylor_second

ROOT=Path(__file__).parent; DATA=ROOT/'data'; FIG=ROOT/'figures'; DATA.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
def save(fig,name): fig.tight_layout(); fig.savefig(FIG/name,dpi=300,bbox_inches='tight'); plt.close(fig)
def residual(A,x,b): return float(np.linalg.norm(A@x-b))
def order(history,root):
    errors=np.abs(np.asarray(history,dtype=float)-root); values=[]
    for a,b,c in zip(errors[:-2],errors[1:-1],errors[2:]):
        if a>b>c>1e-14 and abs(np.log(b/a))>1e-12: values.append(np.log(c/b)/np.log(b/a))
    return float(np.median(values)) if values else np.nan

def linear(mu,Sigma):
    KKT=np.block([[2*Sigma,-mu[:,None],-np.ones((8,1))],[np.r_[mu,0,0][None,:]],[np.r_[np.ones(8),0,0][None,:]]]); rhs=np.r_[np.zeros(8),.095,1]
    ge,lu=gaussian_elimination(KKT,rhs),lu_solve(KKT,rhs)
    alpha=.20; A=Sigma+alpha*np.eye(8); truth=np.linalg.solve(A,mu); rows=[]
    solvers=[('Gaussian elimination',lambda:(gaussian_elimination(A,mu),0)),('LU factorization',lambda:(lu_solve(A,mu),0)),('Jacobi',lambda:jacobi(A,mu)),('Gauss-Seidel',lambda:gauss_seidel(A,mu)),('SOR (omega=1.1)',lambda:gauss_seidel(A,mu,1.1))]
    for name,fn in solvers:
        start=time.perf_counter(); x,k=fn(); rows.append({'system':'regularized covariance','dimension':8,'alpha':alpha,'method':name,'iterations':k,'residual_l2':residual(A,x,mu),'max_abs_diff_numpy':float(np.max(abs(x-truth))),'condition_number_2':float(np.linalg.cond(A)),'runtime_ms':(time.perf_counter()-start)*1000})
    pd.DataFrame(rows).to_csv(DATA/'linear_solver_summary.csv',index=False)
    kkt_rows=[]; kkt_reference=np.linalg.solve(KKT,rhs)
    for name,x in [('Gaussian elimination',ge),('LU factorization',lu)]:
        diff=float(np.max(np.abs(x-kkt_reference)))
        kkt_rows.append({'method':name,'residual_l2':residual(KKT,x,rhs),'weight_sum':x[:8].sum(),'target_return':mu@x[:8],'max_abs_diff_numpy':diff})
    pd.DataFrame(kkt_rows).to_csv(DATA/'kkt_solver_summary.csv',index=False)
    return KKT,ge[:8]

def roots(model):
    rows=[]; histories={}
    problems=[('YTM',p,lambda q,p=p:model.bond_price(q)-p,model.bond_derivative,(-.2,.5),(.01,.15),.055) for p in [880.,950.,1000.,1080.,1160.]]
    problems += [('Implied volatility',p,lambda s,p=p:model.call(s)-p,model.vega,(.0001,3),(.05,.8),.30) for p in [4.5,8.2,13.5,19.8]]
    for label,market,f,df,bracket,pair,guess in problems:
        reference=newton(f,df,guess,tol=1e-14)[0]
        methods=[('Bisection',lambda:bisection(f,*bracket,return_history=True)),('Secant',lambda:secant(f,*pair,return_history=True)),('Newton-Raphson',lambda:newton(f,df,guess,return_history=True))]
        for method,fn in methods:
            root,k,h=fn(); rows.append({'problem':label,'market_price':market,'method':method,'root':root,'abs_residual':abs(f(root)),'iterations':k,'empirical_order':order(h,reference)}); histories[(label,market,method)]=(h,reference)
    frame=pd.DataFrame(rows); frame.to_csv(DATA/'root_finding_summary.csv',index=False); return frame,histories

def interpolation(T,yields):
    grid=np.linspace(T.min(),T.max(),1500); reference=natural_cubic(T,yields,grid); rows=[]; plots={}
    for count in (5,8,10):
        nodes={'market maturities':T[np.unique(np.round(np.linspace(0,len(T)-1,count)).astype(int))],'uniform':np.linspace(T.min(),T.max(),count),'Chebyshev':chebyshev_nodes(T.min(),T.max(),count)}
        for node_set,x in nodes.items():
            y=natural_cubic(T,yields,x)
            for method,fn in [('Lagrange',lagrange),('Newton divided difference',newton_polynomial)]:
                curve=fn(x,y,grid); error=curve-reference; tail=(grid>=10)&(grid<=30)
                rows.append({'method':method,'node_set':node_set,'degree':count-1,'max_abs_error':float(np.max(abs(error))),'rms_error':float(np.sqrt(np.mean(error**2))),'max_abs_error_10y_30y':float(np.max(abs(error[tail])))})
                if count==10 and method=='Newton divided difference': plots[node_set]=(x,y,curve)
    results=pd.DataFrame(rows); results.to_csv(DATA/'interpolation_summary.csv',index=False)
    fig,(ax,error_ax)=plt.subplots(1,2,figsize=(11,4.8),gridspec_kw={'width_ratios':[1.25,1]}); ax.plot(grid,reference*100,color='black',lw=2.2,label='Natural cubic reference'); colors={'market maturities':'tab:orange','uniform':'tab:green','Chebyshev':'tab:blue'}
    for label,(x,y,curve) in plots.items(): ax.plot(grid,curve*100,'--',color=colors[label],label=f'{label}, degree 9'); ax.scatter(x,y*100,color=colors[label],s=18,zorder=3)
    ax.set(xlabel='Maturity (years)',ylabel='Yield (%)',title='Interpolants (display range)'); ax.set_ylim(3.7,5.1); ax.legend(fontsize=7,ncol=2)
    ax.text(.98,.05,'Market-node degree 9 diverges outside this range;\nits full error is shown at right.',transform=ax.transAxes,ha='right',fontsize=7)
    summary=results[results.method=='Newton divided difference']
    for label,group in summary.groupby('node_set'): error_ax.semilogy(group.degree,group.max_abs_error,'o-',color=colors[label],label=label)
    error_ax.set(xlabel='Polynomial degree',ylabel='Maximum error (yield units)',title='Runge-error comparison'); error_ax.legend(fontsize=7)
    save(fig,'fig4_yield_curve_interpolation.png')

def derivatives(model):
    sigma=.30; hs=np.logspace(-10,0,160); delta,gamma=model.delta(sigma),model.gamma(sigma)
    fd=np.array([forward(lambda s:model.call(sigma,s),model.S,h) for h in hs]); cd=np.array([central(lambda s:model.call(sigma,s),model.S,h) for h in hs]); gd=np.array([second_central(lambda s:model.call(sigma,s),model.S,h) for h in hs])
    fig,ax=plt.subplots(figsize=(8.2,4.6)); ax.loglog(hs,abs(fd-delta),label='Forward Delta O(h)'); ax.loglog(hs,abs(cd-delta),label='Central Delta O(h²)'); ax.loglog(hs,abs(gd-gamma),label='Central Gamma O(h²)'); ax.set(xlabel='Step size h',ylabel='Absolute error',title='Finite-difference truncation and round-off U-curves'); ax.legend(); save(fig,'fig5_finite_difference_ucurve.png')
    i,j=int(np.argmin(abs(cd-delta))),int(np.argmin(abs(gd-gamma))); p0,y0,hy=model.bond_price(.055),.055,1e-4; duration=-central(model.bond_price,y0,hy)/p0; convexity=second_central(model.bond_price,y0,hy)/p0
    rows=[{'measure':'Delta','scheme':'central','optimal_h':hs[i],'estimate':cd[i],'analytical':delta,'abs_error':abs(cd[i]-delta)},{'measure':'Gamma','scheme':'central second','optimal_h':hs[j],'estimate':gd[j],'analytical':gamma,'abs_error':abs(gd[j]-gamma)},{'measure':'Modified duration','scheme':'central','optimal_h':hy,'estimate':duration,'analytical':np.nan,'abs_error':np.nan},{'measure':'Convexity','scheme':'central second','optimal_h':hy,'estimate':convexity,'analytical':np.nan,'abs_error':np.nan}]
    for shock_pct in (-.15,.15):
        shock=model.S*shock_pct; exact=model.call(sigma,model.S+shock); first=model.call(sigma)+delta*shock; second=taylor_second(model.call(sigma),delta,gamma,shock); rows.append({'measure':f'Call repricing {shock_pct:+.0%}','scheme':'Delta-Gamma','optimal_h':np.nan,'estimate':second,'analytical':exact,'abs_error':abs(second-exact),'first_order_abs_error':abs(first-exact)})
    for shock in (-.02,.02):
        exact=model.bond_price(y0+shock); first=p0*(1-duration*shock); second=p0*(1-duration*shock+.5*convexity*shock**2); rows.append({'measure':f'Bond repricing {shock*10000:+.0f} bp','scheme':'Duration-Convexity','optimal_h':np.nan,'estimate':second,'analytical':exact,'abs_error':abs(second-exact),'first_order_abs_error':abs(first-exact)})
    pd.DataFrame(rows).to_csv(DATA/'differentiation_summary.csv',index=False)
    yy=np.linspace(.01,.12,300); exact=np.array([model.bond_price(y) for y in yy]); first=p0*(1-duration*(yy-y0)); second=p0*(1-duration*(yy-y0)+.5*convexity*(yy-y0)**2)
    fig,ax=plt.subplots(figsize=(7.6,4.5)); ax.plot(yy*100,exact,label='Exact'); ax.plot(yy*100,first,label='Duration (first order)'); ax.plot(yy*100,second,label='Duration + convexity (second order)'); ax.scatter([3.5,7.5],[model.bond_price(.035),model.bond_price(.075)],color='black',s=22,label='±200 bp shocks'); ax.set(xlabel='YTM (%)',ylabel='Bond price ($)',title='Bond price-yield Taylor approximations'); ax.legend(fontsize=8); save(fig,'fig6_bond_taylor.png')
    return float(abs(cd[i]-delta))

def figures(mu,Sigma,KKT,root_table,histories):
    targets=np.linspace(.06,.12,31); weights=np.asarray([gaussian_elimination(KKT,np.r_[np.zeros(8),t,1])[:8] for t in targets]); risks=np.sqrt(np.einsum('ij,jk,ik->i',weights,Sigma,weights))
    fig,(a,b)=plt.subplots(1,2,figsize=(10.5,4.4),gridspec_kw={'width_ratios':[1,1.3]}); a.plot(risks*100,targets*100,color='tab:blue',lw=2); a.set(xlabel='Portfolio volatility (%)',ylabel='Expected return (%)',title='Markowitz efficient frontier'); b.stackplot(targets*100,weights.T,labels=[f'Asset {n}' for n in range(1,9)]); b.set(xlabel='Target return (%)',ylabel='Portfolio weight',title='Asset-weight breakdown'); b.legend(fontsize=6,ncol=2,loc='upper left'); save(fig,'fig1_efficient_frontier.png')
    alphas=np.logspace(-6,-1,30); conditions=[]; steps=[]
    for alpha in alphas: A=Sigma+alpha*np.eye(8); _,k=gauss_seidel(A,mu,omega=1.1); conditions.append(np.linalg.cond(A)); steps.append(k)
    fig,left=plt.subplots(figsize=(7.4,4.5)); left.loglog(alphas,conditions,color='tab:blue'); left.set(xlabel='Regularization α',ylabel='Condition number'); right=left.twinx(); right.semilogx(alphas,steps,color='tab:red'); right.set_ylabel('SOR iterations'); left.set_title('Conditioning and iterative-solver convergence'); save(fig,'fig2_conditioning.png')
    fig,(smile,conv)=plt.subplots(1,2,figsize=(10.2,4.3)); iv=root_table[root_table.problem=='Implied volatility']
    for method,group in iv.groupby('method'): smile.plot(group.market_price,group.root*100,'o-',label=method)
    smile.set(xlabel='Market call price ($)',ylabel='Implied volatility (%)',title='Implied-volatility curve'); smile.legend(fontsize=8)
    for method in ('Bisection','Secant','Newton-Raphson'):
        history,root=histories[('Implied volatility',13.5,method)]; errors=abs(np.asarray(history)-root); conv.semilogy(range(len(errors)),np.maximum(errors,1e-16),'o-',ms=3,label=method)
    conv.set(xlabel='Iteration',ylabel='|σₖ − σ*|',title='Convergence at C_market = $13.50'); conv.legend(fontsize=8); save(fig,'fig3_implied_volatility.png')

def main():
    model=FinanceModel(); mu,Sigma,T,yields=synthetic_inputs(); pd.DataFrame({'maturity_years':T,'zero_yield':yields}).to_csv(DATA/'treasury_yields.csv',index=False)
    KKT,weights=linear(mu,Sigma); table,histories=roots(model); interpolation(T,yields); delta_error=derivatives(model); figures(mu,Sigma,KKT,table,histories)
    checks=pd.DataFrame([['YTM at P=$1000',newton(lambda q:model.bond_price(q)-1000,model.bond_derivative,.055)[0],.055,1e-12],['KKT weight sum',weights.sum(),1.,1e-11],['KKT target return',mu@weights,.095,1e-11],['Best central Delta error',delta_error,0.,1e-9]],columns=['check','computed','expected','acceptance_tolerance']); checks['passes']=abs(checks.computed-checks.expected)<=checks.acceptance_tolerance; checks.to_csv(DATA/'verification_checks.csv',index=False); print(checks.to_string(index=False)); print('Outputs written to',ROOT)
if __name__=='__main__': main()
