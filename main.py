"""Reproducible end-to-end numerical analysis for PRJ-06."""
from pathlib import Path
import sys, time
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).parent))
from src.model import FinanceModel, synthetic_inputs
from src.linear_solvers import gaussian_elimination, lu_solve, jacobi, gauss_seidel
from src.root_finders import bisection, secant, newton
from src.interpolation import lagrange, newton as newton_poly, chebyshev_nodes
from src.differentiation import forward, central, second_central

ROOT=Path(__file__).parent; DATA=ROOT/'data'; FIG=ROOT/'figures'
DATA.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
def save(fig,name): fig.tight_layout(); fig.savefig(FIG/name,dpi=300); plt.close(fig)
def res(A,x,b): return np.linalg.norm(A@x-b)

def main():
    model=FinanceModel(); mu,Sigma,T,yields=synthetic_inputs(); np.savetxt(DATA/'treasury_yields.csv',np.c_[T,yields],delimiter=',',header='maturity,yield',comments='')
    # A: Markowitz KKT and regularized system
    KKT=np.block([[2*Sigma,-mu[:,None],-np.ones((8,1))],[np.r_[mu,0,0][None,:]],[np.r_[np.ones(8),0,0][None,:]]]); b=np.r_[np.zeros(8),.095,1]
    w=gaussian_elimination(KKT,b)[:8]
    alphas=np.logspace(-6,-1,30); cond=[]; its=[]
    for a in alphas:
        A=Sigma+a*np.eye(8); x,k=gauss_seidel(A,mu,omega=1.1); cond.append(np.linalg.cond(A)); its.append(k)
    methods=[]
    # alpha=0.20 makes the regularized covariance system strictly diagonally dominant,
    # so Jacobi as well as Gauss-Seidel/SOR is a valid convergence experiment.
    A=Sigma+.20*np.eye(8); truth=np.linalg.solve(A,mu)
    for name, fun in [('Gaussian elimination',lambda: (gaussian_elimination(A,mu),0)),('LU factorization',lambda:(lu_solve(A,mu),0)),('Jacobi',lambda:jacobi(A,mu)),('Gauss Seidel',lambda:gauss_seidel(A,mu)),('SOR omega 1.1',lambda:gauss_seidel(A,mu,1.1))]:
        st=time.perf_counter(); x,k=fun(); methods.append([name,k,res(A,x,mu),np.max(abs(x-truth)),(time.perf_counter()-st)*1000])
    pd.DataFrame(methods,columns=['method','iterations','residual','max_abs_diff_numpy','runtime_ms']).to_csv(DATA/'linear_solver_summary.csv',index=False)
    # B: roots
    rows=[]
    for P in [880,950,1000,1080,1160]:
        f=lambda q:model.bond_price(q)-P; df=model.bond_derivative
        for n,fn in [('Bisection',lambda:bisection(f,-.2,.5)),('Secant',lambda:secant(f,.01,.15)),('Newton',lambda:newton(f,df,.055))]:
            q,k=fn(); rows.append(['YTM',P,n,q,abs(f(q)),k])
    for C in [4.5,8.2,13.5,19.8]:
        f=lambda s:model.call(s)-C; df=model.vega
        for n,fn in [('Bisection',lambda:bisection(f,.0001,3)),('Secant',lambda:secant(f,.05,.8)),('Newton',lambda:newton(f,df,.3))]:
            s,k=fn(); rows.append(['Implied volatility',C,n,s,abs(f(s)),k])
    pd.DataFrame(rows,columns=['problem','market_price','method','root','abs_residual','iterations']).to_csv(DATA/'root_finding_summary.csv',index=False)
    # C interpolation: underlying smooth synthetic curve, node comparisons
    grid=np.linspace(.25,30,1000); true=np.interp(grid,T,yields)
    inter=[]
    fig,ax=plt.subplots(figsize=(8,4.5)); ax.plot(T,yields*100,'ko',label='Treasury inputs')
    for n,col in [(5,'tab:orange'),(8,'tab:green'),(10,'tab:red')]:
        xu=np.linspace(.25,30,n); yu=np.interp(xu,T,yields); xc=chebyshev_nodes(.25,30,n); yc=np.interp(xc,T,yields)
        pu=lagrange(xu,yu,grid); pc=newton_poly(xc,yc,grid)
        inter += [['uniform',n-1,np.max(abs(pu-true)),np.sqrt(np.mean((pu-true)**2))],['chebyshev',n-1,np.max(abs(pc-true)),np.sqrt(np.mean((pc-true)**2))]]
        if n==10: ax.plot(grid,pu*100,color=col,label='Uniform degree 9'); ax.plot(grid,pc*100,'--',color='tab:blue',label='Chebyshev degree 9')
    ax.set(xlabel='Maturity (years)',ylabel='Yield (%)',title='Treasury curve interpolation');ax.legend();save(fig,'fig4_yield_curve_interpolation.png')
    pd.DataFrame(inter,columns=['nodes','degree','max_abs_error','rms_error']).to_csv(DATA/'interpolation_summary.csv',index=False)
    # D finite difference U-curve at sigma 0.3
    sigma=.3; hs=np.logspace(-10,0,120); delta=model.delta(sigma); gamma=model.gamma(sigma)
    fd=np.array([forward(lambda s:model.call(sigma,s),model.S,h) for h in hs]); cd=np.array([central(lambda s:model.call(sigma,s),model.S,h) for h in hs]); gd=np.array([second_central(lambda s:model.call(sigma,s),model.S,h) for h in hs])
    fig,ax=plt.subplots(figsize=(8,4.5));ax.loglog(hs,abs(fd-delta),label='Forward Delta');ax.loglog(hs,abs(cd-delta),label='Central Delta');ax.loglog(hs,abs(gd-gamma),label='Central Gamma');ax.set(xlabel='Step size h',ylabel='Absolute error',title='Finite-difference error U-curve');ax.legend();save(fig,'fig5_finite_difference_ucurve.png')
    # Remaining required figures
    targets=np.linspace(.06,.12,31); ws=[]
    for target in targets:
        bb=np.r_[np.zeros(8),target,1]; ws.append(gaussian_elimination(KKT,bb)[:8])
    risks=[np.sqrt(x@Sigma@x) for x in ws];fig,ax=plt.subplots(figsize=(7,4.5));ax.plot(risks,targets*100);ax.set(xlabel='Portfolio volatility',ylabel='Expected return (%)',title='Markowitz efficient frontier');save(fig,'fig1_efficient_frontier.png')
    fig,ax1=plt.subplots(figsize=(7,4.5));ax1.loglog(alphas,cond,label='Condition number');ax1.set(xlabel='Regularization alpha',ylabel='cond2');ax2=ax1.twinx();ax2.semilogx(alphas,its,'tab:red',label='GS iterations');ax2.set_ylabel('Iterations');ax1.set_title('Regularization and iterative convergence');save(fig,'fig2_conditioning.png')
    iv=pd.read_csv(DATA/'root_finding_summary.csv');fig,ax=plt.subplots(figsize=(7,4.5));
    for n,g in iv[iv.problem=='Implied volatility'].groupby('method'):ax.plot(g.market_price,g.root*100,'o-',label=n)
    ax.set(xlabel='Market call price',ylabel='Implied volatility (%)',title='Implied-volatility solutions');ax.legend();save(fig,'fig3_implied_volatility.png')
    yy=np.linspace(.01,.12,300); p=np.array([model.bond_price(q) for q in yy]); y0=.055;p0=model.bond_price(y0);D=-model.bond_derivative(y0)/p0; h=.0001;conv=(model.bond_price(y0+h)-2*p0+model.bond_price(y0-h))/h**2/p0
    fig,ax=plt.subplots(figsize=(7,4.5));ax.plot(yy*100,p,label='Exact');ax.plot(yy*100,p0*(1-D*(yy-y0)),label='Duration');ax.plot(yy*100,p0*(1-D*(yy-y0)+.5*conv*(yy-y0)**2),label='Duration + convexity');ax.set(xlabel='YTM (%)',ylabel='Bond price ($)',title='Bond price yield approximation');ax.legend();save(fig,'fig6_bond_taylor.png')
    checks=pd.DataFrame([['YTM at P=1000',newton(lambda q:model.bond_price(q)-1000,model.bond_derivative,.055)[0],.055],['sum weights',w.sum(),1],['target return',mu@w,.095],['best central delta error',np.min(abs(cd-delta)),0]],columns=['check','computed','expected'])
    checks.to_csv(DATA/'verification_checks.csv',index=False)
    print(checks.to_string(index=False)); print('Output written to',ROOT)
if __name__=='__main__': main()
