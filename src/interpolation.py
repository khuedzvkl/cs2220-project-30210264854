"""Polynomial interpolation and Chebyshev node construction."""
import numpy as np
class InterpolatorSuite:
    @staticmethod
    def lagrange(x,y,z):
        x=np.asarray(x); y=np.asarray(y); out=np.zeros_like(np.asarray(z),dtype=float)
        for i in range(len(x)):
            basis=np.ones_like(out)
            for j in range(len(x)):
                if j!=i: basis*= (z-x[j])/(x[i]-x[j])
            out+=y[i]*basis
        return out
    @staticmethod
    def divided_differences(x,y):
        c=np.array(y,float); n=len(c)
        for j in range(1,n): c[j:n]=(c[j:n]-c[j-1:n-1])/(x[j:n]-x[:n-j])
        return c
    def newton(self,x,y,z):
        c=self.divided_differences(np.asarray(x),y); out=np.zeros_like(np.asarray(z),float)+c[-1]
        for i in range(len(c)-2,-1,-1): out=out*(z-x[i])+c[i]
        return out
    @staticmethod
    def chebyshev_nodes(a,b,n):
        k=np.arange(n); return np.sort((a+b)/2+(b-a)/2*np.cos((2*k+1)*np.pi/(2*n)))

    @staticmethod
    def natural_cubic(x, y, z):
        """Natural cubic spline, implemented with the tridiagonal Thomas method."""
        x=np.asarray(x,dtype=float); y=np.asarray(y,dtype=float); z=np.asarray(z,dtype=float)
        if len(x) != len(y) or len(x) < 2 or np.any(np.diff(x) <= 0):
            raise ValueError('x and y must have matching, strictly increasing nodes')
        n=len(x); h=np.diff(x)
        if n == 2: return np.interp(z,x,y)
        lower=h[:-1].copy(); diagonal=2*(h[:-1]+h[1:]); upper=h[1:].copy()
        rhs=6*((np.diff(y)[1:]/h[1:])-(np.diff(y)[:-1]/h[:-1]))
        # Thomas solve for the interior second derivatives.
        for i in range(1,len(diagonal)):
            q=lower[i-1]/diagonal[i-1]
            diagonal[i]-=q*upper[i-1]; rhs[i]-=q*rhs[i-1]
        interior=np.empty(n-2); interior[-1]=rhs[-1]/diagonal[-1]
        for i in range(n-4,-1,-1): interior[i]=(rhs[i]-upper[i]*interior[i+1])/diagonal[i]
        M=np.r_[0.0,interior,0.0]
        idx=np.clip(np.searchsorted(x,z,side='right')-1,0,n-2)
        hi=h[idx]; left=x[idx]; right=x[idx+1]
        return (M[idx]*(right-z)**3+M[idx+1]*(z-left)**3)/(6*hi) + \
            (y[idx]-M[idx]*hi**2/6)*(right-z)/hi + (y[idx+1]-M[idx+1]*hi**2/6)*(z-left)/hi
def lagrange(x,y,z): return InterpolatorSuite.lagrange(x,y,z)
def divided_differences(x,y): return InterpolatorSuite.divided_differences(x,y)
def newton(x,y,z): return InterpolatorSuite().newton(x,y,z)
def chebyshev_nodes(a,b,n): return InterpolatorSuite.chebyshev_nodes(a,b,n)
def natural_cubic(x,y,z): return InterpolatorSuite.natural_cubic(x,y,z)
