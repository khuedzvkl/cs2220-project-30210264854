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
def lagrange(x,y,z): return InterpolatorSuite.lagrange(x,y,z)
def divided_differences(x,y): return InterpolatorSuite.divided_differences(x,y)
def newton(x,y,z): return InterpolatorSuite().newton(x,y,z)
def chebyshev_nodes(a,b,n): return InterpolatorSuite.chebyshev_nodes(a,b,n)
