"""From-scratch scalar root-finding methods."""
class RootFinderSuite:
    def __init__(self, tolerance=1e-12, max_iterations=1000): self.tolerance,self.max_iterations=tolerance,max_iterations
    def bisection(self,f,a,b):
        fa=f(a)
        if fa*f(b)>0: raise ValueError('A sign-changing bracket is required')
        for k in range(1,self.max_iterations+1):
            c=(a+b)/2; fc=f(c)
            if abs(fc)<self.tolerance or (b-a)/2<self.tolerance: return c,k
            if fa*fc<0: b=c
            else: a=c; fa=fc
        return c,k
    def secant(self,f,x0,x1):
        for k in range(1,self.max_iterations+1):
            f0,f1=f(x0),f(x1)
            if f1==f0: raise ValueError('Secant denominator is zero')
            x2=x1-f1*(x1-x0)/(f1-f0)
            if abs(x2-x1)<self.tolerance or abs(f(x2))<self.tolerance:return x2,k
            x0,x1=x1,x2
        return x1,k
    def newton(self,f,df,x):
        for k in range(1,self.max_iterations+1):
            slope=df(x)
            if slope==0: raise ValueError('Newton derivative is zero')
            nx=x-f(x)/slope
            if abs(nx-x)<self.tolerance or abs(f(nx))<self.tolerance:return nx,k
            x=nx
        return x,k
def bisection(f,a,b,tol=1e-12,maxiter=1000): return RootFinderSuite(tol,maxiter).bisection(f,a,b)
def secant(f,x0,x1,tol=1e-12,maxiter=1000): return RootFinderSuite(tol,maxiter).secant(f,x0,x1)
def newton(f,df,x,tol=1e-12,maxiter=1000): return RootFinderSuite(tol,maxiter).newton(f,df,x)
