"""From-scratch scalar root-finding methods with optional iteration histories."""


class RootFinderSuite:
    def __init__(self, tolerance=1e-12, max_iterations=1000): self.tolerance,self.max_iterations=tolerance,max_iterations
    def bisection(self,f,a,b,return_history=False):
        fa, fb=f(a), f(b)
        if fa*f(b)>0: raise ValueError('A sign-changing bracket is required')
        history=[]
        best=(a, abs(fa)) if abs(fa) <= abs(fb) else (b, abs(fb))
        for k in range(1,self.max_iterations+1):
            c=(a+b)/2; fc=f(c)
            history.append(c)
            if abs(fc) < best[1]: best=(c, abs(fc))
            if abs(fc) <= self.tolerance:
                return (c,k,history) if return_history else (c,k)
            # Further bisection is not meaningful once floating-point spacing
            # prevents a distinct midpoint.  Return the best residual seen.
            if abs(b-a) <= 4e-16*max(1.0,abs(c)):
                break
            if fa*fc<0: b=c
            else: a=c; fa=fc
        return (best[0],k,history) if return_history else (best[0],k)
    def secant(self,f,x0,x1,return_history=False):
        history=[x0,x1]; best=(x1, abs(f(x1)))
        for k in range(1,self.max_iterations+1):
            f0,f1=f(x0),f(x1)
            if f1==f0: raise ValueError('Secant denominator is zero')
            x2=x1-f1*(x1-x0)/(f1-f0)
            f2=abs(f(x2)); history.append(x2)
            if f2 < best[1]: best=(x2,f2)
            if f2 <= self.tolerance:
                return (x2,k,history) if return_history else (x2,k)
            if abs(x2-x1) <= self.tolerance*(1+abs(x2)):
                return (best[0],k,history) if return_history else (best[0],k)
            x0,x1=x1,x2
        return (best[0],k,history) if return_history else (best[0],k)
    def newton(self,f,df,x,return_history=False):
        history=[x]; best=(x,abs(f(x)))
        for k in range(1,self.max_iterations+1):
            slope=df(x)
            if slope==0: raise ValueError('Newton derivative is zero')
            nx=x-f(x)/slope
            fn=abs(f(nx)); history.append(nx)
            if fn < best[1]: best=(nx,fn)
            if fn <= self.tolerance:
                return (nx,k,history) if return_history else (nx,k)
            if abs(nx-x) <= self.tolerance*(1+abs(nx)):
                return (best[0],k,history) if return_history else (best[0],k)
            x=nx
        return (best[0],k,history) if return_history else (best[0],k)


def bisection(f,a,b,tol=1e-12,maxiter=1000,return_history=False):
    return RootFinderSuite(tol,maxiter).bisection(f,a,b,return_history)
def secant(f,x0,x1,tol=1e-12,maxiter=1000,return_history=False):
    return RootFinderSuite(tol,maxiter).secant(f,x0,x1,return_history)
def newton(f,df,x,tol=1e-12,maxiter=1000,return_history=False):
    return RootFinderSuite(tol,maxiter).newton(f,df,x,return_history)
