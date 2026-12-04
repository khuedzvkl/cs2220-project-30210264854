"""Custom direct and iterative linear-system algorithms for CS 2220."""
import numpy as np

class LinearSolverSuite:
    def __init__(self, tolerance=1e-11, max_iterations=200000):
        self.tolerance, self.max_iterations = tolerance, max_iterations

    @staticmethod
    def gaussian_elimination(A, b):
        A=np.array(A,float).copy(); b=np.array(b,float).copy(); n=len(b)
        for k in range(n-1):
            p=k+np.argmax(np.abs(A[k:,k]))
            if abs(A[p,k])<1e-15: raise ValueError('Singular matrix')
            A[[k,p]]=A[[p,k]]; b[[k,p]]=b[[p,k]]
            for i in range(k+1,n):
                m=A[i,k]/A[k,k]; A[i,k:]-=m*A[k,k:]; b[i]-=m*b[k]
        x=np.zeros(n)
        for i in range(n-1,-1,-1): x[i]=(b[i]-A[i,i+1:]@x[i+1:])/A[i,i]
        return x

    @staticmethod
    def lu_factor(A):
        A=np.array(A,float); n=A.shape[0]; L=np.eye(n); U=A.copy()
        for k in range(n-1):
            if abs(U[k,k])<1e-15: raise ValueError('Zero pivot in LU')
            for i in range(k+1,n):
                L[i,k]=U[i,k]/U[k,k]; U[i,k:]-=L[i,k]*U[k,k:]
        return L,U

    def lu_solve(self, A, b):
        L,U=self.lu_factor(A); n=len(b); z=np.zeros(n); x=np.zeros(n)
        for i in range(n): z[i]=b[i]-L[i,:i]@z[:i]
        for i in range(n-1,-1,-1): x[i]=(z[i]-U[i,i+1:]@x[i+1:])/U[i,i]
        return x

    def jacobi(self, A, b):
        A=np.array(A,float); b=np.array(b,float); D=np.diag(A); R=A-np.diagflat(D); x=np.zeros_like(b)
        if np.any(abs(D)<1e-15): raise ValueError('Zero diagonal in Jacobi')
        for k in range(1,self.max_iterations+1):
            nx=(b-R@x)/D
            if np.linalg.norm(nx-x,np.inf)<self.tolerance: return nx,k
            x=nx
        return x,k

    def gauss_seidel(self, A, b, omega=1.0):
        A=np.array(A,float); b=np.array(b,float); x=np.zeros_like(b)
        for k in range(1,self.max_iterations+1):
            old=x.copy()
            for i in range(len(b)):
                raw=(b[i]-A[i,:i]@x[:i]-A[i,i+1:]@old[i+1:])/A[i,i]
                x[i]=(1-omega)*old[i]+omega*raw
            if np.linalg.norm(x-old,np.inf)<self.tolerance: return x,k
        return x,k

# Thin wrappers preserve the simple functional API used by main.py.
def gaussian_elimination(A,b): return LinearSolverSuite.gaussian_elimination(A,b)
def lu_factor(A): return LinearSolverSuite.lu_factor(A)
def lu_solve(A,b): return LinearSolverSuite().lu_solve(A,b)
def jacobi(A,b,tol=1e-11,maxiter=200000): return LinearSolverSuite(tol,maxiter).jacobi(A,b)
def gauss_seidel(A,b,omega=1.0,tol=1e-11,maxiter=200000): return LinearSolverSuite(tol,maxiter).gauss_seidel(A,b,omega)
