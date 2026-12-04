import math
import numpy as np

class FinanceModel:
    F, coupon_rate, periods = 1000.0, 0.055, 20
    S, K, r, T = 120.0, 125.0, 0.0425, 0.75
    def bond_price(self, y):
        C = self.F * self.coupon_rate / 2
        t = np.arange(1, self.periods + 1)
        return float(np.sum(C/(1+y/2)**t) + self.F/(1+y/2)**self.periods)
    def bond_derivative(self, y):
        C = self.F * self.coupon_rate / 2
        t = np.arange(1, self.periods + 1)
        return float(np.sum(-C*t/2/(1+y/2)**(t+1)) - self.F*self.periods/2/(1+y/2)**(self.periods+1))
    @staticmethod
    def N(x): return 0.5*(1+math.erf(x/math.sqrt(2)))
    @staticmethod
    def phi(x): return math.exp(-x*x/2)/math.sqrt(2*math.pi)
    def call(self, sigma, S=None):
        S = self.S if S is None else S
        d1=(math.log(S/self.K)+(self.r+0.5*sigma*sigma)*self.T)/(sigma*math.sqrt(self.T))
        d2=d1-sigma*math.sqrt(self.T)
        return S*self.N(d1)-self.K*math.exp(-self.r*self.T)*self.N(d2)
    def delta(self, sigma, S=None):
        S=self.S if S is None else S
        d1=(math.log(S/self.K)+(self.r+.5*sigma*sigma)*self.T)/(sigma*math.sqrt(self.T))
        return self.N(d1)
    def gamma(self, sigma, S=None):
        S=self.S if S is None else S
        d1=(math.log(S/self.K)+(self.r+.5*sigma*sigma)*self.T)/(sigma*math.sqrt(self.T))
        return self.phi(d1)/(S*sigma*math.sqrt(self.T))
    def vega(self, sigma):
        d1=(math.log(self.S/self.K)+(self.r+.5*sigma*sigma)*self.T)/(sigma*math.sqrt(self.T))
        return self.S*self.phi(d1)*math.sqrt(self.T)

def synthetic_inputs():
    mu=np.array([.055,.065,.075,.085,.095,.105,.115,.125])
    vol=np.array([.10,.12,.14,.16,.18,.20,.22,.24])
    corr=.35*np.ones((8,8))+.65*np.eye(8)
    sigma=np.outer(vol,vol)*corr
    T=np.array([.25,.5,1,2,3,5,7,10,20,30.])
    y=np.array([.0430,.0435,.0428,.0415,.0410,.0402,.0405,.0412,.0440,.0455])
    return mu, sigma, T, y
