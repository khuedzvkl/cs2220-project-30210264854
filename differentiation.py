"""Finite-difference operators used for Greeks and bond risk measures."""
class DifferentiationAnalyzer:
    @staticmethod
    def forward(f,x,h): return (f(x+h)-f(x))/h
    @staticmethod
    def central(f,x,h): return (f(x+h)-f(x-h))/(2*h)
    @staticmethod
    def second_central(f,x,h): return (f(x+h)-2*f(x)+f(x-h))/h**2

    @staticmethod
    def taylor_second(base, first, second, shock):
        return base + first*shock + 0.5*second*shock*shock
def forward(f,x,h): return DifferentiationAnalyzer.forward(f,x,h)
def central(f,x,h): return DifferentiationAnalyzer.central(f,x,h)
def second_central(f,x,h): return DifferentiationAnalyzer.second_central(f,x,h)
def taylor_second(base,first,second,shock): return DifferentiationAnalyzer.taylor_second(base,first,second,shock)
