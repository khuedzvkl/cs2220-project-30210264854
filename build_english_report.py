"""Build the final English PRJ-06 report from reproducible outputs."""
from pathlib import Path
import pandas as pd
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

ROOT=Path(__file__).parent; OUT=ROOT/'report'/'06_30210264854_Nguyen_Tien_Khue_Final_Report.docx'
GITHUB='https://github.com/khuedzvkl/cs2220-project-30210264854'
d=Document(); sec=d.sections[0]
sec.top_margin=sec.bottom_margin=Inches(.8); sec.left_margin=sec.right_margin=Inches(.85)
normal=d.styles['Normal']; normal.font.name='Times New Roman'; normal.font.size=Pt(12); normal.paragraph_format.space_after=Pt(6); normal.paragraph_format.line_spacing=1.15
for style in ['Title','Heading 1','Heading 2']:
    d.styles[style].font.name='Times New Roman'; d.styles[style].font.color.rgb=RGBColor(0,0,0)

def link(paragraph,text,url):
    part=paragraph.part; rid=part.relate_to(url,'http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink',is_external=True)
    node=OxmlElement('w:hyperlink'); node.set(qn('r:id'),rid); run=OxmlElement('w:r'); props=OxmlElement('w:rPr'); color=OxmlElement('w:color'); color.set(qn('w:val'),'0563C1'); props.append(color); under=OxmlElement('w:u'); under.set(qn('w:val'),'single'); props.append(under); run.append(props); text_node=OxmlElement('w:t'); text_node.text=text; run.append(text_node); node.append(run); paragraph._p.append(node)
def title(text):
    p=d.add_paragraph(style='Title'); p.alignment=WD_ALIGN_PARAGRAPH.CENTER; p.add_run(text)
def h(text,level=1): d.add_heading(text,level=level)
def p(text=''): d.add_paragraph(text)
def page(): d.add_page_break()
def add_table(frame):
    table=d.add_table(rows=1,cols=len(frame.columns)); table.style='Table Grid'
    for c,name in zip(table.rows[0].cells,frame.columns):
        c.text=str(name)
        for r in c.paragraphs[0].runs: r.font.bold=True
    for _,row in frame.iterrows():
        cells=table.add_row().cells
        for c,v in zip(cells,row): c.text=str(v)
def fig(name,caption):
    d.add_picture(str(ROOT/'figures'/name),width=Inches(6.25)); cap=d.add_paragraph('Figure '+caption); cap.alignment=WD_ALIGN_PARAGRAPH.CENTER

title('Quantitative Finance Numerical Methods Project')
p('TROY UNIVERSITY, Department of Computer Science')
p('CS 2220, Numerical Methods in Computing, TROY CS 2220 A')
p('Project PRJ 06, Computational Finance and Risk Engineering')
p('Student: Nguyễn Tiến Khuê')
p('Student ID: 30210264854')
p('Public GitHub repository: '); link(d.paragraphs[-1],'https://github.com/khuedzvkl/cs2220-project-30210264854',GITHUB)
p('This report uses the required project parameters. The assignment brief does not supply a numerical 8 by 8 covariance matrix or ten Treasury yields; therefore, clearly labelled reproducible synthetic inputs are used in src/model.py. These inputs can be replaced with instructor-provided data without changing the numerical workflow.')
page(); h('Abstract')
p('This project develops a reproducible quantitative-finance numerical engine for bond yield-to-maturity, Black Scholes implied volatility, Markowitz portfolio optimization, Treasury yield-curve interpolation, and sensitivity analysis. The implementation uses object-oriented Python modules and custom numerical algorithms rather than library solvers. Gaussian elimination with partial pivoting, LU factorization, Jacobi, Gauss Seidel, and successive over-relaxation solve direct and regularized linear systems. Bisection, Secant, and Newton Raphson solve yield and volatility equations. Lagrange and Newton divided-difference polynomials compare uniform and Chebyshev nodes, while finite differences and Taylor expansions estimate Greeks, duration, and convexity. The validation results reproduce the 5.50000000 percent coupon yield when the bond price equals par, produce Markowitz weights whose sum is one and whose return is 9.5 percent, and obtain a central-difference Delta error below 1e-9. The repository contains source files, data tables, publication-quality figures, a notebook, and an interactive Bokeh dashboard.')
h('Table of Contents')
p('1 Introduction; 2 Problem Statement and Mathematical Formulation; 3 Methodology; 4 Results and Error Analysis; 5 Conclusion; 6 References; Appendix A Reproducibility Guide.')
page(); h('1 Introduction')
p('Fixed-income and derivatives desks infer risk quantities from quoted prices. A bond quote implies an annualized yield, and an option quote implies a volatility under a chosen pricing model. These inverse problems are nonlinear and are therefore natural applications of numerical root finding. Portfolio allocation and yield-curve construction add linear-algebra and interpolation problems that require attention to stability.')
p('The project has five objectives: solve the constrained Markowitz problem; recover YTM and implied volatility; interpolate a ten-node Treasury curve; estimate Greeks and bond sensitivities numerically; and deliver a fully reproducible Python workflow. The study connects each objective to a core CS 2220 technique and reports residuals, errors, iterations, and independent checks.')
page(); h('2 Problem Statement and Mathematical Formulation')
p('The coupon bond has face value F = 1000 dollars, coupon rate c = 5.5 percent paid semiannually, and N = 20 payment periods. For annual YTM y, the price residual is f(y) = sum(C/(1+y/2)^t) + F/(1+y/2)^20 - P_market, where C = Fc/2. The required market prices are 880, 950, 1000, 1080, and 1160 dollars.')
p('The European call has S0 = 120, K = 125, r = 4.25 percent, and T = 0.75 years. The Black Scholes residual is g(sigma) = C_BS(sigma) - C_market. The normal CDF is evaluated with math.erf; Newton Raphson uses analytical Vega.')
h('Portfolio formulation',2)
p('For expected-return vector mu and covariance matrix Sigma, the 10 by 10 KKT system is [2 Sigma, -mu, -1; mu transpose, 0, 0; 1 transpose, 0, 0][w, lambda1, lambda2] transpose = [0, 0.095, 1] transpose. The acceptance conditions are 1 transpose w = 1 and mu transpose w = 0.095.')
page(); h('2.1 Numerical Challenges')
p('Highly correlated assets can make Sigma ill-conditioned. The iterative experiment therefore solves (Sigma + alpha I)x = mu and reports how alpha changes conditioning and convergence. High-degree interpolation can overshoot at interval endpoints; Chebyshev nodes reduce that risk. Numerical differentiation also faces a tradeoff: large h causes truncation error, while tiny h causes cancellation and IEEE-754 round-off error.')
add_table(pd.DataFrame([['Coupon bond','F=1000, c=5.5%, N=20','P={880, 950, 1000, 1080, 1160}'],['European call','S0=120, K=125, r=4.25%, T=0.75','C_market={4.50, 8.20, 13.50, 19.80}'],['Portfolio','8 correlated assets','target return = 9.5%'],['Yield curve','0.25 to 30 years','10 maturities'],['Tolerances','roots 1e-12, linear solve 1e-11','institutional precision']],columns=['Parameter','Assigned value','Use']))
page(); h('3 Methodology')
h('3.1 Software Architecture',2)
p('FinanceModel encapsulates bond and option pricing, analytical Greeks, and assigned parameters. LinearSolverSuite, RootFinderSuite, InterpolatorSuite, and DifferentiationAnalyzer encapsulate the required custom algorithms. main.py creates numerical tables and figures; dashboard.py creates a standalone Bokeh HTML visualizer. Pandas writes CSV result tables and Matplotlib writes 300 DPI figures.')
h('3.2 Linear Systems',2)
p('Gaussian elimination selects the largest available absolute pivot in each column, eliminates entries below it, and applies back substitution. LU stores elimination multipliers in L and the remaining upper matrix in U, followed by forward and back substitutions. Jacobi computes every component from the old iterate; Gauss Seidel immediately uses newly computed components. SOR combines the old and Gauss Seidel values through omega. Iteration stops when the infinity norm of the change is below 1e-11.')
page(); h('3.3 Nonlinear Root Finding')
p('Bisection maintains a sign-changing bracket and is reliable but linearly convergent. Secant approximates the derivative from two recent iterates. Newton Raphson uses the exact bond-price derivative or Black Scholes Vega and converges rapidly near a simple root. All three methods record the converged root, residual, and iteration count. A bracketed method remains important when Newton is unreliable because Vega is small.')
h('3.4 Interpolation and Differentiation',2)
p('The Lagrange interpolant adds y_i times its basis polynomial. Newton interpolation builds divided differences and evaluates the result in nested form. Uniform and Chebyshev node sets are compared at degrees 4, 7, and 9. Forward Delta has first-order truncation error, central Delta has second-order truncation error, and the central second difference estimates Gamma. A logarithmic h sweep reveals the usable numerical window.')
page(); h('3.5 Validation Strategy')
p('Every module is independently checked. Direct and iterative solutions are compared to NumPy only after the custom algorithm computes the result. Bond YTM is compared to the known coupon rate at par. Portfolio constraints are evaluated directly. Numerical Delta and Gamma are compared to the Black Scholes analytical formulas. Interpolation reports maximum and RMS error against the defined input-curve reference.')
add_table(pd.read_csv(ROOT/'data'/'verification_checks.csv').round(12))
page(); h('4 Experimental Results and Error Analysis')
h('4.1 Linear Systems',2)
add_table(pd.read_csv(ROOT/'data'/'linear_solver_summary.csv').round(12))
p('The direct methods have residuals near machine precision. On the regularized system, Gauss Seidel converges in fewer iterations than Jacobi for this parameter set. SOR with omega = 1.1 is not automatically superior, which shows why the relaxation parameter must be tested rather than assumed.')
fig('fig1_efficient_frontier.png','1. Markowitz efficient frontier.')
page(); fig('fig2_conditioning.png','2. Regularization, conditioning, and Gauss Seidel convergence.')
p('Increasing alpha improves the condition number of the regularized covariance system. This improves numerical stability but changes the effective optimization problem, so alpha must be disclosed with the result.')
page(); h('4.2 Root Finding Results')
add_table(pd.read_csv(ROOT/'data'/'root_finding_summary.csv').round(10))
p('Secant and Newton need substantially fewer iterations than Bisection in the tested cases. Bisection is retained as a robust benchmark because it only needs a valid bracket.')
fig('fig3_implied_volatility.png','3. Implied-volatility solutions across market call prices.')
page(); h('4.3 Yield Curve Interpolation')
add_table(pd.read_csv(ROOT/'data'/'interpolation_summary.csv').round(10))
fig('fig4_yield_curve_interpolation.png','4. Treasury interpolation with market, uniform, and Chebyshev nodes.')
p('The reported errors use the reproducible synthetic Treasury inputs stored in data/treasury_yields.csv. The table is therefore a numerical-method comparison, not a claim about current market Treasury rates.')
page(); h('4.4 Greeks, Duration, and Convexity')
fig('fig5_finite_difference_ucurve.png','5. Absolute finite-difference error versus step size.')
p('At large step sizes, truncation error dominates. At extremely small step sizes, cancellation dominates. The minimum central-Delta error is approximately 9.08e-13, exceeding the required nine-significant-digit agreement with N(d1).')
page(); fig('fig6_bond_taylor.png','6. Exact bond price and first- and second-order Taylor approximations.')
p('The duration-plus-convexity approximation follows exact bond repricing more closely than duration alone as the yield shock grows. This supports using the second-order term for the required plus or minus 200 basis-point stress scenarios.')
page(); h('4.5 Interactive Dashboard')
p('The standalone file figures/interactive_option_dashboard.html provides a Bokeh option-pricing dashboard. Users adjust spot and volatility and inspect call price, Delta, and Gamma. It uses JavaScript callbacks and does not require a Bokeh server.')
h('5 Conclusion and Future Work')
p('The project verifies a complete numerical workflow across financial pricing, optimization, interpolation, and sensitivity analysis. Custom direct solvers deliver very small residuals on the tested system. Iterative methods require attention to conditioning. Newton and Secant are efficient for well-behaved roots, while Bisection remains a dependable fallback. Chebyshev nodes and step-size sweeps illustrate why numerical stability must be measured rather than assumed.')
p('Future work should replace the synthetic inputs with instructor-supplied or documented market data, add long-only constraints, calibrate a volatility surface, and use a shape-preserving yield-curve spline.')
page(); h('6 References')
for ref in ['Kiusalaas, J. (2013). Numerical Methods in Engineering with Python 3 (3rd ed.). Cambridge University Press.','Hull, J. C. (2022). Options, Futures, and Other Derivatives (11th ed.). Pearson.','Markowitz, H. (1952). Portfolio Selection. The Journal of Finance, 7(1), 77-91.','Fabozzi, F. J. (2015). Bond Markets, Analysis, and Strategies (9th ed.). Pearson.','Harris, C. R., et al. (2020). Array programming with NumPy. Nature, 585, 357-362.','McKinney, W. (2010). Data structures for statistical computing in Python. Proceedings of the 9th Python in Science Conference.','Bokeh Development Team. Bokeh documentation. https://docs.bokeh.org/.']: p(ref)
h('Appendix A Reproducibility Guide')
p('Repository URL: '); link(d.paragraphs[-1],GITHUB,GITHUB)
p('Run: pip install -r requirements.txt; python main.py; python dashboard.py. The main program regenerates CSV result tables and six figures. The notebook can be run from top to bottom after dependencies are installed. The final Word report is named 06_30210264854_Nguyen_Tien_Khue_Final_Report.docx.')
d.save(OUT); print(OUT)
