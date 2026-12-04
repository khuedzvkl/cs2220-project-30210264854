"""Standalone Bokeh dashboard. Run: PYTHONPATH=.vendor python3 dashboard.py"""
from pathlib import Path
from bokeh.io import output_file, save
from bokeh.layouts import column, row
from bokeh.models import Slider, Div, CustomJS
from bokeh.plotting import figure
import math
ROOT=Path(__file__).parent
def call(S,K,r,T,v):
 d1=(math.log(S/K)+(r+.5*v*v)*T)/(v*math.sqrt(T));d2=d1-v*math.sqrt(T)
 N=lambda x:.5*(1+math.erf(x/math.sqrt(2)))
 return S*N(d1)-K*math.exp(-r*T)*N(d2),N(d1),math.exp(-d1*d1/2)/math.sqrt(2*math.pi)/(S*v*math.sqrt(T))
sS=Slider(title='Spot S',start=60,end=200,value=120,step=1);sv=Slider(title='Volatility sigma',start=.05,end=1,value=.30,step=.01)
p=figure(height=320,width=650,title='European call price by spot',x_axis_label='Spot',y_axis_label='Call price')
xs=list(range(60,201)); initial=[call(x,125,.0425,.75,.30)[0] for x in xs]; line=p.line(xs,initial,line_width=3,color='#2456a6'); info=Div(width=650)
def render():
 vals=[call(x,125,.0425,.75,sv.value)[0] for x in xs];line.data_source.data={'x':xs,'y':vals}
 c,d,g=call(sS.value,125,.0425,.75,sv.value);info.text=f'<b>At S={sS.value:.0f}, sigma={sv.value:.2f}</b>: Call = ${c:.4f}; Delta = {d:.6f}; Gamma = {g:.8f}'
render()
callback=CustomJS(args=dict(source=line.data_source,spot=sS,vol=sv,info=info),code="""
// JavaScript has no standard Math.erf, so keep this self-contained approximation.
const erf=x=>{const s=x<0?-1:1,a=Math.abs(x),t=1/(1+0.3275911*a);const y=1-(((((1.061405429*t-1.453152027)*t+1.421413741)*t-0.284496736)*t+0.254829592)*t)*Math.exp(-a*a);return s*y};
const N=x=>0.5*(1+erf(x/Math.sqrt(2))); const phi=x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI);
const K=125,r=.0425,T=.75,v=vol.value; const xs=source.data.x; const ys=[];
for (const S of xs) { const d1=(Math.log(S/K)+(r+.5*v*v)*T)/(v*Math.sqrt(T)); const d2=d1-v*Math.sqrt(T); ys.push(S*N(d1)-K*Math.exp(-r*T)*N(d2)); }
source.data.y=ys; source.change.emit(); const S=spot.value; const d1=(Math.log(S/K)+(r+.5*v*v)*T)/(v*Math.sqrt(T));
const d2=d1-v*Math.sqrt(T); const c=S*N(d1)-K*Math.exp(-r*T)*N(d2); const g=phi(d1)/(S*v*Math.sqrt(T));
info.text=`<b>At S=${S.toFixed(0)}, sigma=${v.toFixed(2)}</b>: Call = $${c.toFixed(4)}; Delta = ${N(d1).toFixed(6)}; Gamma = ${g.toFixed(8)}`;
""")
sS.js_on_change('value',callback); sv.js_on_change('value',callback)
output_file(ROOT/'figures'/'interactive_option_dashboard.html',title='CS 2220 Option Pricer');save(column(row(sS,sv),info,p))
