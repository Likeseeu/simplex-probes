from envelope import envelope,GOLD
from math import sqrt
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import FixedLocator
from csv import DictReader
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#A0B1BC','axes.labelcolor':'#163550','text.color':'#163550','xtick.color':'#354c60','ytick.color':'#354c60','pdf.fonttype':42})
blue='#133654';teal='#007972';gold='#AD5328'
fig,ax=plt.subplots(figsize=(6.55,2.38))
x=np.linspace(0,sqrt(.6),1201)
ax.axvline(GOLD,color='#7e939b',ls=':',lw=1)
ax.plot(x,np.minimum(1,x/np.sqrt(1-2*x*x/3)),ls='--',color=gold,label='Trace bound')
ax.plot(x,[envelope(6,u) for u in x],color=teal,lw=2.2,label='Sharp bound')
ax.set(xlim=(0,.78),ylim=(0,1.03),ylabel='Absolute cosine',xlabel='Off-diagonal norm  $u$')
ax.text(GOLD-.012,.15,'0.618…',ha='right',fontsize=9)
ax.grid(axis='y',alpha=.21)
ax.legend(frameon=False,loc='upper left')
fig.tight_layout(pad=.4)
fig.savefig('envelope.pdf')
plt.close()
data=list(DictReader(open('bounds.csv')))
fig,ax=plt.subplots(figsize=(6.55,2.18))
for j,prof in enumerate(['111111','111112','222221','111122','111222']):
    sub=[r for r in data if r['profile']==prof]
    a,b=float(sub[0]['lower_deg_approx']),float(sub[0]['upper_deg_approx'])
    l=min(float(r['lower_deg_approx']) for r in sub[1:])
    ax.plot([a,b],[4-j]*2,lw=5,solid_capstyle='round',color=teal,label='Winning interval' if not j else None)
    ax.plot([b,l],[4-j]*2,lw=1,color=blue,zorder=-1)
    ax.scatter(l,4-j,marker='>',color=gold,s=40,label='Every rival at least' if not j else None)
ax.set_yticks(range(5),['1 1 1 2 2 2','1 1 1 1 2 2','2 2 2 2 2 1','1 1 1 1 1 2','1 1 1 1 1 1'])
ax.set(xlim=(.5,1.06),ylim=(-.6,4.6),xlabel='Worst angular deviation (degrees)')
ax.xaxis.set_major_locator(FixedLocator([.5,.6,.7,.8,.9,1]))
ax.grid(axis='x',alpha=.2)
ax.legend(frameon=False,ncol=2,loc='lower center',bbox_to_anchor=(.50,.95),fontsize=9)
fig.tight_layout(pad=.5)
fig.savefig('designs.pdf')
