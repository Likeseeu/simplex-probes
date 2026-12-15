import csv
from matplotlib import pyplot as plt
from fractions import Fraction as F
with open('frontier.csv') as f:
    data=list(csv.DictReader(f))
r=[int(row['rounds']) for row in data]
a=[float(F(row['exact_first_order'])) for row in data]
lo=[float(row['approx_lower_deg']) for row in data]
hi=[float(row['approx_upper_deg']) for row in data]
ink,sea,gold='#183348','#007972','#AC5317'
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#ABBCC4','axes.labelcolor':ink,'text.color':ink,
                     'xtick.color':ink,'ytick.color':ink})
fig,(ax,bx)=plt.subplots(1,2,figsize=(7.1,2.52),layout='constrained')
ax.step(r,a,where='post',color=sea,lw=1.6)
ax.scatter(r,a,s=13,zorder=3,color=sea)
ax.set(xlabel='Rounds',ylabel='First-order coefficient',xticks=[4,6,9,11,15,19,21,24],ylim=(1,2.62))
ax.text(5.1,2.42,'5/2',fontsize=9)
ax.text(16.7,1.37,'29/24',fontsize=9,ha='center')
bx.vlines(r[7:],lo[7:],hi[7:],color=ink,lw=2.3)
bx.scatter(r[7:],hi[7:],s=9,color=sea,zorder=3)
bx.axhline(.070,ls='--',lw=1,color=gold)
bx.text(21,.07033,'0.070°',color=gold)
bx.set(xlabel='Rounds',ylabel='Worst deviation (degrees)',xticks=[11,13,15,18,21,24],ylim=(.0647,.0728))
for c in [ax,bx]:
    c.grid(axis='y',color='#dfe6e9',lw=.6)
    c.set_axisbelow(True)
fig.savefig('frontier.pdf')
