import sys,numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
L=sys.argv[1]; T=lambda a,b:a if L=='id' else b
d=pd.read_csv('analisis_pelagis_kecil.csv')
C={2023:'#c0392b',2025:'#2c6fbb'}
fig,ax=plt.subplots(1,2,figsize=(10,3.8),dpi=200)
a=ax[0]
for y,off in [(2023,-.18),(2025,.18)]:
    g=d[d.year==y]
    for m in [9,10,11,12]:
        v=g[g.month==m].kg_small.values
        if len(v)==0: continue
        a.bar(m+off,v.mean(),width=.34,color=C[y],alpha=.35)
        a.scatter(np.full(len(v),m+off)+np.random.default_rng(1).uniform(-.07,.07,len(v)),v,s=9,color=C[y],zorder=3)
a.set_xticks([9,10,11,12]);a.set_xticklabels(T(['Sep','Okt','Nov','Des'],['Sep','Oct','Nov','Dec']))
a.set_ylabel(T('CPUE (kg per setting)','CPUE (kg per set)'));a.set_title(T('(a) CPUE pelagis kecil per bulan','(a) Small-pelagic CPUE by month'),fontsize=10)
from matplotlib.lines import Line2D
a.legend(handles=[Line2D([],[],marker='s',ls='',color=C[2023],label='2023 (n=35)'),Line2D([],[],marker='s',ls='',color=C[2025],label='2025 (n=70)')],frameon=False,fontsize=8)
a.text(.02,.62,T('Bar = rata-rata; titik = setting.\nTidak ada setting pada\nSeptember 2025.','Bar = mean; dots = sets.\nNo sets in\nSeptember 2025.'),transform=a.transAxes,fontsize=7.5,color='#444')
b=ax[1]
g=d.groupby('year').apply(lambda x:pd.Series({'p':(x.kg_small>0).mean()*100,'m':x.kg_small.mean()}))
b.bar([0,1],g.p,color=[C[2023],C[2025]],width=.5)
for i,(p,m) in enumerate(zip(g.p,g.m)): b.text(i,p+2,f'{p:.0f}%\n(CPUE {m:.0f})',ha='center',fontsize=8.5)
b.set_xticks([0,1]);b.set_xticklabels(['2023','2025']);b.set_ylim(0,125);b.set_ylabel(T('Setting dengan tangkapan > 0 (%)','Sets with catch > 0 (%)'))
b.set_title(T('(b) Proporsi setting berhasil','(b) Share of successful sets'),fontsize=10)
for x in ax: x.spines[['top','right']].set_visible(False)
fig.tight_layout();fig.savefig(f'fig/Gambar12_CPUE_{L}.png',bbox_inches='tight')
# monthly z lines
z=pd.read_csv('z_bulanan_base1993_2022.csv')
names={'SSH':'SSH','SST':'SST','Salinitas':T('Salinitas','Salinity'),'MLD':'MLD','Arus':T('Arus','Current speed')}
print(z['var'].unique())
vs=list(z['var'].unique())
fig,axs=plt.subplots(1,len(vs),figsize=(2.3*len(vs),3.2),dpi=200,sharey=True)
for a,v in zip(axs,vs):
    g=z[z['var']==v].sort_values('bulan')
    a.axhspan(-1,1,color='#eee');a.axhline(0,color='#999',lw=.6)
    a.plot(g.bulan,g.z2023,'-o',color=C[2023],ms=4,label='2023');a.plot(g.bulan,g.z2025,'-o',color=C[2025],ms=4,label='2025')
    a.set_title(names.get(v,v),fontsize=9);a.set_xticks([9,10,11,12]);a.set_xticklabels(T(['S','O','N','D'],['S','O','N','D']),fontsize=8)
    a.spines[['top','right']].set_visible(False)
axs[0].set_ylabel(T('Anomali (z, SD baseline 1993–2022)','Anomaly (z, 1993–2022 baseline SD)'),fontsize=8);axs[0].legend(frameon=False,fontsize=7,loc='lower left')
fig.tight_layout();fig.savefig(f'fig/Gambar13_z_bulanan_{L}.png',bbox_inches='tight')
