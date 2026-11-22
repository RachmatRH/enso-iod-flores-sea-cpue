import sys,numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
L=sys.argv[1];T=lambda a,b:a if L=='id' else b
u=pd.read_csv('setting_unik.csv');C={2023:'#c0392b',2025:'#2c6fbb'}
mn=T(['Sep','Okt','Nov','Des'],['Sep','Oct','Nov','Dec'])
fig,ax=plt.subplots(1,3,figsize=(12,3.8),dpi=200)
rng=np.random.default_rng(1)
for a,col,ttl in [(ax[0],'kg_small',T('(a) Pelagis kecil','(a) Small pelagics')),(ax[1],'cak',T('(b) Pelagis besar (cakalang)','(b) Large pelagic (skipjack)'))]:
    for y,off in [(2023,-.18),(2025,.18)]:
        g=u[u.year==y]
        for m in [9,10,11,12]:
            v=g[g.month==m][col].values
            if len(v)==0: continue
            a.bar(m+off,v.mean(),width=.34,color=C[y],alpha=.35)
            a.scatter(m+off+rng.uniform(-.07,.07,len(v)),v,s=9,color=C[y],zorder=3)
    a.set_xticks([9,10,11,12]);a.set_xticklabels(mn);a.set_title(ttl,fontsize=10);a.spines[['top','right']].set_visible(False)
ax[0].set_ylabel(T('CPUE (kg per setting)','CPUE (kg per set)'))
from matplotlib.lines import Line2D
ax[0].legend(handles=[Line2D([],[],marker='s',ls='',color=C[2023],label='2023 (n=35)'),Line2D([],[],marker='s',ls='',color=C[2025],label='2025 (n=68)')],frameon=False,fontsize=8,loc='upper right')
ax[0].text(.02,.6,T('Bar = rata-rata; titik = setting.\nTidak ada setting\nSeptember 2025.','Bar = mean; dots = sets.\nNo sets in\nSeptember 2025.'),transform=ax[0].transAxes,fontsize=7.5,color='#444')
b=ax[2];x=np.arange(2)
for i,(y,off) in enumerate([(2023,-.2),(2025,.2)]):
    g=u[u.year==y];p=[(g.kg_small>0).mean()*100,(g.cak>0).mean()*100]
    b.bar(x+off,p,width=.38,color=C[y])
    for xx,pp in zip(x+off,p): b.text(xx,pp+2,f'{pp:.0f}%',ha='center',fontsize=8.5)
b.set_xticks(x);b.set_xticklabels(T(['Pelagis kecil','Pelagis besar'],['Small pelagics','Large pelagics']));b.set_ylim(0,115)
b.set_ylabel(T('Setting dengan tangkapan > 0 (%)','Sets with catch > 0 (%)'));b.set_title(T('(c) Proporsi setting berhasil','(c) Share of successful sets'),fontsize=10);b.spines[['top','right']].set_visible(False)
fig.tight_layout();fig.savefig(f'fig/Gambar12_CPUE_{L}.png',bbox_inches='tight')
