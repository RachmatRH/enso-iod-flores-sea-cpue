import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import pearsonr
df=pd.read_csv('klimatologi_bulanan_1993_2025.csv')
s=df[df.month.isin([9,10,11,12])].groupby('year').mean(numeric_only=True)
def detr(x):
    b=np.polyfit(s.index,x,1); return x-np.polyval(b,s.index), b[0]*10
vars_={'thetao':'SST (°C)','so':'Salinitas','zos':'SSH (m)','mlotst':'MLD (m)'}
D={};tr={}
for k in vars_: D[k],tr[k]=detr(s[k].values)
D=pd.DataFrame(D,index=s.index)
print('Tren per dekade:',{k:round(v,3) for k,v in tr.items()})
print('\nKorelasi seri musiman Sep-Des setelah detrend (n=33):')
res=[]
for k in vars_:
    for e in('nino34_psl','dmi'):
        r,p=pearsonr(D[k],detr(s[e].values)[0]); res.append((k,e,r,p)); print(f' {k:7s}~{e:10s} r={r:+.2f} p={p:.4f}')
pd.DataFrame(res,columns=['var','indeks','r','p']).to_csv('korelasi_detrend.csv',index=False)
print('\nAnomali detrended 2023 / 2025 (SD):')
for k in vars_: print(f' {k:7s}', *[f'{y}: {D.loc[y,k]/D[k].std():+.2f}' for y in(2023,2025)])
C23,C25,G='#eb6834','#2a78d6','#b9b8b2'; INK='#0b0b0b'; INK2='#52514e'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':INK2,'text.color':INK,'axes.labelcolor':INK2,'xtick.color':INK2,'ytick.color':INK2})
def cols(idx): return [C23 if y==2023 else C25 if y==2025 else G for y in idx]
# Fig 1
fig,ax=plt.subplots(3,2,figsize=(10,8.5),sharex=True)
panels=[('thetao','SST (°C)',D['thetao']),('so','Salinitas',D['so']),('zos','SSH (m)',D['zos']),('mlotst','MLD (m)',D['mlotst']),
        ('nino34_psl','Niño 3.4 (°C)',s['nino34_psl']),('dmi','DMI (°C)',s['dmi'])]
for a,(k,l,v) in zip(ax.flat,panels):
    a.bar(s.index,v,color=cols(s.index),width=0.75); a.axhline(0,color=INK2,lw=0.6)
    a.set_ylabel(l+(' anomali*' if k in vars_ else ''),fontsize=8.5)
    for y,c,t in((2023,C23,'2023'),(2025,C25,'2025')):
        yy=v.loc[y]; a.annotate(t,(y,yy),xytext=(0,4 if yy>=0 else -11),textcoords='offset points',ha='center',fontsize=8,color=INK)
    a.grid(axis='y',color='#e6e5e0',lw=0.5); a.set_axisbelow(True)
ax[2,0].set_xlabel('Tahun'); ax[2,1].set_xlabel('Tahun')
fig.suptitle('Kondisi rata-rata Sep–Des di kotak tangkapan (Laut Flores), 1993–2025',fontsize=11,x=0.01,ha='left')
fig.text(0.01,0.005,'*Anomali setelah menghilangkan tren linier. Oranye = 2023 (El Niño kuat, IOD+); biru = 2025 (La Niña lemah, IOD−); abu-abu = tahun lain.',fontsize=7.5,color=INK2)
fig.tight_layout(rect=[0,0.02,1,0.97]); fig.savefig('fig/Gambar1_deret_musiman.png',dpi=200)
# Fig 2 scatter vs DMI
fig,ax=plt.subplots(1,4,figsize=(11,3.1))
x=detr(s['dmi'].values)[0]
for a,k in zip(ax,vars_):
    y=D[k].values; a.scatter(x,y,c=cols(s.index),s=28,zorder=3,edgecolor='#fcfcfb',lw=0.8)
    b=np.polyfit(x,y,1); xx=np.linspace(x.min(),x.max(),10); a.plot(xx,np.polyval(b,xx),color=INK2,lw=1)
    r,p=pearsonr(x,y); a.set_title(f'{vars_[k]}  r={r:+.2f}',fontsize=9,loc='left'); a.set_xlabel('DMI (anomali, Sep–Des)')
    for yv,c,t in((2023,C23,'2023'),(2025,C25,'2025')):
        i=list(s.index).index(yv); a.annotate(t,(x[i],y[i]),xytext=(4,4),textcoords='offset points',fontsize=8)
    a.grid(color='#e6e5e0',lw=0.5); a.set_axisbelow(True)
fig.tight_layout(); fig.savefig('fig/Gambar2_sebar_DMI.png',dpi=200)
D.assign(nino34=detr(s['nino34_psl'].values)[0],dmi=x).to_csv('anomali_musiman_detrend.csv')
