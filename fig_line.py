import sys,numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
L=sys.argv[1];y0=int(sys.argv[2]);tag=sys.argv[3]
k=pd.read_csv('/home/claude/out/klim_dmi_psl.csv').sort_values(['year','month']);k['t']=k.year+(k.month-1)/12
for v in ['thetao','so','zos','mlotst']:
    base=k[k.year<=2022].groupby('month')[v].mean()
    k[v+'_anom']=k[v]-k.month.map(base)
k=k[k.year>=y0]
lab={'id':dict(sst='Anomali SST (°C)',ssh='Anomali SSH (cm)',so='Anomali salinitas',mld='Anomali MLD (m)',n='Niño 3.4 (°C)',dmi='DMI (°C)',raw='bulanan',rm='rerata 12 bulan'),
     'en':dict(sst='SST anomaly (°C)',ssh='SSH anomaly (cm)',so='Salinity anomaly',mld='MLD anomaly (m)',n='Niño 3.4 (°C)',dmi='DMI (°C)',raw='monthly',rm='12-month mean')}[L]
P=[('thetao_anom',1,lab['sst']),('zos_anom',100,lab['ssh']),('so_anom',1,lab['so']),('mlotst_anom',1,lab['mld']),('nino34_psl',1,lab['n']),('dmi_psl',1,lab['dmi'])]
f,axs=plt.subplots(6,1,figsize=(10,11),dpi=200,sharex=True,gridspec_kw={'hspace':.12})
for a,(c,fc,yl) in zip(axs,P):
    y=k[c]*fc;a.plot(k.t,y,color='#9aa3ad',lw=.8,label=lab['raw'])
    a.plot(k.t,y.rolling(12,center=True).mean(),color='#222',lw=1.6,label=lab['rm'])
    a.axhline(0,color='k',lw=.5)
    if c=='nino34_psl':
        for h in (.5,-.5):a.axhline(h,color='k',lw=.4,ls=':')
    if c=='dmi_psl':
        for h in (.4,-.4):a.axhline(h,color='k',lw=.4,ls=':')
    for yy,col in((2023,'#eb6834'),(2025,'#2a78d6')):a.axvspan(yy+8/12,yy+1,color=col,alpha=.22,lw=0)
    a.set_ylabel(yl,fontsize=8);a.tick_params(labelsize=8);a.set_xlim(k.t.min(),2026)
    for s in('top','right'):a.spines[s].set_visible(False)
axs[0].legend(loc='upper left',fontsize=7,ncol=2,frameon=False)
axs[-1].set_xlabel('Tahun' if L=='id' else 'Year',fontsize=9)
f.savefig(f'/home/claude/out/fig/Gambar11_garis_{tag}_{L}.png',bbox_inches='tight')
