import sys,numpy as np,pandas as pd,netCDF4 as n,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
L=sys.argv[1];B='/mnt/user-data/uploads/JurnalUpwelling/'
d=n.Dataset(B+'copernicus/cmems_mod_glo_phy_my_0.083deg_P1M-m_1795333680696.nc')
lon=d['longitude'][:];lat=d['latitude'][:]
tt=n.num2date(d['time'][:],d['time'].units);yr=np.array([x.year for x in tt]);mo=np.array([x.month for x in tt]);sel=np.isin(mo,[9,10,11,12])
g=lambda k:np.ma.filled((d[k][:][:,0] if d[k][:].ndim==4 else d[k][:]).astype(float),np.nan)
V={k:g(k) for k in ['thetao','zos','so','uo','vo']}
fr=[(1993,2003),(2004,2014),(2015,2025)]
m=lambda a,y0,y1:np.nanmean(a[sel&(yr>=y0)&(yr<=y1)],0)
allm=lambda a:np.nanmean(a[sel],0)
k2=pd.read_csv('/home/claude/out/klim_dmi_psl.csv');k2=k2[k2.month.isin([9,10,11,12])]
cols=[('thetao','SST','°C','RdBu_r',1),('zos','SSH','cm','RdBu_r',100),('so','Salinitas' if L=='id' else 'Salinity','','BrBG',1)]
land=np.isnan(V['zos'][0])
f,axs=plt.subplots(3,4,figsize=(12.5,9),dpi=200,sharex=True,sharey=True,gridspec_kw={'hspace':.1,'wspace':.05})
def deco(a):
    a.set_facecolor('#d9d4c7');a.add_patch(Rectangle((120.0,-6.3),0.8,1.2,fill=False,ec='k',lw=.9,ls='--'));a.set_xlim(118.5,122.42);a.set_ylim(-8.5,-4.5);a.set_aspect(1)
for j,(k,nm,u,cm,fc) in enumerate(cols):
    base=allm(V[k]);A=[(m(V[k],*p)-base)*fc for p in fr];vm=np.nanpercentile(np.abs(np.array(A)),98)
    for i in range(3):
        a=axs[i,j];im=a.pcolormesh(lon,lat,np.ma.masked_invalid(A[i]),cmap=cm,vmin=-vm,vmax=vm,shading='nearest');deco(a)
        if i==0:a.set_title((f'{nm} ({u})' if u else nm)+('\nanomali vs rerata 1993–2025' if L=='id' else '\nanomaly vs 1993–2025 mean'),fontsize=9)
    f.colorbar(im,ax=axs[:,j],orientation='horizontal',shrink=.85,pad=.05,aspect=25)
# current speed + vectors (absolute)
S=[np.hypot(m(V['uo'],*p),m(V['vo'],*p)) for p in fr];vmx=np.nanpercentile(np.array(S),98)
for i,p in enumerate(fr):
    a=axs[i,3];im=a.pcolormesh(lon,lat,np.ma.masked_invalid(S[i]),cmap='viridis',vmin=0,vmax=vmx,shading='nearest')
    q=2;a.quiver(lon[::q],lat[::q],np.ma.masked_invalid(m(V['uo'],*p)[::q,::q]),np.ma.masked_invalid(m(V['vo'],*p)[::q,::q]),scale=6,width=.003,color='w',zorder=5);deco(a)
    if i==0:a.set_title('Arus permukaan (m s$^{-1}$)' if L=='id' else 'Surface current (m s$^{-1}$)',fontsize=9)
f.colorbar(im,ax=axs[:,3],orientation='horizontal',shrink=.85,pad=.05,aspect=25)
for i,(y0,y1) in enumerate(fr):
    s=k2[(k2.year>=y0)&(k2.year<=y1)]
    axs[i,0].set_ylabel(f'{y0}–{y1}\n'+f'Niño 3.4 {s.nino34_psl.mean():+.2f}; DMI {s.dmi_psl.mean():+.2f}\n'+('Lintang (°)' if L=='id' else 'Latitude (°)'),fontsize=8)
for a in axs[2]:a.set_xlabel('Bujur Timur (°)' if L=='id' else 'Longitude (°E)',fontsize=8)
f.savefig(f'/home/claude/out/fig/Gambar9_tiga_frame_dekade_{L}.png',bbox_inches='tight')
for p in fr:
    s=k2[(k2.year>=p[0])&(k2.year<=p[1])];print(p,round(s.nino34_psl.mean(),2),round(s.dmi_psl.mean(),2))
