import sys,numpy as np,netCDF4 as n,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy import stats
L=sys.argv[1]
d=n.Dataset('/mnt/user-data/uploads/JurnalUpwelling/copernicus/cmems_mod_glo_phy_my_0.083deg_P1M-m_1795333680696.nc')
lon=d['longitude'][:];lat=d['latitude'][:]
tt=n.num2date(d['time'][:],d['time'].units);yr=np.array([x.year for x in tt]);mo=np.array([x.month for x in tt])
sel=np.isin(mo,[9,10,11,12]);yrs=np.arange(1993,2023)
def seas(k):
    v=d[k][:];v=v[:,0] if v.ndim==4 else v;v=np.ma.filled(v.astype(float),np.nan)
    return np.array([np.nanmean(v[sel&(yr==a)],0) for a in yrs])
V=[('thetao','SST','°C','RdBu_r',1),('zos','SSH','cm','RdBu_r',100),('so','Salinitas' if L=='id' else 'Salinity','','BrBG',1),('mlotst','MLD','m','PuOr_r',1)]
fig,axs=plt.subplots(1,4,figsize=(13,3.8),dpi=200,sharey=True)
land=None;out={}
for a,(k,nm,u,cm,f) in zip(axs,V):
    A=seas(k)*f;land=np.isnan(A[0])
    S=np.full(land.shape,np.nan);P=np.full(land.shape,np.nan)
    for i in range(land.shape[0]):
        for j in range(land.shape[1]):
            if not land[i,j]:
                r=stats.linregress(yrs,A[:,i,j]);S[i,j]=r.slope*10;P[i,j]=r.pvalue
    vm=np.nanpercentile(np.abs(S),98)
    a.pcolormesh(lon,lat,np.where(land,1,np.nan),cmap=matplotlib.colors.ListedColormap(['#d9d4c7']),shading='nearest')
    m=a.pcolormesh(lon,lat,np.ma.masked_invalid(S),cmap=cm,vmin=-vm,vmax=vm,shading='nearest')
    a.contourf(lon,lat,np.where(land,np.nan,(P>.05).astype(float)),levels=[.5,1.5],colors='none',hatches=['////'])
    a.add_patch(Rectangle((120.0,-6.3),0.8,1.2,fill=False,ec='k',lw=.9,ls='--'))
    a.set_xlim(118.5,122.42);a.set_ylim(-8.5,-4.5);a.set_aspect(1)
    a.set_title(f'{nm}'+(f' ({u}/'+('dekade)' if L=='id' else 'decade)') if u else (' (per dekade)' if L=='id' else ' (per decade)')),fontsize=9)
    a.set_xlabel('Bujur Timur (°)' if L=='id' else 'Longitude (°E)',fontsize=8)
    fig.colorbar(m,ax=a,orientation='horizontal',shrink=.9,pad=.18,aspect=25)
    bx=(lat[:,None]>-6.3)&(lat[:,None]<-5.1)&(lon[None,:]>120)&(lon[None,:]<120.8)&~land
    out[nm]=(np.nanmean(S[bx]),np.nanmean(P[bx]<.05))
axs[0].set_ylabel('Lintang (°)' if L=='id' else 'Latitude (°)')
fig.savefig(f'/home/claude/out/fig/Gambar6_tren_30tahun_{L}.png',bbox_inches='tight');print(out)
