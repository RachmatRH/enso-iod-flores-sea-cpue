import sys,numpy as np,pandas as pd,netCDF4 as n,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.stats import t as tdist
L=sys.argv[1]
d=n.Dataset('/mnt/user-data/uploads/JurnalUpwelling/copernicus/cmems_mod_glo_phy_my_0.083deg_P1M-m_1795333680696.nc')
lon=d['longitude'][:];lat=d['latitude'][:]
tt=n.num2date(d['time'][:],d['time'].units);yr=np.array([x.year for x in tt]);mo=np.array([x.month for x in tt])
sel=np.isin(mo,[9,10,11,12])
def seas(name):
    v=d[name][:];v=v[:,0] if v.ndim==4 else v
    v=np.ma.filled(v.astype(float),np.nan)[sel]
    y=yr[sel];yrs=np.arange(1993,2026)
    return yrs,np.array([np.nanmean(v[y==a],0) for a in yrs])
def detrend(A,yrs):
    out=np.full_like(A,np.nan)
    for i in range(A.shape[1]):
        for j in range(A.shape[2]):
            s=A[:,i,j]
            if np.isnan(s).any(): continue
            b=np.polyfit(yrs[:30],s[:30],1);out[:,i,j]=s-np.polyval(b,yrs)
    return out
V={'zos':'SSH','so':'Salinitas' if L=='id' else 'Salinity','thetao':'SST'}
U={'zos':'cm','so':'','thetao':'°C'};F={'zos':100,'so':1,'thetao':1}
A={}
for k in V: yrs,a=seas(k);A[k]=detrend(a,yrs)
land=np.isnan(A['zos'][0])
# DMI psl seasonal
dm=pd.read_csv('/mnt/user-data/uploads/1f8e0605-dmi.had.long.csv',skiprows=1,header=None,names=['d','v']);dm['d']=pd.to_datetime(dm.d)
dm=dm[(dm.d.dt.year.between(1993,2025))&dm.d.dt.month.isin([9,10,11,12])].groupby(dm.d.dt.year).v.mean().values
def panel(ax,Z,cmap,vmax,ttl=None):
    ax.pcolormesh(lon,lat,np.where(land,1,np.nan),cmap=matplotlib.colors.ListedColormap(['#d9d4c7']),shading='nearest')
    m=ax.pcolormesh(lon,lat,np.ma.masked_invalid(Z),cmap=cmap,vmin=-vmax,vmax=vmax,shading='nearest')
    ax.add_patch(Rectangle((120.0,-6.3),0.8,1.2,fill=False,ec='k',lw=1,ls='--'))
    ax.set_xlim(118.5,122.42);ax.set_ylim(-8.5,-4.5);ax.set_aspect(1)
    if ttl: ax.set_title(ttl,fontsize=9)
    return m
# --- Fig 2: anomaly composites
fig,axs=plt.subplots(2,3,figsize=(9.6,6.4),dpi=200,sharex=True,sharey=True)
cm={'zos':'RdBu_r','so':'BrBG','thetao':'RdBu_r'}
for j,k in enumerate(V):
    Z=A[k]*F[k];vm=np.nanpercentile(np.abs(Z[[2023-1993,2025-1993]]),98)
    for i,y in enumerate([2023,2025]):
        m=panel(axs[i,j],Z[y-1993],cm[k],vm,f'{V[k]} ({U[k]})' if U[k] else V[k]) if i==0 else panel(axs[i,j],Z[y-1993],cm[k],vm)
    fig.colorbar(m,ax=axs[:,j],orientation='horizontal',shrink=.85,pad=.14,aspect=30)
for i,y in enumerate([2023,2025]): axs[i,0].set_ylabel(f'{y}\n'+('Lintang (°)' if L=='id' else 'Latitude (°)'),fontsize=9)
for a in axs[1]: a.set_xlabel('Bujur Timur (°)' if L=='id' else 'Longitude (°E)',fontsize=8)
fig.savefig(f'/home/claude/out/fig/Gambar2_anomali_{L}.png',bbox_inches='tight')
# --- Fig 3: correlation maps with DMI
fig,axs=plt.subplots(1,3,figsize=(9.6,3.6),dpi=200,sharey=True)
for j,k in enumerate(V):
    R=np.full(land.shape,np.nan)
    for a in range(land.shape[0]):
        for b in range(land.shape[1]):
            if not land[a,b]: R[a,b]=np.corrcoef(A[k][:30,a,b],dm[:30])[0,1]
    m=panel(axs[j],R,'RdBu_r' if k!='zos' else 'RdBu_r',1,V[k])
    r=np.abs(R);tcrit=tdist.ppf(.975,28);rc=tcrit/np.sqrt(28+tcrit**2)
    ax=axs[j];ax.contourf(lon,lat,np.where(land,np.nan,(r<rc).astype(float)),levels=[.5,1.5],colors='none',hatches=['////'],zorder=5)
    ax.set_xlabel('Bujur Timur (°)' if L=='id' else 'Longitude (°E)',fontsize=8)
    if j==0: ax.set_ylabel('Lintang (°)' if L=='id' else 'Latitude (°)',fontsize=9)
    print(k,'box-mean r:',np.round(np.nanmean(R[(lat[:,None]>-6.3)&(lat[:,None]<-5.1)&(lon[None,:]>120)&(lon[None,:]<120.8)&~land]),2))
fig.colorbar(m,ax=axs,shrink=.8,pad=.02,label='r (DMI)')
fig.savefig(f'/home/claude/out/fig/Gambar3_korelasi_DMI_{L}.png',bbox_inches='tight')
