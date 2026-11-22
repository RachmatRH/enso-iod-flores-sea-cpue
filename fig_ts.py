import sys,numpy as np,pandas as pd,netCDF4 as n,matplotlib,glob
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle
L=sys.argv[1];B='/mnt/user-data/uploads/JurnalUpwelling/'
bt={'id':['Sep','Okt','Nov','Des'],'en':['Sep','Oct','Nov','Dec']}[L]
xl='Bujur Timur (°)' if L=='id' else 'Longitude (°E)';yl='Lintang (°)' if L=='id' else 'Latitude (°)'
c=pd.read_csv('/home/claude/out/analisis_pelagis_kecil.csv');c['date']=pd.to_datetime(c.date);c['mo']=c.date.dt.month
def box(a): a.add_patch(Rectangle((120.0,-6.3),0.8,1.2,fill=False,ec='k',lw=.9,ls='--'));a.set_xlim(118.5,122.42);a.set_ylim(-8.5,-4.5);a.set_aspect(1)
def pts(a,y,m):
    s=c[(c.year==y)&(c.mo==m)];a.scatter(s.lon,s.lat,s=7,c='k',marker='x',lw=.6,zorder=6)
# ---- Chl-a MODIS
fig,axs=plt.subplots(2,4,figsize=(10,5.6),dpi=200,sharex=True,sharey=True,gridspec_kw={'hspace':.08})
for i,y in enumerate([2023,2025]):
    for j,m in enumerate([9,10,11,12]):
        f=glob.glob(f'{B}Chl-{y}/requested_files/*{y}{m:02d}01_*CHL*.nc')[0];d=n.Dataset(f)
        lat=d['lat'][:];lon=d['lon'][:];z=np.ma.filled(d['chlor_a'][:].astype(float),np.nan)
        ii=(lat>=-8.5)&(lat<=-4.5);jj=(lon>=118.5)&(lon<=122.42)
        Z=z[np.ix_(ii,jj)];a=axs[i,j]
        a.set_facecolor('#bdbdbd')
        im=a.pcolormesh(lon[jj],lat[ii],np.ma.masked_invalid(Z),cmap='viridis',norm=LogNorm(.1,3),shading='nearest')
        box(a);pts(a,y,m)
        if i==0:a.set_title(bt[j],fontsize=9)
        if j==0:a.set_ylabel(f'{y}\n{yl}',fontsize=9)
        if i==1:a.set_xlabel(xl,fontsize=8)
        print(y,m,'valid %.0f%%'%(100*np.isfinite(Z).mean()))
fig.colorbar(im,ax=axs,shrink=.7,pad=.02,label='Chl-a (mg m$^{-3}$)')
fig.savefig(f'/home/claude/out/fig/Gambar4_klorofil_bulanan_{L}.png',bbox_inches='tight')
# ---- GLORYS monthly anomalies (vs 1993-2025 monthly mean)
d=n.Dataset(B+'copernicus/cmems_mod_glo_phy_my_0.083deg_P1M-m_1795333680696.nc')
lon=d['longitude'][:];lat=d['latitude'][:]
tt=n.num2date(d['time'][:],d['time'].units);yr=np.array([x.year for x in tt]);mo=np.array([x.month for x in tt])
for k,ttl,fac,cm,un in [('zos','SSH',100,'RdBu_r','cm'),('thetao','SST',1,'RdBu_r','°C')]:
    v=d[k][:];v=v[:,0] if v.ndim==4 else v;v=np.ma.filled(v.astype(float),np.nan)*fac
    fig,axs=plt.subplots(2,4,figsize=(10,5.6),dpi=200,sharex=True,sharey=True,gridspec_kw={'hspace':.08})
    anoms={}
    for y in [2023,2025]:
        for m in [9,10,11,12]:
            Y=v[mo==m];yy=np.arange(1993,2026);Q=Y.reshape(len(yy),-1);ok=np.isfinite(Q).all(0)
            R=np.full(Q.shape[1],np.nan);X=np.vstack([yy-yy.mean(),np.ones(len(yy))]).T
            b=np.linalg.lstsq(X,Q[:,ok],rcond=None)[0];res=Q[:,ok]-X@b
            R[ok]=res[list(yy).index(y)];anoms[(y,m)]=R.reshape(Y.shape[1:])
    vm=np.nanpercentile(np.abs(np.array(list(anoms.values()))),98)
    for i,y in enumerate([2023,2025]):
        for j,m in enumerate([9,10,11,12]):
            a=axs[i,j];a.set_facecolor('#d9d4c7')
            im=a.pcolormesh(lon,lat,np.ma.masked_invalid(anoms[(y,m)]),cmap=cm,vmin=-vm,vmax=vm,shading='nearest')
            box(a);pts(a,y,m)
            if i==0:a.set_title(bt[j],fontsize=9)
            if j==0:a.set_ylabel(f'{y}\n{yl}',fontsize=9)
            if i==1:a.set_xlabel(xl,fontsize=8)
    fig.colorbar(im,ax=axs,shrink=.7,pad=.02,label=f'{"Anomali tanpa trend" if L=="id" else "Detrended anomaly"} {ttl} ({un})')
    fig.savefig(f'/home/claude/out/fig/Gambar5_{ttl}_bulanan_{L}.png',bbox_inches='tight')
