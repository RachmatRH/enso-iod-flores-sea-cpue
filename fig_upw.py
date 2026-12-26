import sys,numpy as np,pandas as pd,netCDF4 as n,matplotlib,rasterio,os
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.ndimage import uniform_filter
sys.path.insert(0,'/home/claude/out')
L=sys.argv[1];B='/mnt/user-data/uploads/JurnalUpwelling/';O='/home/claude/out/raster/'
d=n.Dataset(B+'copernicus/cmems_mod_glo_phy_my_0.083deg_P1M-m_1795333680696.nc')
lon,lat=(np.ma.filled(d[k][:].astype(float),np.nan) for k in ('longitude','latitude'))  # plain arrays: masked ones break the nearest-cell search
tt=n.num2date(d['time'][:],d['time'].units);yr=np.array([x.year for x in tt]);mo=np.array([x.month for x in tt]);ym=[f'{x.year}-{x.month:02d}' for x in tt]
g=lambda k:np.ma.filled((d[k][:][:,0] if d[k][:].ndim==4 else d[k][:]).astype(float),np.nan)
u=g('uo');v=g('vo');T=g('thetao');spd=np.hypot(u,v)
R=6371000.;dphi=np.deg2rad(lat[1]-lat[0]);dlam=np.deg2rad(lon[1]-lon[0]);cl=np.cos(np.deg2rad(lat))[None,:,None]
dudx=np.gradient(u,axis=2)/(R*cl*dlam);dvdy=np.gradient(v*cl,axis=1)/(R*cl*dphi)  # d(v cos)/dy / cos = div form
dvdx=np.gradient(v,axis=2)/(R*cl*dlam);dudy=np.gradient(u*cl,axis=1)/(R*cl*dphi)
div=(dudx+dvdy)*1e6;curl=(dvdx-dudy)*1e6   # 1e-6 s^-1
# cold contrast: local SST minus 5x5 neighbourhood mean (nan-aware)
def nbr(a):
    m=np.isfinite(a);s=uniform_filter(np.where(m,a,0),5,mode='nearest');c=uniform_filter(m.astype(float),5,mode='nearest')
    return np.where(c>0,s/np.maximum(c,1e-9),np.nan)
cold=np.array([-(T[i]-nbr(T[i])) for i in range(T.shape[0])])
land=np.isnan(T[0])
sdD=np.nanstd(div);sdC=np.nanstd(cold)
score=(div/sdD+cold/sdC)/2
# export rasters
sys.argv=['x'];exec(open('/home/claude/out/export_raster.py').read().split("d=n.Dataset")[0])
for nm,arr in [('divergensi_1e-6s',div),('vortisitas_1e-6s',curl),('kecepatan_arus_ms',spd),('kontras_dingin_c',cold),('indeks_potensi_upwelling',score)]:
    w(f'{O}glorys_stack/{nm}_1993_2025_bulanan.tif',arr,lon,lat,ym)
# ---------- figures
bt={'id':['Sep','Okt','Nov','Des'],'en':['Sep','Oct','Nov','Dec']}[L]
xl='Bujur Timur (°)' if L=='id' else 'Longitude (°E)';yl='Lintang (°)' if L=='id' else 'Latitude (°)'
c=pd.read_csv('/home/claude/out/setting_unik.csv');c['date']=pd.to_datetime(c.date);c['mo']=c.date.dt.month
def frame(a,y,m):
    a.set_facecolor('#d9d4c7');a.add_patch(Rectangle((120.0,-6.3),0.8,1.2,fill=False,ec='k',lw=.9,ls='--'))
    a.set_xlim(118.5,122.42);a.set_ylim(-8.5,-4.5);a.set_aspect(1)
    s=c[(c.year==y)&(c.mo==m)];a.scatter(s.lon,s.lat,s=7,c='k',marker='x',lw=.6,zorder=6)
def fig(arr,cm,vm,lab,fn,vec):
    f,axs=plt.subplots(2,4,figsize=(10,5.6),dpi=200,sharex=True,sharey=True,gridspec_kw={'hspace':.08})
    for i,y in enumerate([2023,2025]):
        for j,m in enumerate([9,10,11,12]):
            k=int(np.where((yr==y)&(mo==m))[0][0]);a=axs[i,j]
            im=a.pcolormesh(lon,lat,np.ma.masked_invalid(arr[k]),cmap=cm,vmin=-vm,vmax=vm,shading='nearest')
            if vec:
                q=2;a.quiver(lon[::q],lat[::q],np.ma.masked_invalid(u[k][::q,::q]),np.ma.masked_invalid(v[k][::q,::q]),scale=8,width=.003,color='k',zorder=5)
            frame(a,y,m)
            if i==0:a.set_title(bt[j],fontsize=9)
            if j==0:a.set_ylabel(f'{y}\n{yl}',fontsize=9)
            if i==1:a.set_xlabel(xl,fontsize=8)
    f.colorbar(im,ax=axs,shrink=.7,pad=.02,label=lab);f.savefig(f'/home/claude/out/fig/{fn}_{L}.png',bbox_inches='tight')
fig(div,'RdBu_r',(lambda a:np.percentile(a[np.isfinite(a)],97))(np.abs(div[np.isin(yr,[2023,2025])&np.isin(mo,[9,10,11,12])]).copy().ravel()),
    'Divergensi arus permukaan (10$^{-6}$ s$^{-1}$)' if L=='id' else 'Surface divergence (10$^{-6}$ s$^{-1}$)','Gambar7_arus_divergensi',True)
fig(score,'RdBu_r',2,'Indeks potensi upwelling (tanpa satuan)' if L=='id' else 'Upwelling potential index (unitless)','Gambar8_potensi_upwelling',False)
# ---------- does the index relate to catch? sample at catch points
bx=(lat[:,None]>-6.3)&(lat[:,None]<-5.1)&(lon[None,:]>120)&(lon[None,:]<120.8)&~land
rows=[]
for _,r in c.iterrows():
    k=int(np.where((yr==r.year)&(mo==r.mo))[0][0]);D2=(lat[:,None]-r.lat)**2+(lon[None,:]-r.lon)**2;D2=np.where(np.isfinite(div[k]),D2,np.inf);i,j=np.unravel_index(D2.argmin(),D2.shape)
    rows.append((r.year,r.mo,*[float(x) for x in (div[k][i,j],cold[k][i,j],score[k][i,j],np.nanmean(score[k][bx]),spd[k][i,j])]))
P=pd.DataFrame(rows,columns=['year','mo','div','cold','score','box_score','spd']);P['kg']=c.kg_small.fillna(0).values.astype(float);P=P.dropna()
P.to_csv('/home/claude/out/upw_at_catch.csv',index=False)
print(P.groupby('year')[['div','cold','score','box_score','spd']].mean().round(2))
print(pd.DataFrame({'year':yr[np.isin(mo,[9,10,11,12])&np.isin(yr,[2023,2025])],'mo':mo[np.isin(mo,[9,10,11,12])&np.isin(yr,[2023,2025])],
 'box_div':[np.nanmean(div[k][bx]) for k in np.where(np.isin(mo,[9,10,11,12])&np.isin(yr,[2023,2025]))[0]],
 'box_score':[np.nanmean(score[k][bx]) for k in np.where(np.isin(mo,[9,10,11,12])&np.isin(yr,[2023,2025]))[0]]}).round(2))
from scipy.stats import spearmanr
for y in (2023,2025):
    s=P[P.year==y];print(y,'rho kg~score %.2f p=%.2f | kg~div %.2f p=%.2f'%(*spearmanr(s.kg,s.score),*spearmanr(s.kg,s['div'])))
