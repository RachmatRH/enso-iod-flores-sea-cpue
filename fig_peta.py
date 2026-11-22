import sys,numpy as np,pandas as pd,netCDF4 as n,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
L=sys.argv[1] if len(sys.argv)>1 else 'id'
T={'id':dict(sst='SST rerata Sep–Des 1993–2022 (°C)',lon='Bujur Timur (°)',lat='Lintang (°)',box='Kotak penangkapan',
   y23='2023 (n = 35)',y25='2025 (n = 68)',land='Daratan'),
   'en':dict(sst='Mean Sep–Dec SST, 1993–2022 (°C)',lon='Longitude (°E)',lat='Latitude (°)',box='Fishing box',
   y23='2023 (n = 35)',y25='2025 (n = 68)',land='Land')}[L]
d=n.Dataset('/mnt/user-data/uploads/JurnalUpwelling/copernicus/cmems_mod_glo_phy_my_0.083deg_P1M-m_1795333680696.nc')
lon=d['longitude'][:];lat=d['latitude'][:]
t=n.num2date(d['time'][:],d['time'].units);mo=np.array([x.month for x in t]);yy=np.array([x.year for x in t])
sst=np.ma.masked_invalid(d['thetao'][:,0][np.isin(mo,[9,10,11,12])&(yy<=2022)]).mean(0)
c=pd.read_csv('/home/claude/out/analisis_pelagis_kecil.csv')
fig,ax=plt.subplots(figsize=(6.4,5.6),dpi=200)
land=np.ma.getmaskarray(sst)
ax.pcolormesh(lon,lat,np.where(land,1,np.nan),cmap=matplotlib.colors.ListedColormap(['#d9d4c7']),shading='nearest',zorder=1)
v=np.percentile(sst.compressed(),[2,98]);m=ax.pcolormesh(lon,lat,sst,cmap='YlOrRd',vmin=v[0],vmax=v[1],shading='nearest',zorder=2)
ax.add_patch(Rectangle((120.0,-6.3),0.8,1.2,fill=False,ec='k',lw=1.2,ls='--',zorder=4))
ax.text(120.02,-5.08,T['box'],fontsize=8,va='bottom',zorder=5)
for y,col,mk,lab in [(2023,'#eb6834','o',T['y23']),(2025,'#2a78d6','^',T['y25'])]:
    s=c[c.year==y];ax.scatter(s.lon,s.lat,s=20,c=col,marker=mk,ec='white',lw=.5,zorder=6,label=lab)
ax.legend(loc='lower left',fontsize=8,frameon=True,framealpha=.9)
ax.set_xlim(118.5,122.42);ax.set_ylim(-8.5,-4.5);ax.set_aspect(1)
ax.set_xlabel(T['lon']);ax.set_ylabel(T['lat'])
cb=fig.colorbar(m,ax=ax,shrink=.8,pad=.02,extend='max');cb.set_label(T['sst'],fontsize=8)
fig.tight_layout();fig.savefig(f'/home/claude/out/fig/Gambar1_peta_{L}.png');print(c.groupby('year')[['lon','lat']].agg(['min','max']))
