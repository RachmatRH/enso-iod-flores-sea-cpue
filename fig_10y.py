import sys,numpy as np,netCDF4 as n,matplotlib,rasterio,os
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
L=sys.argv[1];B='/mnt/user-data/uploads/JurnalUpwelling/'
d=n.Dataset(B+'copernicus/cmems_mod_glo_phy_my_0.083deg_P1M-m_1795333680696.nc')
lon=d['longitude'][:];lat=d['latitude'][:]
tt=n.num2date(d['time'][:],d['time'].units);yr=np.array([x.year for x in tt]);mo=np.array([x.month for x in tt])
g=lambda k:np.ma.filled((d[k][:][:,0] if d[k][:].ndim==4 else d[k][:]).astype(float),np.nan)
mn={'id':['Jan','Feb','Mar','Apr','Mei','Jun','Jul','Agu','Sep','Okt','Nov','Des'],'en':['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec']}[L]
V=[('thetao','SST','°C',1),('zos','SSH','cm',100),('so','Salinitas' if L=='id' else 'Salinity','',1)]
for k,nm,u,fc in V:
    v=g(k)*fc;an=v.copy()
    for m in range(1,13): an[mo==m]=v[mo==m]-np.nanmean(v[mo==m],0)
    cm='BrBG' if k=='so' else 'RdBu_r'
    sub=an[(yr>=2016)&(yr<=2025)];vm=np.percentile(np.abs(sub[np.isfinite(sub)]),98)
    f,axs=plt.subplots(10,12,figsize=(12,10.8),dpi=170,gridspec_kw={'hspace':.04,'wspace':.03})
    for i,y in enumerate(range(2016,2026)):
        for j in range(12):
            a=axs[i,j];ki=np.where((yr==y)&(mo==j+1))[0][0]
            a.set_facecolor('#d9d4c7');im=a.pcolormesh(lon,lat,np.ma.masked_invalid(an[ki]),cmap=cm,vmin=-vm,vmax=vm,shading='nearest',rasterized=True)
            a.add_patch(Rectangle((120.0,-6.3),0.8,1.2,fill=False,ec='k',lw=.35))
            a.set_xlim(118.5,122.42);a.set_ylim(-8.5,-4.5);a.set_aspect(1);a.set_xticks([]);a.set_yticks([])
            if y in(2023,2025) and j+1 in(9,10,11,12):
                for s in a.spines.values(): s.set_edgecolor('#eb6834' if y==2023 else '#2a78d6');s.set_linewidth(1.6)
            if i==0:a.set_title(mn[j],fontsize=8,pad=2)
            if j==0:a.set_ylabel(str(y),fontsize=8,rotation=0,labelpad=14,va='center')
    cb=f.colorbar(im,ax=axs,shrink=.5,pad=.01,aspect=40);cb.set_label((f'Anomali {nm}' if L=='id' else f'{nm} anomaly')+(f' ({u})' if u else '')+('; bingkai = Sep–Des 2023 (oranye) dan 2025 (biru)' if L=='id' else '; frames = Sep–Dec 2023 (orange) and 2025 (blue)'),fontsize=8)
    f.savefig(f'/home/claude/out/fig/Gambar10_{nm}_2016_2025_bulanan_{L}.png',bbox_inches='tight');plt.close(f)
