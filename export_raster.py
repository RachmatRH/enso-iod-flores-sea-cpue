import numpy as np,netCDF4 as n,rasterio,glob,os,zipfile,re
from rasterio.transform import from_origin
B='/mnt/user-data/uploads/JurnalUpwelling/';O='/home/claude/out/raster/';os.makedirs(O,exist_ok=True)
def w(path,arr,lon,lat,desc=None,nodata=-9999.):
    # arr: (bands,lat,lon) with lat ascending -> flip to north-up
    if arr.ndim==2: arr=arr[None]
    arr=np.where(np.isfinite(arr),arr,nodata).astype('float32')[:,::-1,:]
    rx=abs(lon[1]-lon[0]);ry=abs(lat[1]-lat[0]);T=from_origin(lon.min()-rx/2,lat.max()+ry/2,rx,ry)
    with rasterio.open(path,'w',driver='GTiff',height=arr.shape[1],width=arr.shape[2],count=arr.shape[0],dtype='float32',crs='EPSG:4326',transform=T,nodata=nodata,compress='deflate') as d:
        d.write(arr)
        if desc:
            for i,s in enumerate(desc): d.set_band_description(i+1,s)
d=n.Dataset(B+'copernicus/cmems_mod_glo_phy_my_0.083deg_P1M-m_1795333680696.nc')
lon=d['longitude'][:];lat=d['latitude'][:]
tt=n.num2date(d['time'][:],d['time'].units);ym=[f'{x.year}-{x.month:02d}' for x in tt];mo=np.array([x.month for x in tt])
os.makedirs(O+'glorys_stack',exist_ok=True);os.makedirs(O+'glorys_bulanan',exist_ok=True);os.makedirs(O+'glorys_anomali_stack',exist_ok=True)
names={'thetao':'sst_c','so':'salinitas','zos':'ssh_m','mlotst':'mld_m','uo':'u_ms','vo':'v_ms'}
for k,nm in names.items():
    v=d[k][:];v=v[:,0] if v.ndim==4 else v;v=np.ma.filled(v.astype(float),np.nan)
    w(f'{O}glorys_stack/{nm}_1993_2025_bulanan.tif',v,lon,lat,ym)
    os.makedirs(f'{O}glorys_bulanan/{nm}',exist_ok=True)
    for i,s in enumerate(ym): w(f'{O}glorys_bulanan/{nm}/{nm}_{s.replace("-","")}.tif',v[i],lon,lat,[s])
    if k in ('thetao','so','zos','mlotst'):
        an=v.copy()
        for m in range(1,13): an[mo==m]=v[mo==m]-np.nanmean(v[mo==m],0)
        w(f'{O}glorys_anomali_stack/{nm}_anomali_vs_klim1993_2025.tif',an,lon,lat,ym)
# MODIS
for var,tag in [('Chl','chlor_a'),('sst','sst')]:
    os.makedirs(f'{O}modis_{var.lower()}',exist_ok=True)
    for f in sorted(glob.glob(f'{B}{var}-20*/requested_files/*.nc')):
        dd=n.Dataset(f);k=[x for x in dd.variables if x in('chlor_a','sst')][0]
        la=dd['lat'][:];lo=dd['lon'][:];z=np.ma.filled(dd[k][:].astype(float),np.nan)
        if k=='sst' and 'qual_sst' in dd.variables:
            q=np.ma.filled(dd['qual_sst'][:].astype(float),9);z=np.where(q<=1,z,np.nan)
        ii=(la>=-8.5)&(la<=-4.5);jj=(lo>=118.5)&(lo<=122.42);z=z[np.ix_(ii,jj)]
        la2=la[ii];lo2=lo[jj]
        if la2[0]>la2[-1]: z=z[::-1];la2=la2[::-1]
        ymd=re.search(r'\.(\d{8})_',f).group(1)
        w(f'{O}modis_{var.lower()}/modis_{tag}_{ymd[:6]}.tif',z,lo2,la2,[ymd[:6]])
print(sum(len(f) for _,_,f in os.walk(O)),'files')
