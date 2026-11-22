import pandas as pd,numpy as np
from scipy.stats import pearsonr
k=pd.read_csv('klim_dmi_psl.csv').sort_values(['year','month'])
B0,B1=1993,2022
S=k[k.month.isin([9,10,11,12])].groupby('year').mean(numeric_only=True)
V={'SSH':'zos','SST':'thetao','Salinitas':'so','MLD':'mlotst','Arus':'spd'}
print('== Tabel 2: korelasi musiman Sep-Des, n=30 (1993-2022)')
base=S.loc[B0:B1];T2=[];T3=[]
for n,c in V.items():
    b=np.polyfit(base.index,base[c],1);r=base[c]-np.polyval(b,base.index);sd=r.std(ddof=1)
    rn,pn=pearsonr(r,base.nino34_psl);rd,pd_=pearsonr(r,base.dmi_psl)
    z=lambda y:(S.loc[y,c]-np.polyval(b,y))/sd
    T2.append((n,rn,pn,rd,pd_,b[0]*10*(100 if c=='zos' else 1)));T3.append((n,z(2023),z(2025)))
    print(f'{n:10s} Nino r={rn:+.2f} p={pn:.3f} | DMI r={rd:+.2f} p={pd_:.3f} | tren/dek={b[0]*10*(100 if c=="zos" else 1):+.3f} | z2023={z(2023):+.2f} z2025={z(2025):+.2f}')
# indices z for the two seasons
for n,c in [('Nino34','nino34_psl'),('DMI','dmi_psl')]:
    print(n,'2023 %.2f 2025 %.2f | base mean %.2f sd %.2f'%(S.loc[2023,c],S.loc[2025,c],base[c].mean(),base[c].std()))
print('== bulanan z (baseline 1993-2022, detrend fit on baseline)')
rows=[]
for n,c in V.items():
    for m in [9,10,11,12]:
        s=k[k.month==m].set_index('year')[c];bs=s.loc[B0:B1]
        b=np.polyfit(bs.index,bs.values,1);r=bs-np.polyval(b,bs.index);sd=r.std(ddof=1)
        z=lambda y:(s[y]-np.polyval(b,y))/sd
        rk=lambda y:int((r<(s[y]-np.polyval(b,y))).sum()+1)  # rank among 30 baseline + case => 1..31
        rows.append((n,m,round(z(2023),2),round(z(2025),2),rk(2023),rk(2025)))
D=pd.DataFrame(rows,columns=['var','bulan','z2023','z2025','rank2023_of31','rank2025_of31']);print(D.to_string(index=False));D.to_csv('z_bulanan_base1993_2022.csv',index=False)
print('== lag SST anom (detrended on baseline) vs DMI/Nino monthly, 1993-2022')
kb=k[(k.year>=B0)&(k.year<=B1)].reset_index(drop=True);t=np.arange(len(kb))
a=kb.thetao_anom.values;a=a-np.polyval(np.polyfit(t,a,1),t)
for col in ['dmi_psl','nino34_psl']:
    print(col,[round(pearsonr(a[l:],kb[col].values[:len(kb)-l])[0],2) for l in range(4)])
