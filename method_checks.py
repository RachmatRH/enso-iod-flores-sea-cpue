"""Empirical checks of the methods used in the manuscript (sections 2.2, 2.5, 2.7, 3.1, 3.4).

Usage:  python method_checks.py DATA_DIR
DATA_DIR holds  copernicus/*P1M*.nc, Chl-2023, Chl-2025, sst-2023, sst-2025 (MODIS-Aqua L3 monthly, 4 km),
                dmi.had.long.csv, nino34.long.anom.csv, tangkapan_2023_trip.csv, tangkapan_2025_setting.csv.
A. GLORYS12V1 SST against MODIS SST in the fishing box
B. Surface divergence, and a trial upwelling index, against MODIS chlorophyll-a
   (the trial index = mean of scaled divergence and scaled SST contrast; it failed this test and is not used in the manuscript)
C. Linear trend, autocorrelation, permutation tests, detrended index, bootstrap of the SST sign reversal
D. Gamma against lognormal for positive catches
"""
import sys, os, glob, re, warnings
import numpy as np, pandas as pd, netCDF4 as nc, statsmodels.api as sm
from scipy import stats
from scipy.optimize import minimize
from scipy.ndimage import uniform_filter
warnings.filterwarnings('ignore')
D = sys.argv[1]
fl = lambda v: np.ma.filled(v[:].astype(float), np.nan)
d = nc.Dataset(glob.glob(os.path.join(D, 'copernicus', '*P1M*.nc'))[0]); t = nc.num2date(d['time'][:], d['time'].units)
Y, Mo = np.array([q.year for q in t]), np.array([q.month for q in t]); lat, lon = fl(d['latitude']), fl(d['longitude'])
M = {k: (fl(d[k])[:, 0] if d[k].ndim == 4 else fl(d[k])) for k in ('thetao', 'so', 'zos', 'mlotst', 'uo', 'vo')}
R = 6371000.; dy, dx = np.deg2rad(lat[1] - lat[0]), np.deg2rad(lon[1] - lon[0]); cl = np.cos(np.deg2rad(lat))[None, :, None]
div = (np.gradient(M['uo'], axis=2) / (R * cl * dx) + np.gradient(M['vo'] * cl, axis=1) / (R * cl * dy)) * 1e6
def nbr(z):
    m = np.isfinite(z); s, c = uniform_filter(np.where(m, z, 0), 5, mode='nearest'), uniform_filter(m.astype(float), 5, mode='nearest')
    return np.where(c > 0, s / np.maximum(c, 1e-9), np.nan)
cold = np.array([nbr(z) - z for z in M['thetao']]); U = (div / np.nanstd(div) + cold / np.nanstd(cold)) / 2
sea = np.isfinite(M['thetao'][0]); box = (lat[:, None] >= -6.3) & (lat[:, None] <= -5.1) & (lon[None, :] >= 120) & (lon[None, :] <= 120.8)

def grid(f, v, log):   # 4 km pixels averaged into each 1/12 degree cell (at least 2 pixels)
    q = nc.Dataset(f); a, la, lo = fl(q[v]), fl(q['lat']), fl(q['lon'])
    if 'qual_sst' in q.variables: a = np.where(fl(q['qual_sst']) <= 1, a, np.nan)
    if log: a = np.log10(np.where(a > 0, a, np.nan))
    I, J = np.meshgrid(np.rint((la - lat[0]) / (lat[1] - lat[0])).astype(int), np.rint((lo - lon[0]) / (lon[1] - lon[0])).astype(int), indexing='ij')
    ok = np.isfinite(a) & (I >= 0) & (I < len(lat)) & (J >= 0) & (J < len(lon)); s, c = np.zeros(sea.shape), np.zeros(sea.shape)
    np.add.at(s, (I[ok], J[ok]), a[ok]); np.add.at(c, (I[ok], J[ok]), 1)
    return np.where((c >= 2) & sea, s / np.maximum(c, 1), np.nan)
def modis(kind, pat, v, log):
    return {(y, int(re.search(r'\.(\d{4})(\d{2})', f)[2])): grid(f, v, log) for y in (2023, 2025) for f in glob.glob(os.path.join(D, f'{kind}-{y}', '**', pat), recursive=True)}
CH, SM = modis('Chl', '*chlor_a*.nc', 'chlor_a', True), modis('sst', '*x_sst*.nc', 'sst', False)
ix = lambda y, m: int(np.where((Y == y) & (Mo == m))[0][0])

k = {q: box & np.isfinite(SM[q]) & sea for q in sorted(SM)}
g, s = (np.array([a(q)[k[q]].mean() for q in k]) for a in (lambda q: M['thetao'][ix(*q)], lambda q: SM[q]))
print('A. GLORYS vs MODIS SST, box, n=%d months: r=%.2f, mean difference %+.2f C, RMSE %.2f C' % (len(g), np.corrcoef(g, s)[0, 1], (g - s).mean(), np.sqrt(((g - s) ** 2).mean())))

def rs(a, b):
    o = np.isfinite(a) & np.isfinite(b) & sea; return stats.spearmanr(a[o], b[o])[0]
for n, a in (('divergence', div), ('trial index', U)):
    r = [rs(a[ix(*q)], CH[q]) for q in sorted(CH)]; c = [rs(a[ix(2025, m)] - a[ix(2023, m)], CH[(2025, m)] - CH[(2023, m)]) for m in range(1, 13)]
    print(f'B. {n} vs log10 Chl-a across cells: same month median rho {np.median(r):+.2f} (n={len(r)}); change 2025-2023 median rho {np.median(c):+.2f} (n={len(c)})')
bx = lambda a: np.array([np.nanmean(z[box]) for z in a]); w = (Y >= 1993) & (Y <= 2022)
print('   trial index, box climatology by month:', pd.Series(bx(U)[w]).groupby(Mo[w]).mean().round(2).to_dict())

def ind(f):
    s = pd.read_csv(os.path.join(D, f)); s.columns = ['d', 'v']; s.d = pd.to_datetime(s.d); return s.set_index([s.d.dt.year, s.d.dt.month]).v
ni, dm = ind('nino34.long.anom.csv'), ind('dmi.had.long.csv')
K = pd.DataFrame({'year': Y, 'month': Mo, 'SSH': bx(M['zos']), 'SST': bx(M['thetao']), 'Salinity': bx(M['so']), 'MLD': bx(M['mlotst']), 'Speed': np.hypot(bx(M['uo']), bx(M['vo']))})
K['Nino34'] = [ni[(y, m)] for y, m in zip(Y, Mo)]; K['DMI'] = [dm[(y, m)] for y, m in zip(Y, Mo)]
S = K[K.month >= 9].groupby('year').mean().loc[1993:2022]; x = S.index.values.astype(float)
dt = lambda v: v - np.polyval(np.polyfit(x, v, 1), x); cor = lambda a, b: np.corrcoef(a, b)[0, 1]; rng = np.random.default_rng(1)
def perm(e, i): r = abs(cor(e, i)); return (1 + sum(abs(cor(e, rng.permutation(i))) >= r for _ in range(9999))) / 10000
print('C. seasonal series (n=30)')
for v in ('SSH', 'SST', 'Salinity', 'MLD', 'Speed'):
    e = dt(S[v].values); q = sm.OLS(S[v].values, np.c_[np.ones(30), x - x.mean(), (x - x.mean()) ** 2]).fit()
    print(f'   {v:9s} lag-1 r {cor(e[1:], e[:-1]):+.2f}; quadratic term p={q.pvalues[2]:.2f};', '; '.join(f'{n} r={cor(e, S[n]):+.2f} (index detrended {cor(e, dt(S[n].values)):+.2f}), parametric p={stats.pearsonr(e, S[n])[1]:.4f}, permutation p={perm(e, S[n].values):.4f}' for n in ('Nino34', 'DMI')))
E9 = {m: dt(K[(K.month == m) & K.year.between(1993, 2022)].SST.values) for m in (9, 10, 11, 12)}
for m, e in E9.items(): print(f'   SST month {m}:', '; '.join(f'{n} r={cor(e, S[n]):+.2f} (index detrended {cor(e, dt(S[n].values)):+.2f}), permutation p={perm(e, S[n].values):.4f}' for n in ('Nino34', 'DMI')))
for n in ('Nino34', 'DMI'):
    B = [cor(E9[12][j], S[n].values[j]) - cor(E9[9][j], S[n].values[j]) for j in (rng.integers(0, 30, 30) for _ in range(9999))]
    print(f'   SST r, December minus September, {n}: {cor(E9[12], S[n]) - cor(E9[9], S[n]):+.2f} (95% bootstrap CI {np.percentile(B, 2.5):.2f} to {np.percentile(B, 97.5):.2f})')

a = pd.read_csv(os.path.join(D, 'tangkapan_2023_trip.csv'), encoding='utf-8-sig'); q = pd.read_csv(os.path.join(D, 'tangkapan_2025_setting.csv'), encoding='utf-8-sig')
q['s'] = q.total_kg_calc.where(q.group == 'pelagis_kecil', 0.); q['c'] = q.total_kg_calc.where(q.species.str.contains('Cakalang'), 0.)
Z = pd.concat([pd.DataFrame(dict(year=2023, trip=a.trip, setting=1, s=a.kembung_kg + a.layang_kg, c=a.cakalang_kg.astype(float))), q[['year', 'trip', 'setting', 's', 'c']].groupby(['year', 'trip', 'setting'], as_index=False).sum()])
P = pd.concat([Z.assign(W=Z.s, G=0), Z.assign(W=Z.c, G=1)]); P = P[P.W > 0]; w = P.W.values; T = (P.year == 2025).astype(int); X = np.c_[np.ones(len(P)), T, P.G, T * P.G]
b = np.linalg.lstsq(X, np.log(w), rcond=None)[0]; sg = np.sqrt(((np.log(w) - X @ b) ** 2).mean())
nll = lambda p: -stats.gamma.logpdf(w, np.exp(p[4]), scale=np.exp(X @ p[:4] - p[4])).sum()
o = minimize(nll, np.r_[b, 0], method='Nelder-Mead', options=dict(maxiter=20000, maxfev=20000, xatol=1e-7, fatol=1e-7))
print('D. positive catches n=%d (year x group): AIC Gamma %.1f, lognormal %.1f' % (len(w), 10 + 2 * o.fun, 10 - 2 * stats.lognorm.logpdf(w, sg, scale=np.exp(X @ b)).sum()))
