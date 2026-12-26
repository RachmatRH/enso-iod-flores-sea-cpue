"""Analyses behind the revised manuscript (Tables 2, 4-7 and sections 3.1-3.5).

Usage:  python revision_analyses.py DATA_DIR [OUT_DIR]
DATA_DIR holds  copernicus/*P1M*.nc (monthly 1993-2025), copernicus/*P1D*.nc (daily Sep-Dec 2023 and 2025),
                dmi.had.long.csv, nino34.long.anom.csv (NOAA PSL),
                tangkapan_2023_trip.csv, tangkapan_2025_setting.csv (catch records, on request).
Writes to OUT_DIR:  klim_dmi_psl.csv  (fishing-box monthly means + indices; input of recompute_base.py)
                    setting_unik.csv  (one row per purse-seine set; input of cpue_models_review.py, fig_cpue2.py, fig_upw.py)
Unit of effort: one georeferenced purse-seine set.
"""
import sys, glob, os, warnings
import numpy as np, pandas as pd, netCDF4 as nc
from scipy import stats
from scipy.ndimage import uniform_filter
import statsmodels.api as sm
from statsmodels.genmod.cov_struct import Exchangeable
warnings.filterwarnings('ignore')
D = sys.argv[1]; OUT = sys.argv[2] if len(sys.argv) > 2 else '.'
os.makedirs(OUT, exist_ok=True)
VARS = {'SSH': 'zos', 'SST': 'thetao', 'Salinity': 'so', 'MLD': 'mlotst', 'Speed': 'spd'}
B0, B1 = 1993, 2022

def load(path):
    d = nc.Dataset(path)
    t = nc.num2date(d['time'][:], d['time'].units)
    # plain arrays: masked coordinates break the nearest-cell search below
    lat, lon = (np.ma.filled(d[k][:].astype(float), np.nan) for k in ('latitude', 'longitude'))
    x = {}
    for k in ('thetao', 'so', 'zos', 'mlotst', 'uo', 'vo'):
        a = np.ma.filled(d[k][:].astype(float), np.nan); x[k] = a[:, 0] if a.ndim == 4 else a
    x['spd'] = np.hypot(x['uo'], x['vo'])
    return pd.to_datetime([f'{q.year}-{q.month:02d}-{q.day:02d}' for q in t]), lat, lon, x

tm, lat, lon, M = load(glob.glob(os.path.join(D, 'copernicus', '*P1M*.nc'))[0])
box = (lat[:, None] >= -6.3) & (lat[:, None] <= -5.1) & (lon[None, :] >= 120) & (lon[None, :] <= 120.8)
bm = lambda a: np.array([np.nanmean(z[box]) for z in a])

# ---------- 1. fishing-box monthly means and climate indices
def index(f):
    s = pd.read_csv(os.path.join(D, f)); s.columns = ['d', 'v']; s.d = pd.to_datetime(s.d)
    return s.set_index([s.d.dt.year, s.d.dt.month]).v
nino, dmi = index('nino34.long.anom.csv'), index('dmi.had.long.csv')
k = pd.DataFrame({'year': tm.year, 'month': tm.month, **{c: bm(M[c]) for c in VARS.values()}})
k['spd'] = np.hypot(bm(M['uo']), bm(M['vo']))   # current speed of the box = magnitude of the box-mean velocity
k['nino34_psl'] = [nino[(y, m)] for y, m in zip(k.year, k.month)]
k['dmi_psl'] = [dmi[(y, m)] for y, m in zip(k.year, k.month)]
base = k[k.year.between(B0, B1)]
for c in VARS.values():
    k[c + '_anom'] = k[c] - k.month.map(base.groupby('month')[c].mean())
k.to_csv(os.path.join(OUT, 'klim_dmi_psl.csv'), index=False)

def detr(s): return s - np.polyval(np.polyfit(s.index, s, 1), s.index)
S = k[k.month >= 9].groupby('year').mean(numeric_only=True).loc[B0:B1]
print('== Table 2: detrended calendar-month values vs Sep-Dec mean index, n=30')
for n, c in VARS.items():
    r = []
    for m in (9, 10, 11, 12):
        s = detr(k[(k.month == m) & k.year.between(B0, B1)].set_index('year')[c])
        r += ['%+.2f (p=%.4f)' % stats.pearsonr(s, S[i]) for i in ('nino34_psl', 'dmi_psl')]
    print(f'{n:9s} Nino3.4 {r[0::2]}\n          DMI     {r[1::2]}')
print('== Partial correlations (seasonal), df=27; r(Nino3.4,DMI)=%.2f' % np.corrcoef(S.nino34_psl, S.dmi_psl)[0, 1])
def pcor(x, y, z):
    f = lambda q: q - np.polyval(np.polyfit(z, q, 1), z)
    r = np.corrcoef(f(x), f(y))[0, 1]; return r, 2 * stats.t.sf(abs(r) * np.sqrt(27 / (1 - r * r)), 27)
for n in ('SSH', 'SST'):
    x = detr(S[VARS[n]]).values
    print(n, 'Nino3.4|DMI %.2f p=%.4f' % pcor(x, S.nino34_psl.values, S.dmi_psl.values), 'DMI|Nino3.4 %.2f p=%.4f' % pcor(x, S.dmi_psl.values, S.nino34_psl.values))
print('== Lag correlations of SST anomaly (index leading 0-3 months)')
b = k[k.year.between(B0, B1)].reset_index(drop=True); x = detr(b.thetao_anom).values; late = np.where(b.month >= 9)[0]
for i in ('dmi_psl', 'nino34_psl'):
    y = b[i].values
    print(i, 'all months', [round(float(np.corrcoef(x[l:], y[:len(y) - l])[0, 1]), 2) for l in range(4)], '| Sep-Dec SST', [round(float(np.corrcoef(x[late], y[late - l])[0, 1]), 2) for l in range(4)])

# ---------- 2. purse-seine sets, with daily GLORYS12V1 values at the nearest cell (land = missing)
a = pd.read_csv(os.path.join(D, 'tangkapan_2023_trip.csv'), encoding='utf-8-sig')
q = pd.read_csv(os.path.join(D, 'tangkapan_2025_setting.csv'), encoding='utf-8-sig')
A = pd.DataFrame(dict(year=2023, trip=a.trip, setting=1, date=a.date, lon=a.lon, lat=a.lat, kg_small=a.kembung_kg + a.layang_kg, cak=a.cakalang_kg.astype(float)))
q['kg_small'] = q.total_kg_calc.where(q.group == 'pelagis_kecil', 0.); q['cak'] = q.total_kg_calc.where(q.species.str.contains('Cakalang'), 0.)
rec = q[['year', 'trip', 'setting', 'date', 'lon', 'lat', 'kg_small', 'cak']]
u25 = rec.groupby(['year', 'trip', 'setting'], as_index=False).agg(dict(date='first', lon='first', lat='first', kg_small='sum', cak='sum'))
daily = {}
for f in glob.glob(os.path.join(D, 'copernicus', '*P1D*.nc')):
    t, _, _, z = load(f); daily[t[0].year] = (t, z)
def finish(d):
    d = pd.concat([A, d], ignore_index=True); d['month'] = pd.to_datetime(d.date).dt.month
    for c in VARS.values():
        d[c] = [daily[r.year][1][c][daily[r.year][0].get_loc(pd.Timestamp(r.date)), abs(lat - r.lat).argmin(), abs(lon - r.lon).argmin()] for r in d.itertuples()]
    return d
sets, sets70 = finish(u25), finish(rec)
sets.to_csv(os.path.join(OUT, 'setting_unik.csv'), index=False)

# ---------- 3. nominal CPUE and hurdle model (year x group; GEE clustered by trip)
def cpue(d, tag):
    print(f'== {tag}')
    for c, n in (('kg_small', 'small pelagics'), ('cak', 'skipjack')):
        x, y = d[d.year == 2023][c], d[d.year == 2025][c]
        print(f'{n:15s} 2023 {x.mean():.1f} kg/set (n={len(x)}, {(x > 0).mean():.0%} > 0) | 2025 {y.mean():.1f} (n={len(y)}, {(y > 0).mean():.0%} > 0) | Mann-Whitney p={stats.mannwhitneyu(x, y).pvalue:.3g}')
    d = d.assign(D=(d.year == 2025).astype(int), cl=d.year.astype(str) + '_' + d.trip.astype(str))
    s = pd.concat([d.assign(W=d.kg_small, G=0), d.assign(W=d.cak, G=1)]).sort_values('cl').reset_index(drop=True); s['pos'] = (s.W > 0).astype(int)
    for n, fam, dat, y in (('odds ratio, catch > 0', sm.families.Binomial(), s, 'pos'), ('ratio of catch if > 0', sm.families.Gamma(sm.families.links.Log()), s[s.W > 0], 'W')):
        f = sm.GEE.from_formula(f'{y}~D*G', groups='cl', data=dat, family=fam, cov_struct=Exchangeable()).fit()
        V = f.cov_params().loc[['D', 'D:G'], ['D', 'D:G']].values; bb = f.params[['D', 'D:G']].values
        for g, L in (('small pelagics', np.array([1, 0])), ('skipjack', np.array([1, 1]))):
            e = L @ bb; se = np.sqrt(L @ V @ L); print(f'  {n}, 2025 vs 2023, {g}: {np.exp(e):.3f} (95% CI {np.exp(e - 1.96 * se):.3f}-{np.exp(e + 1.96 * se):.3f})')
        print(f'  year x group interaction p = {f.pvalues["D:G"]:.4f}')
cpue(sets, 'All months, 68 sets in 2025'); cpue(sets[sets.month >= 10], 'October-December only')
cpue(sets70, 'Sensitivity: 70 records in 2025 as separate sets')
print('== Table 7: skipjack CPUE by month')
print(sets.groupby(['year', 'month']).cak.agg(kg_per_set='mean', pct_recorded=lambda v: 100 * (v > 0).mean(), n='size').round(0).astype(int))
print('== Spearman, CPUE vs daily ocean variables at set locations')
for y in (2023, 2025):
    for c in ('kg_small', 'cak'):
        z = sets[sets.year == y].dropna(subset=['thetao']); print(y, c, f'n={len(z)}', {n: 'rho=%.2f p=%.3f' % tuple(stats.spearmanr(z[c], z[v])) for n, v in VARS.items()})

# ---------- 4. divergence and upwelling-potential index at sets (monthly field, nearest ocean cell)
R = 6371000.; dy, dx = np.deg2rad(lat[1] - lat[0]), np.deg2rad(lon[1] - lon[0]); cl = np.cos(np.deg2rad(lat))[None, :, None]
div = (np.gradient(M['uo'], axis=2) / (R * cl * dx) + np.gradient(M['vo'] * cl, axis=1) / (R * cl * dy)) * 1e6
def nbr(z):
    m = np.isfinite(z); s, c = uniform_filter(np.where(m, z, 0), 5, mode='nearest'), uniform_filter(m.astype(float), 5, mode='nearest')
    return np.where(c > 0, s / np.maximum(c, 1e-9), np.nan)
cold = np.array([nbr(z) - z for z in M['thetao']]); U = (div / np.nanstd(div) + cold / np.nanstd(cold)) / 2
val = []
for r in sets.itertuples():
    i = int(np.where((tm.year == r.year) & (tm.month == r.month))[0][0])
    d2 = np.where(np.isfinite(div[i]) & np.isfinite(U[i]), (lat[:, None] - r.lat) ** 2 + (lon[None, :] - r.lon) ** 2, np.inf)
    j = np.unravel_index(d2.argmin(), d2.shape); val.append((div[i][j], U[i][j]))
sets[['div', 'U']] = val
print('== Upwelling-potential index (exploratory)')
for y in (2023, 2025):
    z = sets[sets.year == y]; w = (tm.year == y) & (tm.month >= 9)
    print(y, f'n={len(z)} divergence at sets {z["div"].mean():+.1f}e-6 s-1 | box-mean index {np.mean(bm(U[w])):.2f} | CPUE~index rho=%.2f p=%.2f' % tuple(stats.spearmanr(z.kg_small, z.U)))

# ---------- 5. November 2025 mixed layer depth
w = daily[2025][0].month == 11; m = pd.Series(bm(daily[2025][1]['mlotst'][w]), daily[2025][0][w])
print('== MLD Nov 2025: monthly %.1f m; daily 9-26 Nov range %.0f-%.0f m' % (k[(k.year == 2025) & (k.month == 11)].mlotst.item(), m['2025-11-09':'2025-11-26'].min(), m['2025-11-09':'2025-11-26'].max()))
for ms, n in (([9, 10, 11, 12], 'Sep-Dec'), ([9, 10, 12], 'without November')):
    s = k[k.month.isin(ms)].groupby('year').mlotst.mean(); r = detr(s.loc[B0:B1])
    print(f'   2025 MLD z, {n}: {(s[2025] - np.polyval(np.polyfit(range(B0, B1 + 1), s.loc[B0:B1], 1), 2025)) / r.std(ddof=1):+.2f}')
