"""CPUE models added in response to the co-author review (Dec 2026).
Input: setting_unik.csv, written by revision_analyses.py (one row per georeferenced purse-seine set; columns year,
trip, setting, kg_small, cak [skipjack kg], and daily GLORYS12V1 thetao, so, zos, mlotst, spd at the set location). Run: python3 cpue_models_review.py"""
import pandas as pd, numpy as np, statsmodels.api as sm
from statsmodels.genmod.cov_struct import Exchangeable
from statsmodels.gam.api import GLMGam, BSplines
from scipy import stats
d = pd.read_csv('setting_unik.csv'); d['D'] = (d.year == 2025).astype(int)
a = d[['year','trip','D','thetao','so','zos','mlotst','spd']].copy(); a['W'] = d.kg_small; a['G'] = 0
b = a.copy(); b['W'] = d.cak; b['G'] = 1
s = pd.concat([a, b]).reset_index(drop=True)
s['pos'] = (s.W > 0).astype(int); s['cl'] = s.year.astype(str) + '_' + s.trip.astype(str)
GAM = sm.families.Gamma(sm.families.links.Log()); BIN = sm.families.Binomial()
# 1. combined hurdle model, year x group, GEE clustered by trip
for name, fam, dat, y in [('logit (prob. of catch)', BIN, s, 'pos'), ('Gamma-log (catch if >0)', GAM, s[s.W > 0], 'W')]:
    f = sm.GEE.from_formula(f'{y}~D*G', groups='cl', data=dat, family=fam, cov_struct=Exchangeable()).fit()
    V = f.cov_params().loc[['D', 'D:G'], ['D', 'D:G']].values; bb = f.params[['D', 'D:G']].values
    for lab, L in [('small pelagics', np.array([1, 0])), ('skipjack', np.array([1, 1]))]:
        e = L @ bb; se = np.sqrt(L @ V @ L)
        print(f'{name} | 2025 vs 2023, {lab}: ratio {np.exp(e):.3f} (95% CI {np.exp(e-1.96*se):.3f}-{np.exp(e+1.96*se):.3f})')
    print(f'{name} | year x group interaction p = {f.pvalues["D:G"]:.4f}')
# 2. exploratory GAMs: one B-spline (df=4) at a time; LR and trip-clustered Wald tests
e = s.dropna(subset=['thetao'])
for name, fam, y, sub in [('logit', BIN, 'pos', e), ('Gamma', GAM, 'W', e[e.W > 0])]:
    sub = sub.reset_index(drop=True); X = sm.add_constant(sub[['D', 'G']].assign(DG=sub.D * sub.G)); gr = pd.factorize(sub.cl)[0]
    base = sm.GLM(sub[y], X, family=fam).fit()
    for c in ['thetao', 'so', 'zos', 'mlotst', 'spd']:
        bs = BSplines(sub[[c]], df=[4], degree=[3])
        g = GLMGam(sub[y], X, smoother=bs, family=fam).fit()
        lr = 2 * (g.llf - base.llf); k = len(g.params) - len(base.params); p_lr = 1 - stats.chi2.cdf(lr, k)
        gc = GLMGam(sub[y], X, smoother=bs, family=fam).fit(cov_type='cluster', cov_kwds={'groups': gr})
        idx = [i for i, n in enumerate(gc.params.index) if n.startswith(c)]
        bb = gc.params.iloc[idx].values; V = gc.cov_params().iloc[idx, idx].values; w = bb @ np.linalg.solve(V, bb)
        print(f'{name:5s} {c:7s} n={len(sub)}  LR p={p_lr:.3f}  clustered Wald p={1-stats.chi2.cdf(w,len(idx)):.4f}')
