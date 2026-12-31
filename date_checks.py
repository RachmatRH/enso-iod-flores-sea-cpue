"""Sensitivity of the between-year CPUE comparisons to uncertain dates in the 2023 catch records (section 2.7).

Usage:  python date_checks.py DATA_DIR
DATA_DIR holds tangkapan_2023_trip.csv and tangkapan_2025_setting.csv.
In six 2023 records the written weekday and date disagree (records 8, 19, 20, 21, 27, 35). Record 8, written as
3 September, is used as 3 October (weekday and record order); the other five keep the written date.
"""
import sys, os, warnings
import numpy as np, pandas as pd, statsmodels.api as sm, statsmodels.formula.api as smf
from scipy import stats
warnings.filterwarnings('ignore')
D = sys.argv[1]; rd = lambda f: pd.read_csv(os.path.join(D, f), encoding='utf-8-sig')
a, q = rd('tangkapan_2023_trip.csv'), rd('tangkapan_2025_setting.csv')
A = pd.DataFrame(dict(yr=0, no=a.trip, trip=a.trip.astype(str) + '_23', date=pd.to_datetime(a.date), s=(a.kembung_kg + a.layang_kg).astype(float), c=a.cakalang_kg.astype(float)))
q['s'] = q.total_kg_calc.where(q.group == 'pelagis_kecil', 0.); q['c'] = q.total_kg_calc.where(q.species.str.contains('Cakalang'), 0.)
B = q.groupby(['trip', 'setting'], as_index=False).agg(date=('date', 'first'), s=('s', 'sum'), c=('c', 'sum'))
B['yr'], B['no'], B['trip'], B['date'] = 1, -1, B.trip.astype(str) + '_25', pd.to_datetime(B.date)

def hurdle(Z):
    L = pd.concat([Z.assign(W=Z.s, G=0), Z.assign(W=Z.c, G=1)]).sort_values('trip'); L['pos'] = (L.W > 0).astype(int); ex = sm.cov_struct.Exchangeable
    for n, m in (('odds ratio of catch', smf.gee('pos~yr*G', 'trip', L, family=sm.families.Binomial(), cov_struct=ex()).fit()),
                 ('ratio of positive catch', smf.gee('W~yr*G', 'trip', L[L.W > 0], family=sm.families.Gamma(sm.families.links.Log()), cov_struct=ex()).fit())):
        r = []
        for c in ('yr=0', 'yr+yr:G=0'):
            t = m.t_test(c); lo, hi = np.exp(t.conf_int()[0]); r.append(f'{np.exp(t.effect[0]):.3f} ({lo:.3f}-{hi:.3f})')
        print(f'   {n}, 2025 vs 2023: small pelagic {r[0]}; skipjack {r[1]}; interaction p={m.pvalues["yr:G"]:.4f}')

moved = lambda no, d: A.assign(date=A.date.where(A.no != no, pd.Timestamp(d)))
for t, X in (('As in the manuscript', A), ('Six records left out', A[~A.no.isin([8, 19, 20, 21, 27, 35])]),
             ('Record 8 kept at 3 September', moved(8, '2023-09-03')), ('Record 27 moved to 20 December', moved(27, '2023-12-20'))):
    for p, m0 in (('all months', 1), ('October-December', 10)):
        x, b = X[X.date.dt.month >= m0], B; u = lambda k: stats.mannwhitneyu(x[k], b[k]).pvalue
        print(f'{t}, {p}: n 2023={len(x)}; CPUE 2023 small pelagic {x.s.mean():.0f}, skipjack {x.c.mean():.0f} kg per set; Mann-Whitney p {u("s"):.1e}, {u("c"):.4f}')
        hurdle(pd.concat([x, b]))
