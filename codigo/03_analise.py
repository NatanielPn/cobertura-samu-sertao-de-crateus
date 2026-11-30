#!/usr/bin/env python3
"""Cobertura atual, sensibilidade e guloso (MCLP) para novas bases do SAMU no Sertao de Crateus."""
import sys, json, time
from pathlib import Path
CODIGO = Path(__file__).resolve().parent
sys.path.insert(0, str(CODIGO))
import numpy as np, pandas as pd
from scipy.sparse.csgraph import dijkstra
import importlib.util
spec = importlib.util.spec_from_file_location('m02', str(CODIGO / '02_cobertura_samu.py')); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)

OUT = m.OUT
nos, lat, lon, a, b, d, spd, hw = m.build_graph()
n = len(nos)
dem = pd.read_csv(f'{OUT}/demanda_setores.csv')
bases = pd.read_csv(f'{OUT}/bases_snap.csv')
n_excl = int((bases.snap_km > 0.5).sum())
bases_ok = bases[bases.snap_km <= 0.5].reset_index(drop=True)   # fora do recorte da malha OSM (distantes da regiao)
munis_cod = {int(str(k)[:6]) for k in m.MUN}
bases_ok['dentro'] = bases_ok.mun.isin(munis_cod)
print('bases usadas', len(bases_ok), '| excluidas por ficarem fora do recorte:', n_excl, '| dentro dos 11 municipios:', int(bases_ok.dentro.sum()))
bases_ok.to_csv(f'{OUT}/bases_usadas.csv', index=False)

T_LIST = [15, 30, 45]
SCALES = [0.8, 1.0, 1.2]    # fator multiplicativo sobre as velocidades

def graph_for(scale):
    return m.matrix(n, a, b, d / (spd*scale) * 60.0)

def time_from(G, nodes):
    dist = dijkstra(G, directed=False, indices=np.unique(nodes), min_only=True)
    return dist

def coverage_table(tdem, label):
    rows = []
    for T in T_LIST:
        cov = tdem <= T
        for nome, mask in [('Região', np.ones(len(dem), bool))] + [(v, dem.mun.values == k) for k, v in m.MUN.items()]:
            p = dem['pop'].values[mask].sum(); c = dem['pop'].values[mask & cov].sum()
            rows.append((label, T, nome, p, c, c/p if p else np.nan))
        for sit in ['Urbana', 'Rural']:
            mask = dem.situacao.values == sit
            p = dem['pop'].values[mask].sum(); c = dem['pop'].values[mask & cov].sum()
            rows.append((label, T, sit, p, c, c/p))
    return pd.DataFrame(rows, columns=['cenario', 'T_min', 'recorte', 'pop', 'coberta', 'frac'])

res = []
tdem_main = None
for scale in SCALES:
    G = graph_for(scale)
    for cen, bs in [('todas as bases do recorte', bases_ok), ('só bases dos 11 municípios', bases_ok[bases_ok.dentro])]:
        dist = time_from(G, bs.no.values)
        tdem = dist[dem.no.values] + dem.acesso_min.values
        t = coverage_table(tdem, f'{cen} | vel x{scale}')
        t['escala'] = scale; t['base_set'] = cen
        res.append(t)
        if scale == 1.0 and cen.startswith('todas'):
            tdem_main = tdem.copy(); dist_main = dist
res = pd.concat(res); res.to_csv(f'{OUT}/cobertura.csv', index=False)
dem['t_min'] = tdem_main
dem.to_csv(f'{OUT}/demanda_com_tempo.csv', index=False)
main = res[(res.escala == 1.0) & (res.base_set.str.startswith('todas'))]
print(main[main.recorte.isin(['Região', 'Urbana', 'Rural'])].to_string())

# ---------------- guloso MCLP ----------------
G1 = graph_for(1.0)
urb = dem[dem.situacao == 'Urbana']
cand = urb.groupby('no').agg(pop=('pop', 'sum'), mun=('mun', 'first'), n=('setor', 'count')).reset_index()
# sede: setor urbano mais populoso de cada municipio
seats = urb.sort_values('pop', ascending=False).groupby('mun').head(1)[['mun', 'no', 'setor', 'pop']]
cand_nodes = np.unique(np.r_[cand.no.values, seats.no.values])
print('candidatos', len(cand_nodes))
TMAX = max(T_LIST)
t0 = time.time()
covers = {T: np.zeros((len(cand_nodes), len(dem)), bool) for T in T_LIST}
tt = np.empty((len(cand_nodes), len(dem)), np.float32)
for i, cn in enumerate(cand_nodes):
    dd = dijkstra(G1, directed=False, indices=cn, limit=TMAX)
    tt[i] = dd[dem.no.values] + dem.acesso_min.values
    if i % 100 == 0: print(' cand', i, f'{time.time()-t0:.0f}s', flush=True)
for T in T_LIST: covers[T] = tt <= T
np.save(f'{OUT}/_tt.npy', tt); np.save(f'{OUT}/_cand_nodes.npy', cand_nodes)
pop = dem['pop'].values
out = []
for T in T_LIST:
    cov0 = tdem_main <= T
    base_cov = pop[cov0].sum() / pop.sum()
    C = covers[T]
    covered = cov0.copy(); chosen = []
    for k in range(1, 4):
        gain = (C & ~covered) @ pop
        j = int(np.argmax(gain))
        covered |= C[j]; chosen.append(j)
        sn = dem[dem.no == cand_nodes[j]].iloc[0]
        out.append((T, k, m.MUN[int(sn.mun)], float(lat[cand_nodes[j]]), float(lon[cand_nodes[j]]), float(gain[j]),
                    pop[covered].sum() / pop.sum(), base_cov))
    # exato k=1 e k=2 (conferencia do guloso)
    g1 = (C & ~cov0) @ pop
    best1 = g1.max()
    # k=2 exato: para cada par, ganho conjunto
    U = (C & ~cov0).astype(np.float32)
    best2 = 0.0
    P = pop.astype(np.float32)
    for i in range(len(cand_nodes)):
        both = (U[i][None, :] + U) > 0          # uniao com todos os outros
        val = both @ P
        best2 = max(best2, float(val.max()))
    out.append((T, 'exato_k1', '', 0, 0, float(best1), (pop[cov0].sum() + best1) / pop.sum(), base_cov))
    out.append((T, 'exato_k2', '', 0, 0, float(best2), (pop[cov0].sum() + best2) / pop.sum(), base_cov))
    print('T', T, 'guloso k=2 ->', pop[(cov0 | C[chosen[0]] | C[chosen[1]])].sum() - pop[cov0].sum(), ' exato k=2 ->', best2)
gr = pd.DataFrame(out, columns=['T_min', 'k', 'municipio', 'lat', 'lon', 'ganho_pop', 'cobertura_final', 'cobertura_atual'])
gr.to_csv(f'{OUT}/guloso.csv', index=False)
print(gr.to_string())
