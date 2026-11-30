#!/usr/bin/env python3
"""Medicoes algoritmicas: custo de cada etapa, multi-fonte vs uma-fonte-por-base, efeito do limite de tempo,
e guloso x solucao exata (programacao inteira) do MCLP para k = 1..6 novas bases."""
import time, json, importlib.util
import numpy as np, pandas as pd
from scipy.sparse.csgraph import dijkstra
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix, hstack, eye

spec = importlib.util.spec_from_file_location('m02', str(__import__('pathlib').Path(__file__).resolve().parent / '02_cobertura_samu.py'))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
OUT = m.OUT
R = {}
tm = lambda: time.perf_counter()

t = tm(); nos, lat, lon, a, b, d, spd, hw = m.build_graph(); R['t_leitura_grafo_s'] = tm() - t
n = len(nos)
t = tm(); G = m.matrix(n, a, b, d / spd * 60.0); R['t_matriz_esparsa_s'] = tm() - t
R['V'] = int(n); R['E'] = int(len(a))
dem = pd.read_csv(f'{OUT}/demanda_com_tempo.csv'); bases = pd.read_csv(f'{OUT}/bases_usadas.csv')
pop = dem['pop'].values; S = len(dem); B = len(bases)
src = np.unique(bases.no.values); R['bases'] = int(len(src)); R['setores'] = int(S)

# 1) multi-fonte (min_only) x uma execucao por base
t = tm(); d_multi = dijkstra(G, directed=False, indices=src, min_only=True); R['t_dijkstra_multifonte_s'] = tm() - t
t = tm(); d_sep = np.min(np.vstack([dijkstra(G, directed=False, indices=int(s)) for s in src]), axis=0); R['t_dijkstra_uma_por_base_s'] = tm() - t
R['multifonte_igual_separado'] = bool(np.allclose(d_multi, d_sep, equal_nan=True))

# 2) efeito do parametro limit na busca a partir de candidatos
cand = np.load(f'{OUT}/_cand_nodes.npy'); M = len(cand); R['candidatos'] = int(M)
sample = cand[:40]
for lim in (45, 90, np.inf):
    t = tm()
    for c in sample: dijkstra(G, directed=False, indices=int(c), limit=lim)
    R[f't_dijkstra_40cand_limit_{lim}_s'] = tm() - t
R['t_dijkstra_por_candidato_limit45_ms'] = R['t_dijkstra_40cand_limit_45_s'] / 40 * 1000
R['t_matriz_candidatos_estimado_s'] = R['t_dijkstra_por_candidato_limit45_ms'] / 1000 * M

# 3) guloso x exato
tt = np.load(f'{OUT}/_tt.npy')
t0 = dem.t_min.values
def greedy(C, cov0, K):
    covered = cov0.copy(); ch = []; ganhos = []
    for _ in range(K):
        g = (C & ~covered) @ pop
        j = int(np.argmax(g)); ch.append(j); ganhos.append(float(g[j])); covered |= C[j]
    return ch, ganhos
def exact(C, cov0, K):
    U = C & ~cov0
    idx = np.where(U.any(axis=0))[0]                 # setores ainda descobertos que algum candidato alcanca
    A = csr_matrix(U[:, idx].T.astype(float))        # linhas = setores, colunas = candidatos
    ns = len(idx)
    # variaveis: x_j (M) , y_i (ns). max sum pop_i y_i ; y_i - sum_j a_ij x_j <= 0 ; sum x <= K
    c = np.r_[np.zeros(M), -pop[idx]]
    A1 = hstack([-A, eye(ns)]).tocsr()
    A2 = csr_matrix(np.r_[np.ones(M), np.zeros(ns)][None, :])
    cons = [LinearConstraint(A1, -np.inf, 0), LinearConstraint(A2, 0, K)]
    t = tm()
    r = milp(c, constraints=cons, integrality=np.r_[np.ones(M), np.zeros(ns)], bounds=Bounds(0, 1))
    return -r.fun, tm() - t, int(round(r.x[:M].sum())), r.status
rows = []
for T in (15, 30, 45):
    C = tt <= T; cov0 = t0 <= T
    t = tm(); ch, gan = greedy(C, cov0, 6); tg = tm() - t
    for K in range(1, 7):
        gk = sum(gan[:K]); ex, te, nx, st = exact(C, cov0, K)
        rows.append(dict(T_min=T, k=K, guloso=gk, exato=ex, razao=gk / ex, t_exato_s=te, status=st, t_guloso_6_s=tg))
        print(rows[-1], flush=True)
ge = pd.DataFrame(rows); ge.to_csv(f'{OUT}/guloso_x_exato.csv', index=False)
R['razao_minima_guloso_exato'] = float(ge.razao.min())
json.dump(R, open(f'{OUT}/tempos_algoritmos.json', 'w'), indent=1)
print(json.dumps(R, indent=1))
