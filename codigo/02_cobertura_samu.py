#!/usr/bin/env python3
"""Cobertura do SAMU no Sertao de Crateus: grafo viario (OSM) + populacao por setor (Censo 2022)
+ bases SAMU (CNES). Dijkstra multi-fonte, cobertura por limiar de tempo e guloso para MCLP."""
import sqlite3, json, sys, itertools, time
import numpy as np, pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra, connected_components
from scipy.spatial import cKDTree
import shapely

from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent   # raiz do repositório
P = str(ROOT)
GPKG = str(ROOT / 'dados_brutos' / 'CE_setores_CD2022.gpkg')
OUT = str(ROOT / 'resultados')
MUN = {2301257:'Ararendá',2304103:'Crateús',2305605:'Independência',2305654:'Ipaporanga',2305902:'Ipueiras',
       2308609:'Monsenhor Tabosa',2309300:'Nova Russas',2309409:'Novo Oriente',2311009:'Poranga',
       2311264:'Quiterianópolis',2313203:'Tamboril'}
SPEED = {'trunk':80,'trunk_link':50,'primary':70,'primary_link':45,'secondary':60,'secondary_link':40,
         'tertiary':50,'tertiary_link':35,'unclassified':40,'residential':30,'living_street':20,'service':20,'track':25}
UNPAVED = {'unpaved','dirt','ground','compacted','gravel','sand','earth','mud','fine_gravel','grass','dirt/sand','pebblestone'}
ACCESS_KMH = 20.0   # trecho fora da via (do centroide do setor ate o no viario mais proximo)

def hav(la1, lo1, la2, lo2):
    R = 6371.0088
    p1, p2 = np.radians(la1), np.radians(la2)
    a = np.sin((p2-p1)/2)**2 + np.cos(p1)*np.cos(p2)*np.sin(np.radians(lo2-lo1)/2)**2
    return 2*R*np.arcsin(np.sqrt(a))

# ---------------- grafo ----------------
def build_graph():
    nos = pd.read_csv(f'{P}/dados_tratados/osm_nos.csv')
    vias = pd.read_csv(f'{P}/dados_tratados/osm_vias.csv', dtype=str, keep_default_na=False)
    idx = {n:i for i,n in enumerate(nos.node.values)}
    lat = nos.lat.values; lon = nos.lon.values
    a_l, b_l, spd_l, hw_l = [], [], [], []
    for hw, surf, nodes in zip(vias.highway, vias.surface, vias.nodes):
        ids = [idx[int(x)] for x in nodes.split() if int(x) in idx]
        if len(ids) < 2: continue
        v = SPEED.get(hw, 30)
        if surf in UNPAVED and hw != 'track': v = min(v, 40)
        a_l.extend(ids[:-1]); b_l.extend(ids[1:]); spd_l.extend([v]*(len(ids)-1)); hw_l.extend([hw]*(len(ids)-1))
    a = np.array(a_l); b = np.array(b_l); spd = np.array(spd_l, float)
    d = hav(lat[a], lon[a], lat[b], lon[b])          # km
    return nos, lat, lon, a, b, d, spd, np.array(hw_l)

def matrix(n, a, b, minutes):
    return coo_matrix((np.r_[minutes, minutes], (np.r_[a, b], np.r_[b, a])), shape=(n, n)).tocsr()

# ---------------- demanda ----------------
def load_demand():
    con = sqlite3.connect(f'file:{GPKG}?mode=ro', uri=True)
    rows = con.execute('select CD_SETOR, CD_MUN, SITUACAO, geom from CE_setores_CD2022').fetchall()
    pop = pd.read_csv(str(ROOT / 'dados_brutos' / 'CE_agregados_setores_basico.csv'), sep=';', dtype=str)
    pop['pop'] = pd.to_numeric(pop.v0001)
    popmap = dict(zip(pop.CD_SETOR, pop['pop']))
    out = []
    for cd, mun, sit, g in rows:
        if int(mun) not in MUN: continue
        flags = g[3]; env = {0:0,1:32,2:48,3:48,4:64}[(flags >> 1) & 7]
        geom = shapely.from_wkb(g[8+env:])
        c = geom.centroid
        if not geom.contains(c): c = geom.representative_point()
        out.append((cd, int(mun), sit, c.y, c.x, popmap.get(cd, np.nan)))
    d = pd.DataFrame(out, columns=['setor','mun','situacao','lat','lon','pop'])
    return d

def _unused(*a): pass

if __name__ == '__main__':
    t0 = time.time()
    nos, lat, lon, a, b, d, spd, hw = build_graph()
    n = len(nos)
    minutes = d / spd * 60.0
    G = matrix(n, a, b, minutes)
    nc, lab = connected_components(G, directed=False)
    big = np.bincount(lab).argmax()
    comp = np.where(lab == big)[0]
    print(f'nos {n}, arestas {len(a)}, componentes {nc}, maior={len(comp)} ({len(comp)/n:.1%}) [{time.time()-t0:.0f}s]')
    lat0 = float(np.mean(lat)); lon_ref = float(np.mean(lon)); coslat = np.cos(np.radians(lat0))
    tree = cKDTree(np.c_[(lat[comp]-lat0), (lon[comp]-lon_ref)*coslat])
    def snap_pts(la, lo):
        dist, k = tree.query(np.c_[(la-lat0), (lo-lon_ref)*coslat]); return comp[k], dist*111.195
    dem = load_demand()
    print('setores demanda', len(dem), 'sem populacao', dem['pop'].isna().sum(), 'pop total', dem['pop'].sum())
    dem['pop'] = dem['pop'].fillna(0)
    dem['no'], dem['snap_km'] = snap_pts(dem.lat.values, dem.lon.values)
    dem['acesso_min'] = dem.snap_km / ACCESS_KMH * 60
    bases = pd.read_csv(str(ROOT / 'dados' / 'samu_bases_cnes.csv'), sep=';')
    bases['loc'] = bases.lat.round(3).astype(str) + ',' + bases.lon.round(3).astype(str)
    bases = bases.drop_duplicates('loc').reset_index(drop=True)
    bases['no'], bases['snap_km'] = snap_pts(bases.lat.values, bases.lon.values)
    bases['mun'] = bases.codigo_municipio
    print('bases unicas', len(bases), 'snap max km', bases.snap_km.max().round(2))
    dem.to_csv(f'{OUT}/demanda_setores.csv', index=False)
    bases.to_csv(f'{OUT}/bases_snap.csv', index=False)
    json.dump({'nos':n,'arestas':int(len(a)),'maior_componente':int(len(comp))}, open(f'{OUT}/grafo_info.json','w'))
    np.save(f'{OUT}/_comp.npy', comp)
