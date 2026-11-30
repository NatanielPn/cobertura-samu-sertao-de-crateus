# Extrai a malha viaria (OSM) do recorte do Sertao de Crateus para CSV (arestas e nos)
import sys, csv, osmium
pbf, outdir = sys.argv[1], sys.argv[2]
LAT0, LAT1, LON0, LON1 = -6.4, -3.7, -41.8, -39.7   # recorte com folga
HW = {'motorway','trunk','primary','secondary','tertiary','unclassified','residential','service','track',
      'motorway_link','trunk_link','primary_link','secondary_link','tertiary_link','living_street','road'}
class H(osmium.SimpleHandler):
    def __init__(s):
        super().__init__(); s.ways=[]; s.nodes={}
    def way(s,w):
        hw=w.tags.get('highway')
        if hw not in HW: return
        try:
            pts=[(n.ref,n.lat,n.lon) for n in w.nodes]
        except osmium.InvalidLocationError:
            return
        if not any(LAT0<=la<=LAT1 and LON0<=lo<=LON1 for _,la,lo in pts): return
        for r,la,lo in pts: s.nodes[r]=(la,lo)
        s.ways.append((w.id,hw,w.tags.get('maxspeed',''),w.tags.get('surface',''),w.tags.get('oneway',''),
                       w.tags.get('ref',''),w.tags.get('name',''),[p[0] for p in pts]))
h=H(); h.apply_file(pbf, locations=True, idx='sparse_mem_array')
with open(outdir+'/osm_nos.csv','w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['node','lat','lon'])
    for k,(la,lo) in h.nodes.items(): w.writerow([k,la,lo])
with open(outdir+'/osm_vias.csv','w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['way','highway','maxspeed','surface','oneway','ref','name','nodes'])
    for x in h.ways: w.writerow(list(x[:7])+[' '.join(map(str,x[7]))])
print('vias',len(h.ways),'nos',len(h.nodes))
