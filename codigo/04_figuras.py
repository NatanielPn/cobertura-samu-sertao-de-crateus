import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
R=str(ROOT/'resultados'); F=str(ROOT/'figuras')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':'#9c9c9c','axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666','figure.dpi':200})
d=pd.read_csv(f'{R}/demanda_com_tempo.csv'); b=pd.read_csv(f'{R}/bases_usadas.csv'); r=pd.read_csv(f'{R}/cobertura.csv'); g=pd.read_csv(f'{R}/guloso.csv')
BL=['#84b9f3','#519ced','#1b64be','#0e3d7e']; OR='#f47230'
MUN={2301257:'Ararendá',2304103:'Crateús',2305605:'Independência',2305654:'Ipaporanga',2305902:'Ipueiras',2308609:'Monsenhor Tabosa',2309300:'Nova Russas',2309409:'Novo Oriente',2311009:'Poranga',2311264:'Quiterianópolis',2313203:'Tamboril'}
# Fig1 mapa
plt.rcParams.update({'font.size':7})
fig,ax=plt.subplots(figsize=(3.45,3.9))
bins=[0,15,30,45,1e9]; lab=['até 15 min','15–30 min','30–45 min','mais de 45 min']
for i in range(4):
    s=d[(d.t_min>bins[i])&(d.t_min<=bins[i+1])] if i>0 else d[d.t_min<=15]
    ax.scatter(s.lon,s.lat,s=np.clip(s['pop']/40,2,22),c=BL[i],edgecolors='white',linewidths=.3,label=f'{lab[i]}',zorder=2)
ax.scatter(b.lon,b.lat,marker='D',s=22,c=OR,edgecolors='white',linewidths=.8,zorder=4,label='Base do SAMU (CNES)')
for k,v in MUN.items():
    s=d[d.mun==k]; ax.annotate(v,(s.lon.mean(),s.lat.mean()),xytext=((0,-7) if v=='Monsenhor Tabosa' else (0,6) if v=='Tamboril' else (0,0)),textcoords='offset points',fontsize=5.5,color='#191919',ha=('right' if v=='Monsenhor Tabosa' else 'center'),zorder=5,
       bbox=dict(boxstyle='round,pad=0.15',fc='white',ec='none',alpha=.7))
ax.set_xlabel('Longitude'); ax.set_ylabel('Latitude'); ax.set_aspect(1/np.cos(np.radians(4.9)))
ax.legend(frameon=False,fontsize=6,loc='upper center',bbox_to_anchor=(0.5,-0.13),ncol=3,title='Tempo até a base mais próxima',title_fontsize=6)
ax.set_xlim(d.lon.min()-.06,d.lon.max()+.06); ax.set_ylim(d.lat.min()-.06,d.lat.max()+.06)   # recorte da regiao; bases fora do quadro nao aparecem
fig.tight_layout(); fig.savefig(f'{F}/fig1_mapa_tempo.png',dpi=300); plt.close()
# Fig2 barras por municipio (30 min) + 15 e 45
m=r[(r.escala==1.0)&r.base_set.str.startswith('todas')&r.recorte.isin(list(MUN.values()))]
pv=m.pivot_table(index='recorte',columns='T_min',values='frac').sort_values(30)
fig,ax=plt.subplots(figsize=(7.2,4.6)); y=np.arange(len(pv)); h=.26
for j,(T,c) in enumerate(zip([15,30,45],['#84b9f3','#2370cd','#0e3d7e'])):
    ax.barh(y+(j-1)*(h+.02),pv[T]*100,height=h,color=c,label=f'{T} min')
ax.set_yticks(y); ax.set_yticklabels(pv.index); ax.set_xlim(0,100); ax.set_xlabel('População coberta (%)')
ax.legend(frameon=False,ncol=3,loc='lower right',fontsize=8)
ax.grid(axis='x',color='#e5e5e5',lw=.6); ax.set_axisbelow(True)
fig.tight_layout(); fig.savefig(f'{F}/fig2_cobertura_municipio.png'); plt.close()
# Fig3 curva cobertura x tempo com faixa de sensibilidade

Ts=np.arange(0,91,1); pop=d['pop'].values
def curve(mask,sc): 
    t=(d.t_min.values-d.acesso_min.values)/sc+d.acesso_min.values
    return np.array([pop[mask&(t<=T)].sum()/pop[mask].sum()*100 for T in Ts])
fig,axs=plt.subplots(1,2,figsize=(7.4,3.8),sharey=True)
for ax,(nm,mask,col) in zip(axs,[('Rural',(d.situacao=='Rural').values,'#f47230'),('Urbana',(d.situacao=='Urbana').values,'#257de0')]):
    lo,hi=curve(mask,0.8),curve(mask,1.2); mid=curve(mask,1.0)
    ax.fill_between(Ts,lo,hi,color=col,alpha=.18,lw=0); ax.plot(Ts,mid,color=col,lw=2)
    for T in (15,30,45): ax.axvline(T,color='#c8c8c8',lw=.7,ls=':')
    ax.set_title(nm,fontsize=10,loc='left'); ax.set_xlabel('Tempo até a base (min)'); ax.set_xlim(0,90); ax.set_ylim(0,100)
    ax.grid(axis='y',color='#e5e5e5',lw=.6); ax.set_axisbelow(True)
axs[0].set_ylabel('População coberta (%)')
fig.tight_layout(); fig.savefig(f'{F}/fig3_curva_cobertura.png'); plt.close()
# Fig4 ganho guloso
gg=g[g.k.isin(['1','2','3'])].copy(); gg['k']=gg.k.astype(int)
fig,ax=plt.subplots(figsize=(7.2,3.8)); w=.25
for j,(T,c) in enumerate(zip([15,30,45],['#84b9f3','#2370cd','#0e3d7e'])):
    q=gg[gg.T_min==T].sort_values('k'); cum=(q.cobertura_final-q.cobertura_atual).values*100
    ax.bar(np.arange(1,4)+(j-1)*(w+.02),cum,width=w,color=c,label=f'{T} min')
    for xk,v in zip(np.arange(1,4)+(j-1)*(w+.02),cum): ax.text(xk,v+.4,f'{v:.1f}',ha='center',fontsize=7,color='#191919')
ax.set_xticks([1,2,3]); ax.set_xticklabels(['1 base nova','2 bases novas','3 bases novas'])
ax.set_ylabel('Ganho de cobertura (pontos percentuais)'); ax.legend(frameon=False,ncol=3,fontsize=8,loc='upper right')
ax.grid(axis='y',color='#e5e5e5',lw=.6); ax.set_axisbelow(True)
fig.tight_layout(); fig.savefig(f'{F}/fig4_ganho_guloso.png'); plt.close()
# Fig5 mapa: sedes sugeridas (T=30)
plt.rcParams.update({'font.size':7})
fig,ax=plt.subplots(figsize=(3.45,3.9))
cov=d.t_min<=30
ax.scatter(d[cov].lon,d[cov].lat,s=np.clip(d[cov]['pop']/40,2,22),c='#9dc8f7',edgecolors='white',linewidths=.3,label='Coberto em até 30 min',zorder=2)
ax.scatter(d[~cov].lon,d[~cov].lat,s=np.clip(d[~cov]['pop']/40,2,22),c='#0e3d7e',edgecolors='white',linewidths=.3,label='Fora de 30 min',zorder=2)
ax.scatter(b.lon,b.lat,marker='D',s=22,c=OR,edgecolors='white',linewidths=.8,zorder=4,label='Base existente')
q=g[(g.T_min==30)&g.k.isin(['1','2','3'])]
for _,row in q.iterrows():
    ax.scatter(row.lon,row.lat,marker='*',s=90,c='#191919',edgecolors='white',linewidths=.6,zorder=5)
    ax.annotate(f'{row.k}ª nova ({row.municipio})',(row.lon,row.lat),xytext=(4,4),textcoords='offset points',fontsize=5.5,
      bbox=dict(boxstyle='round,pad=0.15',fc='white',ec='none',alpha=.8),zorder=6)
ax.scatter([],[],marker='*',s=50,c='#191919',label='Nova base (guloso, 30 min)')
ax.set_xlabel('Longitude'); ax.set_ylabel('Latitude'); ax.set_aspect(1/np.cos(np.radians(4.9)))
ax.legend(frameon=False,fontsize=6,loc='upper center',bbox_to_anchor=(0.5,-0.13),ncol=2)
ax.set_xlim(d.lon.min()-.06,d.lon.max()+.06); ax.set_ylim(d.lat.min()-.06,d.lat.max()+.06)   # recorte da regiao; bases fora do quadro nao aparecem
fig.tight_layout(); fig.savefig(f'{F}/fig5_mapa_novas_bases.png',dpi=300); plt.close()
