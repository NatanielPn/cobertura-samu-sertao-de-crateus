# Cobertura do SAMU 192 no entorno de Crateús (CE)

Código, dados de entrada pequenos, resultados e figuras do capítulo **"Cobertura do SAMU 192 no entorno de Crateús (CE): tempo de deslocamento em grafo viário aberto e localização de novas bases por algoritmo guloso e comparação com a solução exata"**, de Nataniel Parente Nogueira (Universidade Estadual do Ceará, ORCID 0009-0007-7338-7276).

## Estrutura
- `codigo/`: scripts em Python (numerados na ordem de execução).
- `dados/samu_bases_cnes.csv`: bases do SAMU obtidas na API de dados abertos do CNES (estabelecimentos do tipo unidade móvel pré-hospitalar, nome com "SAMU" ou "CIOPAER"; consulta de 25/11/2026).
- `dados_brutos/`: dados públicos grandes, que não ficam no repositório; veja `dados_brutos/LEIAME.md` para baixá-los.
- `resultados/`: tabelas e logs gerados pelos scripts (os números do capítulo).
- `figuras/`: figuras geradas (o capítulo usa `fig1_mapa_tempo.png` e `fig5_mapa_novas_bases.png`).

## Como reproduzir
```bash
pip install -r requirements.txt
# 1) baixar os dados brutos (dados_brutos/LEIAME.md)
mkdir -p dados_tratados
python codigo/01_extrair_malha_osm.py dados_brutos/nordeste-261124.osm.pbf dados_tratados   # malha viária (osm_nos.csv, osm_vias.csv)
python codigo/03_analise.py      # grafo, demanda, cobertura atual, sensibilidade e guloso
python codigo/04_figuras.py      # figuras
python codigo/05_algoritmos.py   # tempos de cada etapa e guloso x solução exata (p = 1 a 6)
```
`02_cobertura_samu.py` é um módulo usado por `03_analise.py` e `05_algoritmos.py` (grafo, demanda e funções comuns); não precisa ser executado separadamente.

Os caminhos são relativos à raiz do repositório. Os tempos de execução dependem da máquina (o capítulo usa 2 núcleos).

## Fontes dos dados
IBGE (Censo 2022: malha e agregados por setor censitário), OpenStreetMap/Geofabrik (licença ODbL 1.0; dados © colaboradores do OpenStreetMap) e CNES/DATASUS (dados abertos). Referências completas no capítulo.

## Licença
O código e os resultados deste repositório estão sob a licença MIT (arquivo `LICENSE`). Os dados do OpenStreetMap seguem a ODbL 1.0, e os dados do IBGE e do CNES seguem os termos de uso de cada instituição; esses dados não fazem parte da licença MIT.
