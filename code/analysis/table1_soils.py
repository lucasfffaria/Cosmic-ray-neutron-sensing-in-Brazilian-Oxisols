"""Table 1 of the article (data/tables/Table1_soils.csv) and the Markdown rows of Tables 1 and S3 (printed)."""
import sys, os, json, csv
sys.path.insert(0, os.path.dirname(__file__))
from common import *
NUM = json.load(open(OUT + '/tables/numbers_main.json', encoding='utf-8'))
ag = {l['soil']: l for l in NUM['agro']}
NAMES = {'LAT_MEDIO_BR': ('Average Oxisol (96 Bw horizons)', 'Latossolos (mean)', 'Ottoni et al. (2024)'),
         'FERRALSOL_HYBRAS': ('Oxisol, HYBRAS mean (n = 355)', 'Latossolos (mean)', 'Ottoni et al. (2018)'),
         'P1_LAdx_BA': ('LAdx, Cruz das Almas, BA', 'Latossolo Amarelo Distrocoeso', 'Pessoa (2020)'),
         'P2_LVdf_SP': ('LVdf, Miguelópolis, SP', 'Latossolo Vermelho Distroférrico', 'Pessoa (2020)'),
         'P3_LVwf_SP': ('LVwf, Luís Antônio, SP', 'Latossolo Vermelho Acriférrico', 'Pessoa (2020)'),
         'P4_LBd_PR': ('LBd, Ponta Grossa, PR', 'Latossolo Bruno Distrófico', 'Pessoa (2020)'),
         'F1_LEd_MG': ('LVd-1, Sacramento, MG', 'Latossolo Vermelho Distrófico', 'Ferreira et al. (1999)'),
         'F2_LRd_MG': ('LVdf-2, Patos de Minas, MG', 'Latossolo Vermelho Distroférrico', 'Ferreira et al. (1999)'),
         'F3_LEd_MG': ('LVd-3, Rio Paranaíba, MG', 'Latossolo Vermelho Distrófico', 'Ferreira et al. (1999)'),
         'F4_LVd_MG': ('LVAd-4, São Gotardo, MG', 'Latossolo Vermelho-Amarelo Distrófico', 'Ferreira et al. (1999)'),
         'F5_LAa_ES': ('LAd-5, Marataízes, ES', 'Latossolo Amarelo Distrófico', 'Ferreira et al. (1999)'),
         'F6_LEd_MG': ('LVd-6, Lavras, MG', 'Latossolo Vermelho Distrófico', 'Ferreira et al. (1999)'),
         'F7_LUd_MG': ('LVAd-7, Viçosa, MG', 'Latossolo Vermelho-Amarelo Distrófico', 'Ferreira et al. (1999)'),
         'ARGISSOLO_HYBRAS': ('Ultisol, HYBRAS mean (n = 209)', 'Argissolos (mean)', 'Ottoni et al. (2018)'),
         'NEOSSOLO_QUARTZ': ('Quartzipsamment, HYBRAS sand class', 'Neossolo Quartzarênico', 'Ottoni et al. (2018)'),
         'SITIO_BA_PIVO': ('Site: Bahia centre pivot (assumed profile)', 'Latossolo Vermelho-Amarelo, medium texture', 'assumed'),
         'SITIO_GO_ARROZ': ('Site: Goiás rainfed rice (assumed profile)', 'Latossolo Vermelho Distroférrico', 'assumed'),
         'REF_SILICA': ('Reference quartz matrix', 'SiO2', 'Desilets et al. (2010)'),
         'REF_KOHLI': ('UTS reference soil', '75% SiO2 + 25% Al2O3 (vol.)', 'Köhli et al. (2021)')}
order = ['LAT_MEDIO_BR', 'FERRALSOL_HYBRAS', 'P1_LAdx_BA', 'P2_LVdf_SP', 'P3_LVwf_SP', 'P4_LBd_PR', 'F1_LEd_MG', 'F2_LRd_MG', 'F3_LEd_MG',
         'F4_LVd_MG', 'F5_LAa_ES', 'F6_LEd_MG', 'F7_LUd_MG', 'ARGISSOLO_HYBRAS', 'NEOSSOLO_QUARTZ', 'SITIO_BA_PIVO', 'SITIO_GO_ARROZ', 'REF_SILICA', 'REF_KOHLI']
rows = []
for s in order:
    b = soil_db[s]
    c = [x for x in cs if x['soil'] == s and x['study'] in ('S1', 'S7')][0]
    a = ag.get(s)
    rows.append(dict(id=s, soil=NAMES[s][0], sibcs=NAMES[s][1], source=NAMES[s][2], clay=b.get('clay'), rho_bd=c['rho_bd'],
                     LW=c['LW'], H_dry=c['H_gg'], Fe=c['Fe'] * 1000, OC=b.get('OC'), FC=a['fc'] if a else None, PWP=a['pwp'] if a else None,
                     ret_est=a['estimated_retention'] if a else None))
os.makedirs(OUT + '/tables', exist_ok=True)
with open(OUT + '/tables/Table1_soils.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator='\n'); w.writeheader(); w.writerows(rows)
for r in rows:
    print('| %s | %s | %s | %s | %.2f | %.3f | %.4f | %.0f | %s | %s | %s |' % (r['soil'], r['sibcs'], r['source'], r['clay'] if r['clay'] is not None else '–', r['rho_bd'], r['LW'], r['H_dry'], r['Fe'],
          ('%.1f' % r['OC']) if r['OC'] is not None else '–', ('%.3f' % r['FC'] + ('†' if r['ret_est'] else '')) if r['FC'] else '–', ('%.3f' % r['PWP']) if r['PWP'] else '–'))
# US soils for SI
print()
for s in sorted(set(x['soil'] for x in cs if x['study'] == 'S0' and x['soil'] != 'AGUA')):
    b = soil_db[s]; c = [x for x in cs if x['soil'] == s][0]
    print('| %s | %.2f | %.3f | %.4f | %.0f | %.1f |' % (b.get('name'), c['rho_bd'], c['LW'], c['H_gg'], c['Fe'] * 1000, b.get('OC')))
