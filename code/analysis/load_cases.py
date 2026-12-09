"""Loads the campaign results (mcnp_simulations/analysis/crns_cases.csv + the meta.json of each run) into working records."""
import os as _os  # paths relative to the root of the supplementary material
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
import csv, json, os, math
D = _os.path.join(_ROOT, 'mcnp_simulations')

def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float('nan')

def crns_cases():
    rows = list(csv.DictReader(open(os.path.join(D, 'analysis', 'crns_cases.csv'), encoding='utf-8-sig'), delimiter=';'))
    out = []
    for r in rows:
        cid = r['case']
        m = json.load(open(os.path.join(D, 'runs', cid, 'meta.json'), encoding='utf-8'))
        c = m.get('composition', {})
        rb = f(r['rho_bd']); th = f(r['theta'])
        d = dict(id=cid, study=r['study'], soil=r['soil'], theta=th, rho_bd=rb, LW_table=f(r['LW (g/g)']),
                 N_epi=f(r['N epi']), err=f(r['error %']) / 100, N_thl=f(r['N THL']), N_franz=f(r['N Franz']),
                 N_therm=f(r['N thermal']), N_drf=f(r['N drf']), soil_frac=f(r['soil fraction']),
                 D86=f(r['D86 all (cm)']), D86s=f(r['D86 soil (cm)']), zstar=f(r['z* Franz (cm)']),
                 H_gg=c.get('H_g_g'), LW=c.get('LW_g_g'), SOCeq=c.get('SOCeq_g_g'), OM=c.get('OM_g_g'),
                 Corg=c.get('Corg_g_g'), Fe=c.get('Fe_g_g'), opts=m.get('soil_options') or {}, meta=m)
        if d['H_gg'] is not None and rb == rb and th == th:
            # mass of H per volume (g/cm3) and hydrogen mass fraction of the wet soil
            d['H_vol'] = d['H_gg'] * rb + 0.11190 * th
            d['wH'] = d['H_vol'] / (rb + th)
        out.append(d)
    return out
