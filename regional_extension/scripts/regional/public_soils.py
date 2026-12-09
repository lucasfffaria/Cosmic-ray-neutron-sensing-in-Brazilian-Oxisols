# -*- coding: utf-8 -*-
"""
Site soils assembled ONLY from public data (no data of the COSMIC-SWAMP project).

The soil database of the original campaign (../../code/model/soil_data) is not changed: the records below are
added to the database only in the regional extension, in the same format and through the same composition
engine (Resende et al., 1987, for the sulfuric attack), like the horizons of Ferreira et al. (1999).

SITIO_GO_PUB - COSMIC-SWAMP site of Goias (Fazenda Capivara, Embrapa Arroz e Feijao, Santo Antonio de Goias).
The box of the EIDC dataset (lon -49.298 to -49.293; lat -16.500 to -16.495) lies between profiles 2
(16 29'59" S, 49 17'35" W, 801 m) and 3 (16 29'44" S, 49 17'54" W, 795 m) of Santos et al. (2010, Embrapa
Arroz e Feijao, Documentos 258), both LATOSSOLO VERMELHO Acriferrico tipico (Oxisol), very clayey texture.
  - texture, carbon and sulfuric attack: mean of profiles 2 and 3 in the 0-30 cm layer, weighted by the
    thickness of the horizons (Tables 3 and 4);
  - bulk density and retention: intensively cropped area (brachiaria/soybean/common bean/RICE) of the same
    farm in Santos et al. (2009, CBCS), values read from Figures 1A and 2 (0-5 and 10-15 cm; gravimetric
    water content x bulk density);
  - Hm/(Hm+Gt) = 0.6 (ASSUMPTION: Latossolo Vermelho, hue 10R-2.5YR);
  - MnO and trace elements: default values of the original model.

Alternative retention (analysis only, no new simulations): Cunha et al. (2010, CONBEA) fitted van Genuchten
(mass basis, centrifuge method) to 40 plots of another Latossolo Vermelho of the same farm (320 g/kg of clay,
0-10 and 10-20 cm). By volume (x the bulk density of each plot), the mean is 0.346 at 10 kPa, like Santos et
al. (2009), but 0.297 at 1500 kPa (Santos: 0.223). The analysis of the sites computes the irrigation threshold
with both retentions.
"""
from crns.soils import Soil

# Santos et al. (2010), Documentos 258: (profile, horizon, top, base (cm), sand, silt, clay (g/kg),
#  C (g/kg), SiO2, Al2O3, Fe2O3, TiO2 (g/kg, H2SO4 attack))
HORIZONS_DOC258 = [
    ('P2', 'Ap', 0, 20, 191, 160, 649, 18.5, 145.0, 186.0, 225.0, 5.3),
    ('P2', 'AB', 20, 32, 211, 120, 669, 11.9, 135.0, 176.0, 215.0, 2.9),
    ('P3', 'Ap1', 0, 10, 311, 120, 569, 19.3, 134.0, 145.0, 219.0, 5.0),
    ('P3', 'Ap2', 10, 31, 291, 80, 629, 13.3, 155.0, 152.0, 229.0, 5.1),
]
LAYER_CM = 30.0

# Santos et al. (2009), area S2 (intensive cropping with rice), read from the figures:
#  bulk density (Mg/m3) and gravimetric water content (g/g) at 10 kPa (pF 2), 33 kPa (pF 2.5) and 1500 kPa (pF 4.2)
SANTOS2009_S2 = {
    '0-5 cm': {'Ds': 1.18, 'w10': 0.27, 'w33': 0.235, 'w1500': 0.165},
    '10-15 cm': {'Ds': 1.44, 'w10': 0.255, 'w33': 0.23, 'w1500': 0.175},
}


# Cunha et al. (2010), Tables 1 (common bean) and 2 (maize): crop, tillage (CT conventional tillage, NT no-till),
#  layer (cm), cover crop, Ds (Mg/m3), theta_sat and theta_res (kg/kg), alpha (1/kPa), n
CUNHA2010_VG = [
    ('bean', 'CT', '0-10', 'fallow', 1.35, 0.365, 0.206, 2.438, 1.306),
    ('bean', 'CT', '0-10', 'sunn hemp', 1.31, 0.390, 0.210, 5.421, 1.326),
    ('bean', 'CT', '0-10', 'pigeon pea', 1.37, 0.356, 0.212, 2.941, 1.313),
    ('bean', 'CT', '0-10', 'velvet bean', 1.36, 0.363, 0.209, 3.920, 1.308),
    ('bean', 'CT', '0-10', 'sorghum', 1.33, 0.380, 0.205, 5.472, 1.319),
    ('bean', 'CT', '10-20', 'fallow', 1.40, 0.340, 0.204, 4.481, 1.300),
    ('bean', 'CT', '10-20', 'sunn hemp', 1.37, 0.353, 0.213, 4.124, 1.310),
    ('bean', 'CT', '10-20', 'pigeon pea', 1.37, 0.356, 0.216, 3.708, 1.291),
    ('bean', 'CT', '10-20', 'velvet bean', 1.38, 0.345, 0.211, 4.371, 1.305),
    ('bean', 'CT', '10-20', 'sorghum', 1.42, 0.328, 0.211, 5.806, 1.285),
    ('bean', 'NT', '0-10', 'fallow', 1.37, 0.353, 0.206, 4.201, 1.310),
    ('bean', 'NT', '0-10', 'sunn hemp', 1.32, 0.381, 0.203, 6.384, 1.306),
    ('bean', 'NT', '0-10', 'pigeon pea', 1.31, 0.392, 0.212, 5.471, 1.313),
    ('bean', 'NT', '0-10', 'velvet bean', 1.33, 0.374, 0.200, 5.851, 1.328),
    ('bean', 'NT', '0-10', 'sorghum', 1.28, 0.404, 0.204, 11.351, 1.317),
    ('bean', 'NT', '10-20', 'fallow', 1.37, 0.355, 0.206, 3.594, 1.312),
    ('bean', 'NT', '10-20', 'sunn hemp', 1.35, 0.363, 0.204, 5.390, 1.310),
    ('bean', 'NT', '10-20', 'pigeon pea', 1.39, 0.342, 0.213, 1.878, 1.310),
    ('bean', 'NT', '10-20', 'velvet bean', 1.39, 0.342, 0.209, 5.416, 1.283),
    ('bean', 'NT', '10-20', 'sorghum', 1.41, 0.331, 0.199, 3.062, 1.287),
    ('maize', 'CT', '0-10', 'fallow', 1.27, 0.414, 0.217, 5.723, 1.325),
    ('maize', 'CT', '0-10', 'sunn hemp', 1.25, 0.425, 0.213, 10.859, 1.306),
    ('maize', 'CT', '0-10', 'pigeon pea', 1.26, 0.419, 0.213, 8.567, 1.298),
    ('maize', 'CT', '0-10', 'velvet bean', 1.26, 0.420, 0.218, 6.593, 1.316),
    ('maize', 'CT', '0-10', 'sorghum', 1.21, 0.453, 0.216, 9.124, 1.305),
    ('maize', 'CT', '10-20', 'fallow', 1.35, 0.365, 0.222, 7.799, 1.290),
    ('maize', 'CT', '10-20', 'sunn hemp', 1.41, 0.331, 0.220, 3.156, 1.274),
    ('maize', 'CT', '10-20', 'pigeon pea', 1.38, 0.346, 0.223, 5.699, 1.288),
    ('maize', 'CT', '10-20', 'velvet bean', 1.42, 0.332, 0.222, 2.374, 1.284),
    ('maize', 'CT', '10-20', 'sorghum', 1.40, 0.336, 0.215, 7.258, 1.267),
    ('maize', 'NT', '0-10', 'fallow', 1.24, 0.433, 0.211, 10.889, 1.303),
    ('maize', 'NT', '0-10', 'sunn hemp', 1.30, 0.391, 0.214, 8.210, 1.294),
    ('maize', 'NT', '0-10', 'pigeon pea', 1.25, 0.428, 0.214, 10.913, 1.302),
    ('maize', 'NT', '0-10', 'velvet bean', 1.30, 0.396, 0.205, 10.856, 1.292),
    ('maize', 'NT', '0-10', 'sorghum', 1.32, 0.384, 0.198, 10.446, 1.275),
    ('maize', 'NT', '10-20', 'fallow', 1.34, 0.370, 0.212, 6.360, 1.284),
    ('maize', 'NT', '10-20', 'sunn hemp', 1.42, 0.328, 0.205, 2.705, 1.293),
    ('maize', 'NT', '10-20', 'pigeon pea', 1.35, 0.363, 0.216, 7.824, 1.270),
    ('maize', 'NT', '10-20', 'velvet bean', 1.39, 0.343, 0.206, 4.638, 1.285),
    ('maize', 'NT', '10-20', 'sorghum', 1.37, 0.353, 0.207, 7.199, 1.277),
]


def _vg(h_kpa, ts, tr, alpha, n):
    m = 1.0 - 1.0 / n
    return tr + (ts - tr) * (1.0 + (alpha * h_kpa) ** n) ** (-m)


def retention_cunha2010():
    """(Ds, fc10, fc33, pwp), volumetric: mean of the 40 plots (theta by mass x Ds of the plot)."""
    v = [(r[4], _vg(10, *r[5:]) * r[4], _vg(33, *r[5:]) * r[4], _vg(1500, *r[5:]) * r[4]) for r in CUNHA2010_VG]
    return tuple(sum(x[i] for x in v) / len(v) for i in range(4))


def alternative_retentions():
    """Alternative retentions used only in the analysis (no new simulations): soil -> {key: dict}."""
    ds, fc10, fc33, pwp = retention_cunha2010()
    return {'SITIO_GO_PUB': {'cunha2010': dict(
        rho_bd=round(ds, 3), fc10=round(fc10, 3), fc33=round(fc33, 3), pwp=round(pwp, 3),
        source='Cunha et al. (2010, CONBEA): van Genuchten fit of 40 plots of a Red Latosol (Oxisol) with '
               '320 g/kg of clay on the same farm (0-20 cm; centrifuge), volumetric')}}


def layer_mean(profiles=('P2', 'P3'), layer=LAYER_CM):
    """Mean over 0-layer (cm) of each profile, weighted by the thickness, and then the mean of the profiles."""
    keys = ('sand', 'silt', 'clay', 'C', 'SiO2', 'Al2O3', 'Fe2O3', 'TiO2')
    per_profile = []
    for p in profiles:
        total, weight = {k: 0.0 for k in keys}, 0.0
        for h in HORIZONS_DOC258:
            if h[0] != p:
                continue
            thick = max(0.0, min(h[3], layer) - h[2])
            if thick <= 0:
                continue
            for k, v in zip(keys, h[4:]):
                total[k] += v * thick
            weight += thick
        per_profile.append({k: total[k] / weight for k in keys})
    return {k: sum(d[k] for d in per_profile) / len(per_profile) for k in keys}


def retention_santos2009():
    """(Ds, fc10, fc33, pwp), volumetric, mean of 0-5 and 10-15 cm."""
    v = list(SANTOS2009_S2.values())
    ds = sum(x['Ds'] for x in v) / len(v)
    fc10 = sum(x['w10'] * x['Ds'] for x in v) / len(v)
    fc33 = sum(x['w33'] * x['Ds'] for x in v) / len(v)
    pwp = sum(x['w1500'] * x['Ds'] for x in v) / len(v)
    return ds, fc10, fc33, pwp


def extra_soils():
    m = layer_mean()
    ds, fc10, fc33, pwp = retention_santos2009()
    return [dict(
        id='SITIO_GO_PUB', group='site',
        name='COSMIC-SWAMP site, Goias - Latossolo Vermelho acriferrico, very clayey (public data, 0-30 cm)',
        sibcs='LVwf (Latossolo Vermelho Acriferrico tipico)',
        source='Santos et al. (2010, Embrapa Arroz e Feijao, Doc. 258), profiles 2 and 3; '
               'Santos et al. (2009, CBCS) for bulk density and retention',
        location='Fazenda Capivara, Santo Antonio de Goias-GO', lat=-16.4975, lon=-49.2955, altitude_m=801.0,
        kind='sulfuric_attack',
        clay=round(m['clay'], 1), silt=round(m['silt'], 1), sand=round(m['sand'], 1),
        oxides={'SiO2': round(m['SiO2'], 2), 'Al2O3': round(m['Al2O3'], 2),
                'Fe2O3': round(m['Fe2O3'], 2), 'TiO2': round(m['TiO2'], 2)},
        hm_ratio=0.6, OC=round(m['C'], 2), rho_bd=round(ds, 2),
        fc10=round(fc10, 3), fc33=round(fc33, 3), pwp=round(pwp, 3),
        assumptions=['Hm/(Hm+Gt) = 0.6 (not measured)',
                     'bulk density and retention of another area of the same farm (intensive cropping with '
                     'rice), read from the figures of Santos et al. (2009)',
                     'P2O5 not analysed (0); MnO and traces at the model defaults']),
    ]


IDS = ['SITIO_GO_PUB']


def add(soil_db):
    """Adds the public-data soils to the database (dict id -> Soil)."""
    for d in extra_soils():
        soil_db[d['id']] = Soil(d)
    return soil_db
