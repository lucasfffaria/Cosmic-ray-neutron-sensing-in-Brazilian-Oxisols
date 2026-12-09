# -*- coding: utf-8 -*-
"""
MODEL C - response function (DRF) of a CRNS sensor: proportional counter
(BF3, as the CRS1000/B reference sensor of COSMIC-SWAMP, or He-3) inside a
polyethylene moderator (HDPE), optionally with a Cd sheet.

Each case irradiates the detector with MONOENERGETIC neutrons in a uniform
isotropic field (spherical surface source with an inward cosine
distribution): the fluence inside is 1/(pi R^2) per source particle.

  R(E) [cm2] = (absorption reactions in the gas per source particle) x pi R^2

A simulated count of the sensor is then  N = sum_i  phi_i R(E_i)  with the
fine spectrum of Model A (F14). The default geometry is an ASSUMPTION
(2" tube, 30 cm, 2.5 cm of HDPE): change it in settings.py -> DETECTOR.
"""
import math

from .constants import AVOGADRO
from .mcnp_writer import InputMCNP, fnum
from .xsdir import expand_isotopes

K_BOLTZ = 1.380649e-23

# Text of the tally comment cards (FCn). MCNP echoes it in the outp and mctal files; it has no effect on the
# transport or on the analysis. The stored runs were generated with these comments in Portuguese, so a regenerated
# deck differs from the stored input.i only in comments: title line, 'c' lines, '$' notes and FC cards.
FC_TEXT = {
    'absorptions': 'absorptions in the gas per cm3 (N_abs x sigma_a)',
    'gas_flux': 'flux in the gas',
}


def energies(cfg):
    D = cfg['DETECTOR']
    e0, e1 = math.log10(D['emin_mev']), math.log10(D['emax_mev'])
    n = int(round((e1 - e0) * D['energies_per_decade']))
    es = [10 ** (e0 + (e1 - e0) * i / n) for i in range(n + 1)]
    for extra in (2.53e-8, 1.0e-6, 1.0e-4, 1.0e-2, 1.0):
        if D['emin_mev'] <= extra <= D['emax_mev']:
            es.append(extra)
    return sorted(set(float('%.4g' % e) for e in es))


def _gas(D):
    T = 293.15
    n_mol = D['pressure_atm'] * 101325.0 / (K_BOLTZ * T) * 1e-6   # molecules/cm3
    if D['gas'].upper() == 'BF3':
        enr = D['b10_enrichment']
        mB = enr * 10.0129 + (1 - enr) * 11.0093
        M = mB + 3 * 18.9984
        rho = n_mol * M / AVOGADRO
        frac_at = {'5010': 0.25 * enr, '5011': 0.25 * (1 - enr), '9019': 0.75}
        N_abs = n_mol * enr * 1e-24            # B-10 atoms / (barn cm)
        abs_zaid = '5010'
    elif D['gas'].upper() in ('HE3', 'HE-3', '3HE'):
        M = 3.01603
        rho = n_mol * M / AVOGADRO
        frac_at = {'2003': 1.0}
        N_abs = n_mol * 1e-24
        abs_zaid = '2003'
    else:
        raise ValueError('unknown gas: %s' % D['gas'])
    return rho, frac_at, N_abs, abs_zaid


def build(case, cfg, xs):
    D = cfg['DETECTOR']
    warnings = []
    E = float(case['energy_mev'])
    rg = float(D['tube_radius_cm'])
    tw = float(D['al_wall_cm'])
    Lg = float(D['active_length_cm'])
    m = float(D['moderator_cm'])
    cd = float(D.get('cadmium_cm', 0.0) or 0.0)
    rw = rg + tw
    hx = rw + m
    hy = Lg / 2 + tw + m
    ext = cd
    Rs = math.sqrt((hx + ext) ** 2 * 2 + (hy + ext) ** 2) + 5.0

    inp = InputMCNP('DETECTOR %s | %s E=%.4g MeV' % (case['id'], D['gas'], E))
    inp.comment_surfaces('Tube (y axis), Al wall, HDPE moderator, source sphere')
    inp.surface(1, 'cy', [rg])
    inp.surface(2, 'cy', [rw])
    inp.surface(3, 'py', [-Lg / 2])
    inp.surface(4, 'py', [Lg / 2])
    inp.surface(5, 'py', [-Lg / 2 - tw])
    inp.surface(6, 'py', [Lg / 2 + tw])
    inp.surface(7, 'rpp', [-hx, hx, -hy, hy, -hx, hx])
    if cd > 0:
        inp.surface(8, 'rpp', [-hx - cd, hx + cd, -hy - cd, hy + cd, -hx - cd, hx + cd])
    inp.surface(9, 'so', [Rs])

    rho_g, frac_at, N_abs, abs_zaid = _gas(D)
    z_abs = xs.neutron_zaid(abs_zaid) or abs_zaid
    gas = []
    for zb, f in frac_at.items():
        zz = xs.neutron_zaid(zb)
        if not zz:
            el = {'5': 'B', '9': 'F', '2': 'He'}[zb[:-3]]
            alt = expand_isotopes({el: 1.0}, xs, warnings)
            for k, v in alt.items():
                gas.append((k, f * v))
            continue
        gas.append((zz, f))
    inp.material(1, gas, note='gas %s %.2f atm' % (D['gas'], D['pressure_atm']))
    inp.material(2, sorted(expand_isotopes({'Al': 1.0}, xs, warnings).items()), note='aluminium')
    poly = expand_isotopes({'C': 1.0 / 3, 'H': 2.0 / 3}, xs, warnings)
    sab = xs.sab('poly')
    if not sab:
        warnings.append('S(a,b) of polyethylene not found: free gas in the HDPE')
    inp.material(3, sorted(poly.items(), key=lambda t: (int(t[0].split('.')[0]), t[0])),
                 mt=sab, note='high-density polyethylene')
    if cd > 0:
        inp.material(4, sorted(expand_isotopes({'Cd': 1.0}, xs, warnings).items()), note='cadmium')
    inp.material(5, [(z_abs, 1.0)], note='pure absorber (only for the FM card)')

    inp.comment_cells('Detector in vacuum, inside the source sphere')
    inp.cell(10, 1, rho_g, '-1 3 -4', 'IMP:N=1', note='gas')
    inp.cell(11, 2, 2.699, '-2 5 -6 (1:-3:4)', 'IMP:N=1', note='Al wall')
    inp.cell(12, 3, float(D['hdpe_density']), '-7 (2:-5:6)', 'IMP:N=1', note='HDPE')
    if cd > 0:
        inp.cell(13, 4, 8.65, '-8 7', 'IMP:N=1', note='Cd')
        inp.cell(14, 0, 0, '-9 8', 'IMP:N=1', note='vacuum')
    else:
        inp.cell(14, 0, 0, '-9 7', 'IMP:N=1', note='vacuum')
    inp.cell(99, 0, 0, '9', 'IMP:N=0', note='outside')

    vol_gas = math.pi * rg * rg * Lg
    inp.card('mode', ['n'])
    inp.card('nps', [int(case.get('nps', 100000))])
    inp.card('ctme', [int(case.get('ctme_min', 100000))])
    inp.card('rand', ['gen=2', 'seed=%d' % int(case.get('seed', 19073486328125)),
                      'stride=152917'])
    inp.card('prdmp', ['2j', '1', '2'])
    inp.comment_data('Isotropic field: source on sphere 9, inward cosine')
    inp.card('sdef', ['sur=9', 'nrm=-1', 'dir=d1', 'erg=%s' % fnum(E, 6), 'par=n'])
    inp.card('si1', ['0', '1'])
    inp.card('sp1', ['-21', '1'])
    inp.tally(4, 4, 'n', [10], sd=[vol_gas], fm=['%.6e' % N_abs, '5', '-2'],
              fc=FC_TEXT['absorptions'])
    inp.tally(14, 4, 'n', [10], sd=[vol_gas], fc=FC_TEXT['gas_flux'])
    inp.comment_data('Generated by the crns library (detector_model.py)')
    meta = {'id': case['id'], 'model': 'detector', 'energy_mev': E,
            'gas': D['gas'], 'gas_volume_cm3': vol_gas, 'N_abs': N_abs,
            'sphere_radius_cm': Rs, 'field_area_cm2': math.pi * Rs * Rs,
            'geometry': dict(D), 'warnings': warnings,
            'tallies': {'response': {'num': 4}, 'flux': {'num': 14}},
            'control': {'tally': 4, 'description': 'absorptions in the gas'}}
    return inp, meta
