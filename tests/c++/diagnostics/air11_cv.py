"""Check installed air_11 RRHO wrappers at fixed partial densities.

From checkout root, set MPP_DATA_DIRECTORY and LD_LIBRARY_PATH to the
checkout data and install/lib. Run with python3 -IB. Optionally pipe a
line containing T [K] then 11 densities [kg/m^3] in air_11 species order
and append --stdin. Optional trailing fields are static and total energy
densities [J/m^3] for the chemistry energy-column replay. A mismatch is
measured, not accepted as a tolerance.
"""
import ctypes as c
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
LIB = c.CDLL(str(ROOT / 'install/lib/libmutation++_fortran.so'))
NAMES = 'e- N+ O+ NO+ N2+ O2+ N O NO N2 O2'.split()
Vector = c.c_double * len(NAMES)
R = 6.0221415e23 * 1.3806503e-23
DB = ET.parse(ROOT / 'data/thermo/species.xml')


def direct(name, mw, t):
    """Partition sums without interpolation. All air_11 molecules are linear."""
    cv = 1.5
    energy = cv*t  # Constant formation and reference terms cancel in differences.
    if name != 'e-':
        node = DB.find(f".//species[@name='{name}']/thermodynamics[@type='RRHO']")
        if node.find('rotational_temperature') is not None:
            cv += 1.
            energy += t
        for theta in node.findtext('vibrational_temperatures', '').split():
            x = float(theta) / t
            energy += float(theta) / math.expm1(x)
            cv += (0.5*x / math.sinh(0.5*x))**2
        levels = [(float(k.get('energy'))*1.4387, int(k.get('degeneracy')))
                  for k in node.findall('electronic_levels/level')]
        if levels:
            weights = [g*math.exp(-theta/t) for theta, g in levels]
            mean = sum(w*l[0] for w,l in zip(weights, levels)) / sum(weights)
            energy += mean
            cv += sum(w*((l[0]-mean)/t)**2 for w,l in zip(weights, levels)) / sum(weights)
    return R*cv/mw, R*energy/mw


def state(rho, value, mode):
    code = LIB.mpp_set_state_status_(rho, c.byref(c.c_double(value)), c.byref(c.c_int(mode)))
    if code != 0:
        raise RuntimeError(f'State status {code} for mode {mode} at {value}')
    return LIB.mpp_mixture_t_()


def chemistry(t, rho, base, total_energy, inv_cv, inv_slope):
    def rates(value, mode):
        temp = state(rho, value, mode)
        w = Vector()
        LIB.mpp_net_production_rates_(w)
        return temp, w

    dt = t * 1e-5
    _, wm = rates(t-dt, 1)
    _, wp = rates(t+dt, 1)
    wt = [(p-m)/(2*dt) for p,m in zip(wp, wm)]
    print('dE [J/m^3]   dT/dE   energy-column relative L2 errors: cv, energy slope')
    for rel in (1e-4, 1e-5, 1e-6):
        h = rel * abs(total_energy)
        tm, wm = rates(base-h, 0)
        tp, wp = rates(base+h, 0)
        we = [(p-m)/(2*h) for p,m in zip(wp, wm)]
        norm = math.hypot(*we)
        if not math.isfinite(norm) or norm == 0:
            raise ValueError('Undefined relative error for chemistry column')
        errors = [math.hypot(*(a*f-b for a,b in zip(wt, we)))/norm
                  for f in (inv_cv, inv_slope)]
        print(f'{h:.12g} {(tp-tm)/(2*h):.12g} {errors[0]:.8g} {errors[1]:.8g}')


def probe(t, rho, replay=None):
    def energy(temp):
        state(rho, temp, 1)
        e = Vector()
        LIB.mpp_species_e_mass_(e)
        return e

    def total(values):
        return math.fsum(a*b for a,b in zip(rho, values))

    e0 = total(energy(t))
    cv, mw = Vector(), Vector()
    LIB.mpp_species_cv_mass_(cv)
    LIB.mpp_species_mw_(mw)
    reference = [direct(n, m, t)[0] for n,m in zip(NAMES, mw)]
    step = 1e-5*t
    ref_slope = [(direct(n,m,t+step)[1]-direct(n,m,t-step)[1])/(2*step)
                 for n,m in zip(NAMES, mw)]
    print('Max species relative direct-sum slope error: %.5g' %
          max(abs(s/v-1) for s,v in zip(ref_slope, reference)))
    print(f'T={t:.12g} K, rhoE={e0:.15g} J/m^3, volumetric cv={total(cv):.12g} J/(m^3 K)')
    print('dT/d(rhoE) in K m^3/J: cv=%.12g direct=%.12g' % (1/total(cv), 1/total(reference)))
    print('dT [K]   dE [J/m^3]    1/sum(rho*de/dT)    conservative slope')
    for rel in (1e-3, 1e-4, 1e-5, 1e-6):
        h = rel*t
        ep, em = energy(t+h), energy(t-h)
        slope = [(p-m)/(2*h) for p,m in zip(ep, em)]
        if rel == 1e-5:
            inv_slope = 1/total(slope)
        de = h*total(cv)
        tp = state(rho, e0+de, 0)
        tm = state(rho, e0-de, 0)
        print(f'{h:9.5g} {de:13.6g} {1/total(slope):20.12g} {(tp-tm)/(2*de):20.12g}')
    print('species  cv [J/kg/K]  direct cv     de/dT        (de/dT-cv)/cv [%]   rho*(de/dT-cv)')
    for n,v,d,s,r in zip(NAMES, cv, reference, slope, rho):
        if not all(map(math.isfinite, (v,d,s))) or min(v,d,s) <= 0:
            raise ValueError(n)
        print(f'{n:5} {v:13.7g} {d:13.7g} {s:13.7g} {100*(s/v-1):15.8g} {r*(s-v):15.8g}')
    if replay:
        if not math.isclose(e0, replay[0], rel_tol=1e-9, abs_tol=1e-7):
            raise ValueError('Static energy disagrees with supplied temperature')
        chemistry(t, rho, *replay, 1/total(cv), inv_slope)


if __name__ == '__main__':
    for name in ('initialize', 'destroy', 'species_cv_mass', 'species_e_mass',
                 'species_mw', 'net_production_rates'):
        getattr(LIB, 'mpp_' + name + '_').restype = None
    LIB.mpp_mixture_t_.restype = c.c_double
    LIB.mpp_initialize_(b'air_11', b'ChemNonEq1T', c.c_long(6), c.c_long(11))
    try:
        if LIB.mpp_nspecies_() != len(NAMES):
            raise RuntimeError('Expected air_11')
        for i,n in enumerate(NAMES, 1):
            if LIB.mpp_species_index_(n.encode(), c.c_long(len(n))) != i:
                raise RuntimeError('Unexpected species order')
        if sys.argv[1:] == ['--stdin']:
            t, *values = map(float, input().split())
            if len(values) not in (11, 13):
                raise ValueError('Expected 11 densities and optionally two energies')
            probe(t, Vector(*values[:11]), values[11:])
        else:
            # Synthetic dissociated neutral gas, 0.001 kg/m^3 total.
            for t in (5000., 6500., 8000., 10000., 12000., 15000.):
                probe(t, Vector(0,0,0,0,0,0,0.00055,0.00025,0.00001,0.00018,0.00001))
    finally:
        LIB.mpp_destroy_()
