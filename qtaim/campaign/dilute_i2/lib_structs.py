"""Shared loaders for the dilute-I2 host work: experimental Rietveld framework
(P1 expansion) and our st framework."""
import numpy as np

D = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2'
ST = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results/landscape_3variants/rd_empty_Yst.in'
FW = ('C1', 'C2', 'C3', 'C4', 'H1', 'C5', 'C6', 'C7', 'C8', 'H2',
      'O1', 'O2', 'O3', 'O4', 'O5', 'O6', 'H10', 'Y1')
DMF = ('C9', 'H3', 'O7', 'N1', 'C10', 'H4', 'H5', 'H6', 'C11', 'H7', 'H8', 'H9')
WAT = ('O8', 'H11', 'H12')


def load_exp():
    s = open(f'{D}/LZY8_experimental_Rietveld.cif').read()
    a, b, c = 17.021, 9.904, 9.048
    be = np.radians(103.22)
    Me = np.array([[a, 0, 0], [0, b, 0], [c * np.cos(be), 0, c * np.sin(be)]])
    lab = s.index('_atom_site_fract_z')
    asym = [(q[0], q[1], np.array([float(q[2]), float(q[3]), float(q[4])]))
            for q in (l.split() for l in s[lab:].splitlines())
            if len(q) >= 8 and q[1] in 'CHNOY']
    ops = [lambda f: f,
           lambda f: np.array([-f[0], f[1] + 0.5, -f[2] + 0.5]),
           lambda f: np.array([-f[0], -f[1], -f[2]]),
           lambda f: np.array([f[0], -f[1] + 0.5, f[2] + 0.5])]
    atoms = [(n, e, op(f), k) for n, e, f in asym for k, op in enumerate(ops)]
    return Me, atoms


def load_st():
    st = open(ST).read()
    Ms = np.array([[float(x) for x in l.split()] for l in
                   st.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0].strip().splitlines()])
    pos = st.split('ATOMIC_POSITIONS crystal\n')[1].split('K_POINTS')[0].strip().splitlines()
    el = np.array([l.split()[0] for l in pos])
    fr = np.array([[float(x) for x in l.split()[1:4]] for l in pos])
    return Ms, el, fr
