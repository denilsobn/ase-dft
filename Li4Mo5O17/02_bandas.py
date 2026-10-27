"""Bandas PBE sobre caminho de alta simetria; requer scf.gpw convergido."""
from pathlib import Path

import numpy as np
from ase.io import write
from gpaw import GPAW
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
calc = GPAW(ROOT / 'scf.gpw', txt=ROOT / 'bands.txt')
atoms = calc.atoms
path = atoms.cell.bandpath(npoints=160)
bs_calc = calc.fixed_density(kpts=path, symmetry='off', nbands=200,
                             convergence={'bands': 8}, txt=ROOT / 'bands_path.txt')
bs = bs_calc.band_structure()
bs.plot(filename=ROOT / 'bandas.png', show=False, emax=8)

# Extremas eletrônicos no caminho amostrado. Um mapa k volumétrico denso ainda
# é necessário para certificar o gap fundamental de um cristal triclínico.
nelect = int(round(calc.get_number_of_electrons()))
nocc = nelect // 2
e_kn = np.array([bs_calc.get_eigenvalues(kpt=k) for k in range(len(path.kpts))])
vbm = e_kn[:, nocc - 1].max()
cbm = e_kn[:, nocc].min()
ik_v = int(e_kn[:, nocc - 1].argmax())
ik_c = int(e_kn[:, nocc].argmin())
np.savez(ROOT / 'bandas_dados.npz', kpts=path.kpts, eigenvalues=e_kn,
         vbm_eV=vbm, cbm_eV=cbm, nocc=nocc)
with open(ROOT / 'bandas_resumo.txt', 'w') as f:
    f.write(f'Electrons (valence): {nelect}\nOccupied bands (nonmagnetic): {nocc}\n')
    f.write(f'VBM on path: {vbm:.8f} eV at k={path.kpts[ik_v]}\n')
    f.write(f'CBM on path: {cbm:.8f} eV at k={path.kpts[ik_c]}\n')
    f.write(f'Gap on path: {cbm-vbm:.8f} eV\n')
    f.write('Caution: extrema found on the sampled high-symmetry path only.\n')
