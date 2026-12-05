import argparse
from pathlib import Path

import matplotlib
import numpy as np
from ase.io import read
from ase.phonons import Phonons
from ase.units import invcm, kB
from ase.utils.filecache import MultiFileJSONCache
from gpaw import FermiDirac, GPAW
from gpaw.elph import ElectronPhononMatrix, ResonantRamanCalculator, Supercell
from gpaw.lcao.dipoletransition import get_momentum_transitions
from gpaw.mpi import world

matplotlib.use('Agg')
from matplotlib import pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('etapa', choices=('matriz', 'bloch', 'espectro'))
    parser.add_argument('estrutura', type=Path)
    parser.add_argument('deslocamentos', type=Path, help='Cache da etapa 03 com --potenciais')
    parser.add_argument('--kpts', type=int, nargs=3, required=True, help='Malha da célula primitiva')
    parser.add_argument('--super-kpts', type=int, nargs=3, required=True, help='Malha da supercélula')
    parser.add_argument('--nbands', type=int, default=200)
    parser.add_argument('--laser-nm', type=float, default=532.0)
    args = parser.parse_args()
    if args.etapa == 'bloch' and world.size != 1:
        parser.error('Rode a etapa bloch em série.')
    if args.laser_nm <= 0 or min(args.kpts + args.super_kpts) < 1:
        parser.error('Use comprimento de onda e dimensões de malha positivos.')

    atoms = read(args.estrutura)
    fd_name = str(args.deslocamentos.resolve())
    with np.load(args.deslocamentos.parent / 'fonons_gamma.npz') as ph_data:
        if not (np.array_equal(atoms.numbers, ph_data['numeros'])
                and np.allclose(atoms.positions, ph_data['posicoes_A'])
                and np.allclose(atoms.cell.array, ph_data['celula_A'])):
            raise ValueError('Use a mesma geometria que gerou o cache de deslocamentos.')
    info = MultiFileJSONCache(fd_name)['info']
    supercell = tuple(info['supercell'])
    config = f'{fd_name}\n{args.kpts=}\n{args.super_kpts=}\n{args.nbands=}\n'
    manifest = Path('parametros_raman.txt')
    if manifest.exists() and manifest.read_text() != config:
        raise ValueError('Use outra pasta de trabalho para alterar a configuração Raman.')
    if world.rank == 0 and not manifest.exists():
        manifest.write_text(config)
    world.barrier()
    if args.etapa == 'matriz':
        sc = Supercell(atoms, supercell=supercell)
        sc.calculate_supercell_matrix(dict(basis='dzp', xc='PBE',
                                           kpts=tuple(args.super_kpts), txt='matriz.log'),
                                      fd_name=fd_name)
        return

    if args.etapa == 'bloch':
        calc = GPAW(mode='lcao', basis='dzp', xc='PBE', kpts=tuple(args.kpts),
                    nbands=args.nbands, occupations=FermiDirac(0.05),
                    symmetry='off', parallel={'domain': 1, 'band': 1},
                    convergence={'energy': 1e-6, 'density': 1e-6},
                    legacy_gpaw=True, txt='scf_raman.log')
        atoms.calc = calc
        atoms.get_potential_energy()
        calc.write('scf_raman.gpw', mode='all')
        ph = Phonons(atoms, supercell=supercell, name=fd_name, delta=info['delta'],
                     center_refcell=True)
        ph.read(symmetrize=10)
        energies, modes = ph.band_structure([[0, 0, 0]], modes=True)
        if energies[0].min() / invcm < -10:
            raise ValueError('Há modos imaginários. Confira a geometria e a convergência.')
        masses = atoms.get_masses()
        translations = np.einsum('a,lai->li', masses, modes[0])
        acoustic = np.argsort((np.abs(translations)**2).sum(axis=1))[-3:]
        optical = energies[0] > 0
        optical[acoustic] = False
        np.savez('modos_raman.npz', energies=energies[0], optical=optical)
        get_momentum_transitions(calc.wfs)
        coupling = ElectronPhononMatrix(atoms, 'supercell', ph, load_sc_as_needed=True)
        coupling.bloch_matrix(calc, k_qc=[[0, 0, 0]], prefactor=False, accoustic=False)
        return

    calc = GPAW('scf_raman.gpw', legacy_gpaw=True,
                parallel={'domain': 1, 'band': 1}, txt=None)
    with np.load('modos_raman.npz') as modes:
        energies, optical = modes['energies'], modes['optical']
    if not optical.any():
        raise ValueError('Nenhum modo óptico com frequência real positiva.')
    cache = f'Raman_{args.laser_nm}nm'
    raman = ResonantRamanCalculator(calc, energies, raman_name=cache)
    raman.calculate_raman_tensor(raman.nm_to_eV(args.laser_nm))
    if world.rank != 0:
        return
    tensors = MultiFileJSONCache(cache)
    components = ('xx', 'yy', 'zz', 'xy', 'xz', 'yx', 'yz', 'zx', 'zy')
    weights = np.column_stack([np.abs(tensors[key][optical])**2 for key in components])
    e_opt = energies[optical]
    weights *= (1 / (-np.expm1(-e_opt / (kB * 300))) / e_opt)[:, None]
    wnum = e_opt / invcm
    sigma = 5.0
    grid = np.arange(0, wnum.max() + 5 * sigma, 1.0)
    gaussians = np.exp(-0.5 * ((grid[:, None] - wnum) / sigma)**2)
    spectra = gaussians @ weights / (sigma * np.sqrt(2 * np.pi))
    np.savetxt(f'{cache}.txt', np.column_stack((grid, spectra)),
               header='numero_de_onda_cm-1 ' + ' '.join(components))
    fig, ax = plt.subplots(layout='constrained')
    for index, key in enumerate(components):
        ax.plot(grid, spectra[:, index], label=key, lw=1)
    ax.set(xlabel='Deslocamento Raman (cm⁻¹)', ylabel='Intensidade relativa',
           title=f'Li₄Mo₅O₁₇ · Stokes · {args.laser_nm:g} nm')
    ax.legend(ncols=3)
    fig.savefig(f'{cache}.png', dpi=180)


if __name__ == '__main__':
    main()
