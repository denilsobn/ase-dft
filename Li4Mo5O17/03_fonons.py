"""Calcula os fônons em Γ de uma estrutura já relaxada."""
import argparse
from pathlib import Path

import numpy as np
from ase.io import read
from ase.phonons import Phonons
from ase.units import invcm
from gpaw import FermiDirac, GPAW, PW, __version__ as gpaw_version
from gpaw.elph import DisplacementRunner
from gpaw.mpi import world


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('estrutura', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--ecut', type=float, required=True)
    parser.add_argument('--kpts', nargs=3, type=int, required=True)
    parser.add_argument('--supercell', nargs=3, type=int, default=(1, 1, 1))
    parser.add_argument('--delta', type=float, default=0.01)
    parser.add_argument('--piloto', action='store_true', help='Só o equilíbrio e ±x/y/z do átomo 0')
    parser.add_argument('--potenciais', action='store_true', help='Guarda potenciais para o Raman')
    args = parser.parse_args()

    atoms = read(args.estrutura)
    if world.rank == 0:
        args.out.mkdir(parents=True, exist_ok=True)
    world.barrier()
    config = (
        f'{args.ecut=}\n{args.kpts=}\n{args.supercell=}\n{args.delta=}\n'
        f'{args.potenciais=}\n{gpaw_version=}\n{atoms.cell.array.tolist()}\n'
        f'{atoms.numbers.tolist()}\n{atoms.positions.tolist()}\n{atoms.get_masses().tolist()}\n')
    manifest = args.out / 'parametros.txt'
    if manifest.exists() and manifest.read_text() != config:
        raise ValueError('Escolha outra pasta para parâmetros ou geometria diferentes.')
    if world.rank == 0 and not manifest.exists():
        manifest.write_text(config)
    world.barrier()

    cache = args.out / 'deslocamentos'
    calc = GPAW(mode=PW(args.ecut), xc='PBE', kpts=tuple(args.kpts),
                occupations=FermiDirac(0.05), symmetry='off', maxiter=120,
                convergence={'energy': 1e-6, 'density': 1e-6},
                txt=args.out / 'deslocamentos.log')
    options = dict(supercell=tuple(args.supercell), delta=args.delta, name=str(cache))
    ph = Phonons(atoms, calc, center_refcell=True, **options)
    runner = DisplacementRunner(atoms, calc, **options) if args.potenciais else ph
    if args.piloto:
        runner.indices = runner.indices[:1]
    runner.run()
    if args.piloto or world.rank != 0:
        return
    ph.read(symmetrize=10)
    energies, modes = ph.band_structure([[0, 0, 0]], modes=True)
    np.savez(args.out / 'fonons_gamma.npz', energias_eV=energies[0], modos=modes[0],
             numeros=atoms.numbers, posicoes_A=atoms.positions, celula_A=atoms.cell.array)
    np.savetxt(args.out / 'frequencias_gamma.txt', energies[0] / invcm,
               header='Número de onda (cm^-1). Negativo representa frequência imaginária.')


if __name__ == '__main__':
    main()
