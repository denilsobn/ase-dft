
import argparse
from pathlib import Path

import numpy as np
from ase.io import read, write
from ase.optimize import BFGS
from gpaw import FermiDirac, GPAW, PW
from gpaw.mpi import world


ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=ROOT / 'Li4Mo5O17.cif')
    parser.add_argument('--out', type=Path, default=ROOT)
    parser.add_argument('--kpts', type=int, nargs=3, default=(1, 1, 1))
    representation = parser.add_mutually_exclusive_group()
    representation.add_argument('--h', type=float, help='Espaçamento alvo da grade LCAO (Å)')
    representation.add_argument('--ecut', type=float, help='Corte de ondas planas (eV)')
    parser.add_argument('--energy-tol', type=float, default=1e-4)
    parser.add_argument('--density-tol', type=float, default=1e-3)
    parser.add_argument('--relax', action='store_true')
    parser.add_argument('--fmax', type=float, default=0.01, help='Limite de força (eV/Å)')
    parser.add_argument('--steps', type=int, default=100)
    parser.add_argument('--retomar-relaxacao', action='store_true',
                        help='Continua do último quadro de relax.traj na mesma pasta')
    parser.add_argument('--sem-funcoes-de-onda', action='store_true',
                        help='Grava densidade, autovalores e forças sem os coeficientes de onda')
    args = parser.parse_args()

    trajectory = args.out / 'relax.traj'
    if args.retomar_relaxacao and (not args.relax or not trajectory.is_file()):
        parser.error('--retomar-relaxacao requer --relax e um relax.traj existente.')
    atoms = read(trajectory if args.retomar_relaxacao else args.input)
    atoms.set_constraint()
    if len(atoms) != 52 or not atoms.pbc.all():
        raise ValueError(f'Estrutura inesperada: {len(atoms)} átomos, pbc={atoms.pbc}')

    if world.rank == 0:
        args.out.mkdir(parents=True, exist_ok=True)
    world.barrier()
    if ((args.out / 'scf.gpw').exists()
            or (trajectory.exists() and not args.retomar_relaxacao)):
        raise FileExistsError(f'Escolha outra pasta de saída: {args.out}')

    if args.ecut is None:
        mode = {'mode': 'lcao', 'basis': 'dzp'}
        if args.h is not None:
            mode['h'] = args.h
    else:
        mode = {'mode': PW(args.ecut)}
    atoms.calc = GPAW(xc='PBE', kpts=tuple(args.kpts),
                      occupations=FermiDirac(0.05), maxiter=100,
                      convergence={'energy': args.energy_tol, 'density': args.density_tol},
                      txt=args.out / 'scf.txt', **mode)
    if args.relax:
        from ase.constraints import FixSymmetry

        atoms.set_constraint(FixSymmetry(atoms, adjust_cell=False, verbose=False))
        with BFGS(atoms, logfile=args.out / 'relax.log',
                  trajectory=trajectory, append_trajectory=args.retomar_relaxacao) as optimizer:
            if not optimizer.run(fmax=args.fmax, steps=args.steps):
                raise SystemExit('Relaxação incompleta. Confira relax.log e relax.traj.')
        atoms.set_constraint()

    energy = atoms.get_potential_energy()
    forces = atoms.get_forces()
    force_max = np.linalg.norm(forces, axis=1).max()
    if args.relax and force_max > args.fmax:
        raise SystemExit(f'Força sem restrição acima do limite: {force_max:.6f} eV/Å.')
    atoms.calc.write(args.out / 'scf.gpw', mode='' if args.sem_funcoes_de_onda else 'all')
    if args.relax:
        write(args.out / 'relaxada.traj', atoms)
    if world.rank == 0:
        summary = (f'E_total = {energy:.9f} eV por célula\n'
                   f'E_por_formula = {energy / 2:.9f} eV\n'
                   f'F_max = {force_max:.6f} eV/Å\n')
        (args.out / 'scf_resumo.txt').write_text(summary, encoding='utf-8')
        np.savetxt(args.out / 'forcas.txt', forces, header='Fx Fy Fz (eV/Å)')
        print(summary)


if __name__ == '__main__':
    main()
