"""SCF PBE/LCAO inicial para o Li4Mo5O17. Execute da raiz do projeto."""
from pathlib import Path

from ase.io import read
from gpaw import FermiDirac, GPAW

ROOT = Path(__file__).resolve().parent
atoms = read(ROOT / 'Li4Mo5O17.cif')
if len(atoms) != 52 or not atoms.pbc.all():
    raise ValueError(f'Estrutura inesperada: {len(atoms)} átomos, pbc={atoms.pbc}')

# Base reduzida nos átomos leves diminui o custo; é um cálculo de triagem e
# não substitui os testes de convergência da base e da malha k.
atoms.calc = GPAW(mode='lcao', basis='dzp', xc='PBE',
                  kpts=(1, 1, 1), occupations=FermiDirac(0.05),
                  convergence={'energy': 1e-4, 'density': 1e-3},
                  maxiter=100, txt=ROOT / 'scf.txt')
energy = atoms.get_potential_energy()
forces = atoms.get_forces()
print(f'E_total = {energy:.9f} eV')
print(f'F_max = {(forces**2).sum(axis=1).max()**0.5:.6f} eV/Ang')
atoms.calc.write(ROOT / 'scf.gpw', mode='all')
