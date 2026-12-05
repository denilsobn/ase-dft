import argparse
from pathlib import Path

import matplotlib
import numpy as np
from ase.io import read
from ase.io.jsonio import read_json, write_json
from ase.units import invcm
from gpaw import FermiDirac, GPAW, PW, __version__ as gpaw_version
from gpaw.berryphase import polarization_phase
from gpaw.borncharges import born_charges, displace_atom, get_cartesian_displacements
from gpaw.mpi import rank0_call, world

matplotlib.use('Agg')
from matplotlib import pyplot as plt


def phase_from_checkpoint(checkpoint, destination):
    phase = polarization_phase(gpw_wfs=Path(checkpoint))['phase_c']
    temporary = destination.with_suffix('.tmp')
    with temporary.open('w') as stream:
        write_json(stream, phase)
    temporary.replace(destination)
    return phase


def calculate_born_charges(atoms, calc):
    displacements = get_cartesian_displacements(atoms, delta=0.01)
    phases = {}
    save_phase = rank0_call(phase_from_checkpoint, world)
    for label, (atom, direction, sign, delta) in displacements.items():
        destination = Path(f'{label}_phase.json')
        if destination.is_file():
            with destination.open() as stream:
                phases[label] = read_json(stream)
            continue

        displaced = displace_atom(atoms, atom, direction, sign, delta)
        displaced.calc = calc
        displaced.get_potential_energy()
        checkpoint = './born_temporario.gpw'
        calc.write(checkpoint, mode='all')
        phases[label] = save_phase(checkpoint, destination)
        if world.rank == 0:
            Path(checkpoint).unlink()
        world.barrier()

    result = born_charges(atoms, displacements, phases, comm=world)
    if world.rank == 0:
        with Path('born_charges.json').open('w') as stream:
            write_json(stream, result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('estrutura', type=Path)
    parser.add_argument('fonons', type=Path)
    parser.add_argument('--ecut', type=float, required=True)
    parser.add_argument('--kpts', type=int, nargs=3, required=True)
    parser.add_argument('--sigma', type=float, default=8.0, help='Largura gaussiana σ (cm⁻¹)')
    args = parser.parse_args()
    if min(args.kpts) < 2 or args.sigma <= 0:
        parser.error('Use pelo menos dois pontos k por direção e sigma positivo.')

    atoms = read(args.estrutura)
    with np.load(args.fonons) as ph:
        if not (np.array_equal(atoms.numbers, ph['numeros'])
                and np.allclose(atoms.positions, ph['posicoes_A'])
                and np.allclose(atoms.cell.array, ph['celula_A'])):
            raise ValueError('Use a mesma geometria que gerou os fônons.')
        energies, modes = ph['energias_eV'], ph['modos']
    wave_numbers = energies / invcm
    if wave_numbers.min() < -10:
        raise ValueError('Há modos imaginários. Confira relaxação e convergência dos fônons.')

    config = (f'{args.ecut=}\n{args.kpts=}\n{gpaw_version=}\n{atoms.cell.array.tolist()}\n'
              f'{atoms.numbers.tolist()}\n{atoms.positions.tolist()}\n')
    manifest = Path('parametros_born.txt')
    if manifest.exists() and manifest.read_text() != config:
        raise ValueError('Use outra pasta de trabalho para alterar a configuração de Born.')
    if world.rank == 0 and not manifest.exists():
        manifest.write_text(config)
    world.barrier()
    calc = GPAW(mode=PW(args.ecut), xc='PBE', kpts=tuple(args.kpts),
                symmetry='off', occupations=FermiDirac(0.01), maxiter=120,
                convergence={'energy': 1e-6, 'density': 1e-6},
                legacy_gpaw=True, txt='born.log')
    born = calculate_born_charges(atoms, calc)
    if world.rank != 0:
        return
    mode_charges = np.einsum('aij,laj->li', born['Z_avv'], modes)
    strengths = (np.abs(mode_charges)**2).sum(axis=1) / 3
    masses = atoms.get_masses()
    translations = np.abs(np.einsum('a,lai->li', masses, modes))**2 / masses.sum()
    acoustic = np.argsort(translations.sum(axis=1))[-3:]
    optical = wave_numbers > 0
    optical[acoustic] = False
    if not optical.any():
        raise ValueError('Nenhum modo óptico com frequência real positiva.')
    np.savetxt('ir_modos.txt', np.column_stack((wave_numbers, strengths, optical)),
               header='numero_de_onda_cm-1  forca_media_e2/amu  incluido_no_espectro')
    grid = np.arange(0, wave_numbers[optical].max() + 5 * args.sigma, 1.0)
    offsets = (grid[:, None] - wave_numbers[optical]) / args.sigma
    spectrum = np.exp(-0.5 * offsets**2) @ strengths[optical]
    spectrum /= args.sigma * np.sqrt(2 * np.pi)
    np.savetxt('ir_espectro.txt', np.column_stack((grid, spectrum)),
               header='numero_de_onda_cm-1  intensidade_relativa')
    fig, ax = plt.subplots(layout='constrained')
    ax.plot(grid, spectrum)
    ax.set(xlabel='Número de onda (cm⁻¹)', ylabel='Intensidade relativa',
           title='Li₄Mo₅O₁₇ · IR transversal em Γ')
    fig.savefig('ir.png', dpi=180)


if __name__ == '__main__':
    main()
