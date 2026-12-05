"""Verifica os cálculos existentes e encadeia as próximas etapas na VM."""
import argparse
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
from dataclasses import dataclass

import gpaw
import numpy as np
from ase.dft.kpoints import monkhorst_pack
from ase.io import read
from ase.io.trajectory import read_atoms
from ase.io.ulm import open as open_gpw
from ase.units import invcm
from gpaw.setup_data import search_for_file

ROOT = Path(__file__).resolve().parent
CIF = ROOT / 'Li4Mo5O17.cif'


@dataclass
class Result:
    energy: float
    forces: np.ndarray
    gap: float


def require(condition, message):
    if not condition:
        raise ValueError(message)


def same_geometry(actual, expected):
    return (np.array_equal(actual.numbers, expected.numbers)
            and np.array_equal(actual.pbc, expected.pbc)
            and np.allclose(actual.cell, expected.cell, rtol=0, atol=1e-7)
            and np.allclose(actual.positions, expected.positions, rtol=0, atol=1e-7))


class Workflow:
    def __init__(self, args):
        self.args = args
        self.convergence = ROOT / 'convergencia'
        self.convergence.mkdir(exist_ok=True)
        self.report = self.convergence / 'verificacao.txt'
        self.reference = read(CIF)
        self.paw_ids = {
            hashlib.md5(search_for_file(f'{symbol}.PBE')[1]).hexdigest()
            for symbol in set(self.reference.get_chemical_symbols())
        }
        self.environment = os.environ.copy()
        self.environment.pop('DISPLAY', None)
        self.environment.pop('GPAW_MPI_BACKEND', None)
        self.environment.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                                MPLBACKEND='Agg', PYTHONUNBUFFERED='1')
        self.mpi = ['mpiexec', '-n', str(args.ranks), 'gpaw', 'python', '--']

    def verify_mpi(self):
        if self.args.ranks > 1:
            code = ('from gpaw.mpi import world; '
                    f'assert world.size == {self.args.ranks}, world.size')
            subprocess.run([*self.mpi[:-1], '-c', code], cwd=ROOT,
                           env=self.environment, check=True)

    def log(self, message):
        print(message, flush=True)
        with self.report.open('a', encoding='utf-8') as stream:
            print(message, file=stream)

    def run(self, script, *args, cwd=ROOT, ranks=None):
        launcher = self.mpi.copy()
        if ranks == 1 or self.args.ranks == 1:
            launcher = [sys.executable]
        elif ranks is not None:
            launcher[2] = str(ranks)
        command = [*launcher, str(ROOT / script), *map(str, args)]
        self.log(f'$ {shlex.join(command)}')
        subprocess.run(command, cwd=cwd, env=self.environment, check=True)

    def inspect_scf(self, directory, cutoff, grid, reference=None):
        log = (directory / 'scf.txt').read_text(encoding='utf-8')
        require('Converged in ' in log, f'SCF sem registro de convergência em {directory}.')
        logged_ids = set(re.findall(r'^\s*id:\s+([a-f0-9]{32})\s*$', log, flags=re.M))
        require(logged_ids == self.paw_ids,
                f'Setups PAW diferentes dos que estão ativos na VM: {directory}.')
        with open_gpw(directory / 'scf.gpw') as data:
            params = data.parameters.asdict()
            mode = params.get('mode', {})
            require(data.gpaw_version == gpaw.__version__, f'Versão GPAW diferente: {directory}.')
            stored_cutoff = mode.get('ecut', math.nan)
            # O GPAW converte o corte de eV para hartree e de volta ao gravar.
            require(mode.get('name') == 'pw'
                    and math.isclose(stored_cutoff, cutoff, rel_tol=0, abs_tol=1e-8),
                    f'Corte ou modo incompatível em {directory}: '
                    f'esperado PW a {cutoff} eV, encontrado {mode!r}.')
            require(params.get('xc') == {'name': 'PBE'},
                    f'Funcional incompatível em {directory}: {params.get("xc")!r}.')
            occupations = params.get('occupations', {})
            require(occupations.get('name') == 'fermi-dirac'
                    and math.isclose(occupations.get('width', math.nan), 0.05,
                                     rel_tol=0, abs_tol=1e-12),
                    f'Ocupações incompatíveis em {directory}: {occupations!r}.')
            convergence = params.get('convergence', {})
            require(convergence.keys() == {'energy', 'density'}
                    and all(math.isclose(value, 1e-6, rel_tol=0, abs_tol=1e-15)
                            for value in convergence.values()),
                    f'Tolerâncias SCF incompatíveis em {directory}: {convergence!r}.')
            atoms = read_atoms(data.atoms)
            if reference is not None:
                require(same_geometry(atoms, reference), f'Geometria diferente: {directory}.')
            points = data.wave_functions.kpts.bzkpts
            require(points.shape == (grid**3, 3)
                    and np.allclose(np.unique(points.round(9), axis=0),
                                    np.unique(monkhorst_pack((grid,) * 3).round(9), axis=0)),
                    f'Malha de pontos k inesperada: {directory}.')
            energy = data.results.energy
            forces = data.results.forces
            eigenvalues = data.wave_functions.eigenvalues
        require(forces.shape == (52, 3) and np.isfinite(forces).all() and np.isfinite(energy),
                f'Energia ou forças inválidas: {directory}.')
        require(eigenvalues.shape[0] == 1 and eigenvalues.shape[-1] > 176
                and np.isfinite(eigenvalues).all(), f'Autovalores inválidos: {directory}.')
        saved_forces = np.loadtxt(directory / 'forcas.txt')
        summary = (directory / 'scf_resumo.txt').read_text(encoding='utf-8')
        require(saved_forces.shape == forces.shape and np.allclose(saved_forces, forces),
                f'Forças do resumo não correspondem ao checkpoint: {directory}.')
        require(f'E_total = {energy:.9f} eV' in summary
                and f'F_max = {np.linalg.norm(forces, axis=1).max():.6f} eV/' in summary,
                f'Resumo não corresponde ao checkpoint: {directory}.')
        # Dois elétrons por banda, com os setups padrão Li(1), Mo(14), O(6).
        gap = eigenvalues[0, :, 176].min() - eigenvalues[0, :, 175].max()
        return Result(energy / 2, forces, float(gap))

    def scf(self, cutoff, grid):
        tag = f'pw_{cutoff}' if grid == 2 else f'pw_{cutoff}_k{grid}{grid}{grid}'
        directory = self.convergence / tag
        if not (directory / 'scf.gpw').exists():
            self.run('01_scf.py', '--ecut', cutoff, '--kpts', grid, grid, grid,
                     '--energy-tol', '1e-6', '--density-tol', '1e-6', '--out', directory,
                     '--sem-funcoes-de-onda')
        result = self.inspect_scf(directory, cutoff, grid, self.reference)
        self.log(f'{tag}: {result.energy:.9f} eV/fórmula; '
                 f'Fmax = {np.linalg.norm(result.forces, axis=1).max():.6f} eV/Å; '
                 f'gap na malha SCF = {result.gap:.5f} eV.')
        return result

    def compare(self, first, second, label):
        de = abs(second.energy - first.energy)
        df = np.linalg.norm(second.forces - first.forces, axis=1).max()
        dg = abs(second.gap - first.gap)
        passed = de <= 0.001 and df <= 0.01 and dg <= 0.05
        self.log(f'{label}: ΔE = {de:.6f} eV/fórmula; ΔF = {df:.6f} eV/Å; '
                 f'Δgap = {dg:.5f} eV; {"aprovado" if passed else "refinar"}.')
        return passed

    def converge_cutoff(self, grid, start):
        previous = self.scf(start, grid)
        for cutoff in range(start + 100, self.args.corte_max + 1, 100):
            current = self.scf(cutoff, grid)
            if self.compare(previous, current, f'{cutoff - 100} → {cutoff} eV na malha {grid}³'):
                return cutoff, current
            previous = current
        raise ValueError(f'O corte não atingiu os critérios até {self.args.corte_max} eV.')

    def converge(self):
        self.log('Critérios de triagem: ΔE ≤ 0,001 eV/fórmula, ΔF ≤ 0,01 eV/Å, Δgap ≤ 0,05 eV.')
        first = self.scf(400, 2)
        self.compare(first, self.scf(500, 2), '400 → 500 eV na malha 2³')
        cutoff, previous = self.converge_cutoff(2, 500)
        for grid in range(3, self.args.malha_max + 1):
            current = self.scf(cutoff, grid)
            if self.compare(previous, current, f'Malhas {grid - 1}³ → {grid}³ a {cutoff} eV'):
                # Reconfirma o efeito do corte na malha escolhida.
                lower = self.scf(cutoff - 100, grid)
                if self.compare(lower, current, f'Corte na malha {grid}³'):
                    break
                cutoff, current = self.converge_cutoff(grid, cutoff)
                previous = self.scf(cutoff, grid - 1)
                if self.compare(previous, current, f'Malhas {grid - 1}³ → {grid}³ a {cutoff} eV'):
                    break
            previous = current
        else:
            raise ValueError(f'A malha não atingiu os critérios até {self.args.malha_max}³.')
        choice = {'ecut': cutoff, 'k': grid}
        (self.convergence / 'escolhidos.json').write_text(json.dumps(choice, indent=2) + '\n')
        self.log(f'Configuração de triagem escolhida: {cutoff} eV, malha {grid}³.')
        return cutoff, grid

    def relax_and_check(self, cutoff, grid):
        run = ROOT / 'producao' / f'pw_{cutoff}_k{grid}'
        relax = run / 'relax'
        source = relax / 'relaxada.traj'
        checkpoint = relax / 'scf.gpw'
        if not source.exists():
            resume = ('--retomar-relaxacao',) if (relax / 'relax.traj').exists() else ()
            self.run('01_scf.py', '--ecut', cutoff, '--kpts', grid, grid, grid,
                     '--energy-tol', '1e-6', '--density-tol', '1e-6', '--out', relax,
                     '--relax', '--fmax', '0.01', '--sem-funcoes-de-onda', *resume)
        result = self.inspect_scf(relax, cutoff, grid, read(source))
        require(np.linalg.norm(result.forces, axis=1).max() <= 0.01,
                f'A geometria não atende ao limite de 0,01 eV/Å: {source}.')
        return run, source, checkpoint, self.scf_on_relaxed_geometry(
            run, source, result, cutoff, grid)

    def electronic(self, cutoff, grid):
        while True:
            run, source, checkpoint, (cutoff_ok, grid_ok) = self.relax_and_check(cutoff, grid)
            if cutoff_ok and grid_ok:
                break
            if not cutoff_ok:
                cutoff += 100
            if not grid_ok:
                grid += 1
            require(cutoff <= self.args.corte_max and grid <= self.args.malha_max,
                    'A geometria relaxada precisa de corte ou malha acima do limite configurado.')
            self.log(f'Repetindo a relaxação com {cutoff} eV, malha {grid}³.')
        self.log(f'Geometria relaxada: {source}')
        path = run / 'bandas'
        if not (path / 'bandas.png').exists():
            self.run('02_bandas.py', '--scf', checkpoint, '--npoints', 120,
                     '--batch', 4, '--out', path)
        previous_gap = None
        for mesh in range(4, self.args.malha_bandas_max + 1, 2):
            folder = run / f'malha_{mesh}'
            summary = folder / 'malha_resumo.txt'
            if not summary.exists():
                self.run('02_bandas.py', '--scf', checkpoint, '--mesh', mesh, mesh, mesh,
                         '--batch', 4, '--out', folder)
            with np.load(folder / 'malha_dados.npz') as data:
                gap = float(data['cbm_eV'] - data['vbm_eV'])
                eigenvalues = data['eigenvalues']
                nocc = int(data['nocc'])
                direct = (eigenvalues[:, nocc] - eigenvalues[:, nocc - 1]).min()
            require(np.isfinite(gap) and np.isfinite(direct), f'Bordas inválidas: {folder}.')
            self.log(summary.read_text(encoding='utf-8').rstrip())
            if previous_gap is not None and max(abs(gap - previous_gap[0]),
                                                abs(direct - previous_gap[1])) <= 0.05:
                require(gap > 0, 'A amostra não tem gap positivo. Revise antes de calcular IR.')
                self.log(f'Bordas da malha {mesh}³ passaram na comparação de gap a 0,05 eV.')
                if direct - gap > 0.05:
                    self.log('O gap é indireto na amostragem e a diferença supera 0,05 eV.')
                elif direct - gap <= 1e-6:
                    self.log('Gap direto na malha amostrada, dentro da precisão dos autovalores.')
                else:
                    self.log('Gap direto e indireto próximos. Classificação incerta na resolução usada.')
                return cutoff, grid, run, source
            previous_gap = gap, direct
        raise ValueError('As bordas em densidade fixa ainda variam acima de 0,05 eV.')

    def scf_on_relaxed_geometry(self, run, source, result, cutoff, grid):
        checks = []
        for other_cutoff, other_grid, tag in ((cutoff - 100, grid, 'corte'),
                                             (cutoff, grid - 1, 'malha')):
            out = run / f'relax_verificacao_{tag}'
            if not (out / 'scf.gpw').exists():
                self.run('01_scf.py', '--ecut', other_cutoff, '--kpts', *([other_grid] * 3),
                         '--input', source, '--energy-tol', '1e-6', '--density-tol', '1e-6',
                         '--out', out, '--sem-funcoes-de-onda')
            refined = self.inspect_scf(out, other_cutoff, other_grid, read(source))
            checks.append(self.compare(refined, result, f'Geometria relaxada: {tag}'))
        return checks

    def spectra(self, cutoff, grid, run, structure):
        phonons = run / 'fonons'
        common = ('--ecut', cutoff, '--kpts', grid, grid, grid)
        modes = phonons / 'fonons_gamma.npz'
        if not modes.exists():
            displacement_cache = phonons / 'deslocamentos'
            pilot = phonons / 'piloto_concluido.txt'
            self.require_nonempty(displacement_cache.glob('cache.*.json'))
            if not pilot.exists():
                self.run('03_fonons.py', structure, '--out', phonons, *common,
                         '--potenciais', '--piloto')
                files = [displacement_cache / f'cache.{label}.json'
                         for label in ('eq', '0x-', '0x+', '0y-', '0y+', '0z-', '0z+')]
                self.require_nonempty(files)
                size = sum(path.stat().st_size for path in files)
                self.log(f'Piloto dos fônons concluído. Projeção de cache: {size / 7 * 313 / 1e9:.2f} GB.')
                require(shutil.disk_usage(phonons).free > size / 7 * 306 * 1.25 + 5e9,
                        'Espaço livre insuficiente para o cache estimado e as etapas seguintes.')
                pilot.write_text('Sete configurações concluídas.\n')
            self.run('03_fonons.py', structure, '--out', phonons, *common, '--potenciais')
        with np.load(modes) as data:
            energies = data['energias_eV'] / invcm
            vectors = data['modos']
        masses = read(structure).get_masses()
        translations = np.einsum('a,lai->li', masses, vectors)
        acoustic = np.argsort((abs(translations)**2).sum(axis=1))[-3:]
        optical = np.delete(energies, acoustic)
        require(np.isfinite(energies).all() and max(abs(energies[acoustic])) < 10
                and min(optical) > 0,
                'Fônons com instabilidade ou translações fora da faixa. Confira frequencias_gamma.txt.')
        ir = run / 'ir'
        ir.mkdir(exist_ok=True)
        if not (ir / 'ir.png').exists():
            self.run('04_ir.py', structure, modes, *common, cwd=ir)
        raman = run / 'raman'
        raman.mkdir(exist_ok=True)
        matrix = raman / 'supercell'
        matrix_files = [matrix / f'cache.{index}.json' for index in range(156)]
        settings = (structure, phonons / 'deslocamentos', '--kpts', 2, 2, 2,
                    '--super-kpts', grid, grid, grid, '--nbands', 200)
        self.require_nonempty(path for path in matrix_files if path.exists())
        if not all(path.is_file() for path in matrix_files):
            # A projeção distribui somente pontos k e exige um divisor da malha reduzida.
            self.run('05_raman.py', 'matriz', *settings, cwd=raman, ranks=1)
        if not all((raman / name).is_file() for name in
                   ('gsqklnn.npy', 'mom_skvnm.npy', 'modos_raman.npz', 'scf_raman.gpw')):
            self.run('05_raman.py', 'bloch', *settings, cwd=raman, ranks=1)
        if not (raman / f'Raman_{self.args.laser_nm}nm.png').exists():
            self.run('05_raman.py', 'espectro', *settings, '--laser-nm', self.args.laser_nm,
                     cwd=raman, ranks=1)
        self.log(f'Espectros preliminares disponíveis em {run}. Use outra supercélula e malha para validar Raman.')

    @staticmethod
    def require_nonempty(paths):
        for path in paths:
            require(path.is_file() and path.stat().st_size > 0,
                    f'Cache ausente ou vazio: {path}.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('etapa', choices=('convergencia', 'eletronica', 'espectros'))
    parser.add_argument('--ranks', type=int, default=4)
    parser.add_argument('--corte-max', type=int, default=1100)
    parser.add_argument('--malha-max', type=int, default=5)
    parser.add_argument('--malha-bandas-max', type=int, default=8)
    parser.add_argument('--laser-nm', type=float, default=532.0)
    args = parser.parse_args()
    if (args.ranks < 1 or args.corte_max < 600 or args.corte_max % 100
            or args.malha_max < 3 or args.malha_bandas_max < 6 or args.laser_nm <= 0):
        parser.error('Use limites positivos e corte máximo em múltiplos de 100 eV.')
    try:
        flow = Workflow(args)
        with (flow.convergence / '.fluxo.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            flow.verify_mpi()
            cutoff, grid = flow.converge()
            if args.etapa != 'convergencia':
                cutoff, grid, run, structure = flow.electronic(cutoff, grid)
                if args.etapa == 'espectros':
                    flow.spectra(cutoff, grid, run, structure)
    except (OSError, ValueError, AttributeError, subprocess.CalledProcessError) as err:
        if 'flow' in locals():
            flow.log(f'Fluxo interrompido: {err}')
        raise SystemExit(str(err)) from err


if __name__ == '__main__':
    main()
