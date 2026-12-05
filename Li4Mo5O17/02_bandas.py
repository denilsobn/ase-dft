import argparse
from pathlib import Path

import numpy as np
from ase.dft.kpoints import monkhorst_pack
from ase.spectrum.band_structure import BandStructure
from gpaw import GPAW
from gpaw.mpi import world


ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scf', type=Path, default=ROOT / 'scf.gpw')
    parser.add_argument('--out', type=Path, default=ROOT)
    sampling = parser.add_mutually_exclusive_group()
    sampling.add_argument('--npoints', type=int, default=160)
    sampling.add_argument('--mesh', type=int, nargs=3)
    parser.add_argument('--batch', type=int, default=8, help='Pontos k por lote')
    args = parser.parse_args()
    if args.batch < 1 or args.npoints < 2 or (args.mesh and min(args.mesh) < 1):
        parser.error('Use --batch ≥ 1, --npoints ≥ 2 e dimensões de malha positivas.')

    if world.rank == 0:
        args.out.mkdir(parents=True, exist_ok=True)
    world.barrier()

    calc = GPAW(args.scf, txt=None)
    nelect = int(round(calc.get_number_of_electrons()))
    if calc.get_number_of_spins() != 1 or nelect % 2:
        raise ValueError('A análise supõe um cristal não magnético com contagem par de elétrons.')
    nocc = nelect // 2
    if args.mesh:
        path = None
        mesh = np.asarray(args.mesh)
        kpts = monkhorst_pack(mesh) + (mesh % 2 == 0) / (2 * mesh)
        kpts = (kpts + 0.5) % 1.0 - 0.5
        prefix = 'malha'
    else:
        path = calc.atoms.cell.bandpath(npoints=args.npoints)
        kpts = path.kpts
        prefix = 'bandas'

    eigenvalues = []
    for start in range(0, len(kpts), args.batch):
        k_batch = kpts[start:start + args.batch]
        batch_calc = calc.fixed_density(
            kpts=k_batch, symmetry='off', nbands=nocc + 24,
            convergence={'bands': nocc + 8},
            txt=args.out / f'{prefix}_{start:04d}.txt')
        if not np.allclose(batch_calc.get_ibz_k_points(), k_batch):
            raise RuntimeError('A ordem dos pontos k retornados pelo GPAW mudou.')
        eigenvalues.extend(batch_calc.get_eigenvalues(kpt=k)
                           for k in range(len(k_batch)))
        del batch_calc

    if world.rank != 0:
        return
    energies = np.array(eigenvalues)
    if not np.isfinite(energies).all():
        raise RuntimeError('O GPAW retornou autovalores inválidos.')
    valence = energies[:, nocc - 1]
    conduction = energies[:, nocc]
    iv = valence.argmax()
    ic = conduction.argmin()
    idirect = (conduction - valence).argmin()
    vbm, cbm = valence[iv], conduction[ic]
    gap = cbm - vbm
    np.savez(args.out / f'{prefix}_dados.npz', kpts=kpts, eigenvalues=energies,
             vbm_eV=vbm, cbm_eV=cbm, nocc=nocc, ik_vbm=iv, ik_cbm=ic)
    sampling_label = f'malha {args.mesh} centrada em Γ' if path is None else path.path
    summary = (
        f'Checkpoint: {args.scf}\nAmostragem: {sampling_label} ({len(kpts)} pontos k)\n'
        f'Elétrons de valência: {nelect}\n'
        f'Topo da banda {nocc} (VBM se isolante): {vbm:.6f} eV em {kpts[iv]}\n'
        f'Fundo da banda {nocc + 1} (CBM se isolante): {cbm:.6f} eV em {kpts[ic]}\n'
        f'Separação entre as duas bordas: {gap:.6f} eV\n'
        f'Menor separação direta: {conduction[idirect] - valence[idirect]:.6f} eV '
        f'em {kpts[idirect]}\n'
        'Energias na referência interna do GPAW. Extremos limitados à amostragem acima.\n')
    if gap <= 0:
        summary += 'As bandas se sobrepõem na amostra. Investigue ocupações e convergência.\n'
    (args.out / f'{prefix}_resumo.txt').write_text(summary, encoding='utf-8')
    print(summary)
    if path is not None:
        bs = BandStructure(path, energies[None, :, :] - vbm, reference=0.0)
        bs.plot(filename=args.out / 'bandas.png', show=False, emin=-6, emax=8,
                ylabel='Energia relativa ao topo da banda de valência (eV)')


if __name__ == '__main__':
    main()
