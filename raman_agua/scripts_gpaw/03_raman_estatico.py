"""
ETAPA 3 — Raman ESTATICO: derivada da polarizabilidade de campo finito.

Valido quando a energia do laser esta MUITO abaixo da primeira excitacao
eletronica (caso usual: laser vermelho/verde, molecula que absorve no UV).
Nao precisa de estado excitado nenhum.
"""
from ase.vibrations.raman import StaticRamanCalculator
from ase.io import read
from gpaw import GPAW, FermiDirac
from gpaw.utilities.adjust_cell import adjust_cell
from gpaw.external import static_polarizability

h = 0.2
xc = 'PBE'
atoms = read('relaxed.traj')
adjust_cell(atoms, 4., h=h)
atoms.calc = GPAW(mode='fd', xc=xc, h=h,
                  occupations=FermiDirac(width=0.1),
                  symmetry={'point_group': False},
                  legacy_gpaw=True)
atoms.get_potential_energy()          # calculo de estado fundamental


class Polarizability:
    """Adaptador: recebe uma geometria, devolve o tensor alpha 3x3.

    `static_polarizability` liga um campo eletrico externo pequeno em cada
    direcao e mede o dipolo induzido -> alpha = d(mu)/d(E). Ou seja: mais
    diferencas finitas, agora no campo eletrico em vez das posicoes.
    """
    def __call__(self, atoms):
        return static_polarizability(atoms)


name = exname = 'static_raman'
ram = StaticRamanCalculator(atoms, Polarizability, name=name)
ram.run()          # para cada deslocamento +-: um alpha completo
ram.summary()
