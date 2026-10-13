"""
ETAPA 1 — relaxar a molecula e obter as vibracoes (com intensidades IR).
Fonte: tutorial GPAW "(Resonant-)Raman spectra of gas-phase water".

Custo: minutos a dezenas de minutos. Gera 'relaxed.traj' e a pasta de
cache 'ir/' com um arquivo por deslocamento (6N+1 = 19 calculos).

Rode com:  gpaw -P 4 python 01_relax_ir.py     (4 processos MPI)
"""
from ase import optimize
from ase.build import molecule
from ase.vibrations.infrared import Infrared
from gpaw import GPAW, FermiDirac
from gpaw.utilities.adjust_cell import adjust_cell

h = 0.20                      # espacamento da malha [A]. FINO de proposito:
                              # forcas precisam ser muito bem convergidas,
                              # senao as frequencias saem erradas.
atoms = molecule('H2O')       # geometria inicial tabelada do ASE
adjust_cell(atoms, 4, h=h)    # caixa de vacuo de 4 A em volta (molecula
                              # isolada; 'fd' = grade real, precisa de caixa)

# ---- 1a) relaxacao da geometria ------------------------------------------
calc = GPAW(mode='fd',        # funcoes de onda em grade real
            xc='PBE',         # funcional de troca-correlacao
            h=h,
            occupations=FermiDirac(width=0.1))  # suaviza ocupacoes ->
                                                # SCF converge melhor
atoms.calc = calc
dyn = optimize.FIRE(atoms)
dyn.run(fmax=0.01)            # criterio APERTADO: 0.01 eV/A por atomo
atoms.write('relaxed.traj')   # tudo o que vem depois parte deste arquivo

# ---- 1b) deslocamentos finitos para as vibracoes --------------------------
# symmetry={'point_group': False}: ao deslocar um atomo a simetria da
# molecula quebra. Se o GPAW tentasse usar a simetria do ponto de equilibrio
# ele "consertaria" o deslocamento e as forcas sairiam erradas.
atoms.calc = calc.new(symmetry={'point_group': False})
ir = Infrared(atoms, name='ir')
ir.run()                      # <- aqui rodam os 6N deslocamentos +-0.01 A
