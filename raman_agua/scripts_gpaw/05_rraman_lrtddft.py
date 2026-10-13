"""
ETAPA 5 — Raman RESSONANTE: excitacoes (LrTDDFT) em CADA deslocamento.

Esta e a parte caro-caro do tutorial. Para cada um dos 6N deslocamentos o
codigo resolve o problema de resposta linear (Casida) e guarda TODAS as
excitacoes ate `energy_range`. Depois o Placzek monta alpha(omega) a
partir dessas excitacoes — por isso o espectro passa a depender da cor do
laser.
"""
from ase.vibrations.resonant_raman import ResonantRamanCalculator
from ase.io import read
from gpaw import GPAW, FermiDirac
from gpaw.utilities.adjust_cell import adjust_cell
from gpaw.lrtddft import LrTDDFT

h = 0.25          # malha MAIS GROSSA que na etapa 1: aqui o gargalo e o
                  # numero de calculos, e energias de excitacao toleram
                  # malha pior do que forcas.
xc = 'PBE'
atoms = read('relaxed.traj')
adjust_cell(atoms, 4., h=h)
atoms.calc = GPAW(mode='fd', xc=xc, h=h,
                  nbands=50,                 # precisa de orbitais VAZIOS:
                                             # excitacao = ocupado -> vazio
                  occupations=FermiDirac(width=0.1),
                  eigensolver='cg',          # robusto para bandas vazias
                  symmetry={'point_group': False},
                  convergence={'eigenstates': 1.e-5,
                               'bands': -10})  # converge todas menos as 10
                                               # ultimas (lixo numerico)
atoms.get_potential_energy()

erange = 17                      # eV: teto de energia das excitacoes
ext = f'_erange{erange}'
gsname = exname = 'rraman' + ext
rr = ResonantRamanCalculator(
    atoms, LrTDDFT, name=gsname, exname=exname,
    exkwargs={'restrict': {'energy_range': erange,  # corta o espaco de
                                                    # pares ocupado-vazio
                           'eps': 0.4}},)          # descarta pares de peso
                                                   # menor que 0.4
rr.run()
