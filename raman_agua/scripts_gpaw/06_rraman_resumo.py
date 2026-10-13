"""
ETAPA 6 — intensidades Raman ressonantes para UMA energia de laser.

Repare na divisao de trabalho:
  name='ir'                  -> de onde vem as FREQUENCIAS (etapa 1, malha fina)
  exname='rraman_erange17'   -> de onde vem as INTENSIDADES (etapa 5)
Isso e proposital: frequencia exige forca precisa, intensidade nao.
"""
from ase import io
from ase.vibrations.placzek import Placzek
from gpaw.lrtddft import LrTDDFT

atoms = io.read('relaxed.traj')
pz = Placzek(atoms, LrTDDFT, name='ir', exname='rraman_erange17')

omega = 0      # energia do foton incidente [eV] (0 = limite estatico)
gamma = 0.2    # largura/amortecimento [eV] — evita divergir na ressonancia
with open('H2O_rraman_summary.txt', 'w') as fd:
    pz.summary(omega, gamma, log=fd)
print(open('H2O_rraman_summary.txt').read())
