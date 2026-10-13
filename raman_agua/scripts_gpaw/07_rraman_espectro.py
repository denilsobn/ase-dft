"""
ETAPA 7 — o grafico final: o mesmo espectro em duas cores de laser.

2.41 eV = 514 nm (laser verde de argonio, tipico de Raman experimental)
8.0 eV  = 155 nm (UV de vacuo, perto das excitacoes da agua -> ressonancia)
"""
import matplotlib.pyplot as plt
from ase import io
from ase.vibrations.placzek import Placzek
from gpaw.lrtddft import LrTDDFT

atoms = io.read('relaxed.traj')
pz = Placzek(atoms, LrTDDFT, name='ir', exname='rraman_erange17')

gamma = 0.2
for i, omega in enumerate([2.41, 8]):
    plt.subplot(211 + i)
    # get_spectrum ja faz a soma de Lorentzianas sobre os modos
    x, y = pz.get_spectrum(omega, gamma, start=1000, end=4000,
                           type='Lorentzian')
    plt.text(0.1, 0.8, f'{omega} eV', transform=plt.gca().transAxes)
    plt.plot(x, y)
    plt.ylabel('cross section')
plt.xlabel('frequency [cm$^{-1}$]')
plt.savefig('H2O_rraman_spectrum.png')
