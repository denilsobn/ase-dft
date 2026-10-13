"""ETAPA 4 — tabela do Raman estatico (aproximacao de Placzek estatica)."""
from ase import io
from ase.vibrations.placzek import PlaczekStatic

atoms = io.read('relaxed.traj')
ram = PlaczekStatic(atoms, name='static_raman')
with open('H2O_Placzek_static_summary.txt', 'w') as fd:
    ram.summary(log=fd)
print(open('H2O_Placzek_static_summary.txt').read())
# Do tutorial: 1605.6 -> 0.87 ; 3720.5 -> 112.74 ; 3823.9 -> 27.21 A^4/amu.
# Leitura fisica: o estiramento simetrico domina o espectro Raman, a
# tesoura e quase invisivel. No IR a ordem e outra — sao regras de
# selecao diferentes (d(mu)/dq no IR, d(alpha)/dq no Raman).
