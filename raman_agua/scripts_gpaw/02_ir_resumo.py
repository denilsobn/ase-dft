"""
ETAPA 2 — ler o cache 'ir/' e imprimir a tabela de frequencias.
Barato: nao roda DFT, so le os arquivos ja gravados pela etapa 1.
"""
from ase import io
from ase.vibrations.infrared import Infrared

atoms = io.read('relaxed.traj')
ir = Infrared(atoms, name='ir')        # 'name' = qual cache ler
with open('H2O_ir_summary.txt', 'w') as fd:
    ir.summary(log=fd)
print(open('H2O_ir_summary.txt').read())
# Resultado esperado (do tutorial): 5 frequencias imaginarias (ruido das
# translacoes/rotacoes), depois 239.9 (rotacao residual) e os 3 modos
# REAIS: 1602.7 (tesoura), 3722.0 (estiramento simetrico) e
# 3825.4 cm^-1 (estiramento antissimetrico).
