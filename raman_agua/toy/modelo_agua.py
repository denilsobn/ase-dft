"""
modelo_agua.py — o "DFT de brinquedo" usado no material didatico.

Por que isso existe?
--------------------
O tutorial do GPAW precisa de DFT real (GPAW + libxc + horas de CPU) para
responder duas perguntas sobre a molecula de agua:

    1) qual a ENERGIA e as FORCAS de uma geometria qualquer?   -> vibracoes
    2) qual a POLARIZABILIDADE alpha(omega) dessa geometria?   -> Raman

Aqui trocamos o DFT por duas funcoes analiticas baratas que respondem as
MESMAS duas perguntas. Todo o resto do pipeline (diferencas finitas,
hessiana, modos normais, derivada da polarizabilidade, espectro) fica
identico ao do tutorial — e roda em milissegundos no seu notebook.

Analogia de computacao: o GPAW e o "backend de producao"; este arquivo e
um "mock/stub" com a mesma interface. Voce testa o algoritmo sem pagar o
custo do backend.
"""

import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes

# ---------------------------------------------------------------------------
# Parametros do campo de forca (ajustados para dar frequencias parecidas com
# as do tutorial: ~1600, ~3720 e ~3825 cm^-1)
# ---------------------------------------------------------------------------
R0 = 0.9611          # comprimento de ligacao O-H de equilibrio [A]
THETA0 = 1.8242      # angulo H-O-H de equilibrio [rad]  (~104.5 graus)
K_BOND = 49.85        # constante elastica da ligacao [eV/A^2]
K_ANG = 4.09          # constante elastica angular    [eV/rad^2]
K_COUPLE = -1.06      # acoplamento estiramento-estiramento [eV/A^2]


def geometria_relaxada():
    """Molecula de agua no minimo EXATO deste campo de forca.

    No tutorial isso e o resultado do `FIRE(atoms).run(fmax=0.01)` gravado
    em `relaxed.traj`. Aqui sabemos a resposta analiticamente.
    """
    meio = THETA0 / 2
    pos = [
        [0.0, 0.0, 0.0],                                  # O
        [R0 * np.sin(meio), 0.0, R0 * np.cos(meio)],      # H
        [-R0 * np.sin(meio), 0.0, R0 * np.cos(meio)],     # H
    ]
    atoms = Atoms('OHH', positions=pos)
    atoms.calc = CampoDeForcaAgua()
    return atoms


# ---------------------------------------------------------------------------
# 1) Energia e forcas  ->  no tutorial: GPAW(mode='fd', xc='PBE', h=0.2)
# ---------------------------------------------------------------------------
class CampoDeForcaAgua(Calculator):
    """Energia potencial harmonica da agua: 2 molas + 1 mola angular.

    E = 1/2 k_b (r1-r0)^2 + 1/2 k_b (r2-r0)^2
        + k_c (r1-r0)(r2-r0)
        + 1/2 k_a (theta-theta0)^2

    O termo de acoplamento `k_c` e o que separa o estiramento simetrico do
    antissimetrico (sem ele os dois teriam exatamente a mesma frequencia).
    As forcas sao obtidas por diferencas finitas da propria energia — de
    novo, para deixar o mecanismo visivel em vez de esconde-lo em algebra.
    """

    implemented_properties = ['energy', 'free_energy', 'forces']

    def _energia(self, pos):
        o, h1, h2 = pos
        v1, v2 = h1 - o, h2 - o
        r1, r2 = np.linalg.norm(v1), np.linalg.norm(v2)
        cos = np.dot(v1, v2) / (r1 * r2)
        theta = np.arccos(np.clip(cos, -1.0, 1.0))
        d1, d2 = r1 - R0, r2 - R0
        return (0.5 * K_BOND * (d1**2 + d2**2)
                + K_COUPLE * d1 * d2
                + 0.5 * K_ANG * (theta - THETA0)**2)

    def calculate(self, atoms=None, properties=('energy',),
                  system_changes=all_changes):
        Calculator.calculate(self, atoms, properties, system_changes)
        pos = self.atoms.get_positions()
        e = self._energia(pos)

        # forca = -gradiente da energia, por diferencas finitas centradas
        d = 1e-5
        f = np.zeros_like(pos)
        for i in range(len(pos)):
            for c in range(3):
                p = pos.copy(); p[i, c] += d
                mais = self._energia(p)
                p = pos.copy(); p[i, c] -= d
                menos = self._energia(p)
                f[i, c] = -(mais - menos) / (2 * d)

        self.results = {'energy': e, 'free_energy': e, 'forces': f}


# ---------------------------------------------------------------------------
# 2) Polarizabilidade  ->  no tutorial: static_polarizability() (estatica)
#                          ou LrTDDFT (ressonante)
# ---------------------------------------------------------------------------
# Estados excitados de brinquedo. No tutorial esses numeros saem do LrTDDFT
# (por isso `energy_range=17` eV: quantas excitacoes calcular).
# O ponto fisico importante: a energia da excitacao DEPENDE da geometria.
# Quando a ligacao O-H estica, o estado excitado desce em energia
# (dE/dr < 0) — e e exatamente essa dependencia que gera o efeito
# ressonante (o modo "sente" o estado excitado).
E_EX = np.array([7.45, 9.20, 9.93])        # energias de excitacao [eV]
F_EX = np.array([0.055, 0.080, 0.100])     # forcas de oscilador (adimensional)
DE_DR = np.array([-2.6, -1.1, -0.5])       # dE_ex/d(r_OH) [eV/A] por ligacao
GAMMA_EX = 0.20                            # amortecimento/tempo de vida [eV]

ALPHA_BASE = 0.60     # contribuicao "de caroco", isotropica [A^3]
DALPHA_DR = 1.30      # quanto a polarizabilidade da ligacao cresce ao esticar


def polarizabilidade(atoms, omega=0.0, gamma=GAMMA_EX):
    """Tensor de polarizabilidade 3x3 (em A^3) da geometria `atoms`.

    Modelo: soma de Kramers-Heisenberg sobre 3 estados excitados,

        alpha(omega) = alpha_caroco + sum_n  f_n * (v_n v_n^T)
                                      ------------------------------
                                      E_n^2 - (hbar*omega)^2 - i*gamma*hbar*omega

    com duas dependencias geometricas:
      * v_n  = direcao do dipolo de transicao, amarrada as ligacoes O-H
               (ela gira quando o angulo H-O-H muda)  -> modo de tesoura
      * E_n  = energia da excitacao, que cai quando as ligacoes esticam
               -> estiramentos, e a fonte do ganho ressonante

    Para omega = 0 isto reduz a polarizabilidade ESTATICA: o caso do
    script `03_static_raman.py` do tutorial.
    """
    pos = atoms.get_positions()
    o, h1, h2 = pos
    v1, v2 = h1 - o, h2 - o
    r1, r2 = np.linalg.norm(v1), np.linalg.norm(v2)
    u1, u2 = v1 / r1, v2 / r2

    # direcoes: "simetrica" (bissetriz) e "antissimetrica"
    s = (u1 + u2); s /= np.linalg.norm(s)
    a = (u1 - u2); a /= np.linalg.norm(a)
    n = np.cross(u1, u2)                       # fora do plano
    if np.linalg.norm(n) < 1e-12:
        n = np.array([0.0, 1.0, 0.0])
    n = n / np.linalg.norm(n)
    direcoes = [s, a, n]

    # deslocamento medio das ligacoes desloca as energias de excitacao
    dr = (r1 - R0) + (r2 - R0)
    En = E_EX + DE_DR * dr

    alpha = np.zeros((3, 3), dtype=complex)
    # termo "de caroco": duas ligacoes polarizaveis ao longo de u1 e u2
    for u, r in ((u1, r1), (u2, r2)):
        apar = ALPHA_BASE + DALPHA_DR * (r - R0)
        alpha += apar * np.outer(u, u) + 0.25 * ALPHA_BASE * (np.eye(3) - np.outer(u, u))

    # termo ressonante (soma sobre estados)
    for En_i, f_i, v in zip(En, F_EX, direcoes):
        denom = En_i**2 - omega**2 - 1j * gamma * omega
        alpha += f_i * En_i * np.outer(v, v) / denom * 8.0

    return alpha


def polarizabilidade_estatica(atoms):
    """Atalho: alpha(omega=0), real. Equivale ao `static_polarizability`."""
    return polarizabilidade(atoms, omega=0.0).real
