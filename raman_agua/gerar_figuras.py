"""
gerar_figuras.py — todas as figuras do material didatico.

Rode:  .venv/bin/python gerar_figuras.py
Precisa de:  toy/resultado_toy.npz  (gerado por toy/pipeline_raman.py)
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(AQUI, 'toy'))
FIG = os.path.join(AQUI, 'figuras')
os.makedirs(FIG, exist_ok=True)

# ---- paleta (light mode, validada) ---------------------------------------
SURF = '#fcfcfb'
INK = '#0b0b0b'
INK2 = '#52514e'
GRID = '#dcdbd6'
S1, S2, S3, S4 = '#2a78d6', '#eb6834', '#1baf7a', '#eda100'

plt.rcParams.update({
    'figure.facecolor': SURF, 'axes.facecolor': SURF,
    'savefig.facecolor': SURF, 'font.size': 9,
    'text.color': INK, 'axes.labelcolor': INK2, 'axes.edgecolor': GRID,
    'xtick.color': INK2, 'ytick.color': INK2,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
    'lines.linewidth': 2.0, 'figure.dpi': 170, 'savefig.dpi': 170,
    'savefig.bbox': 'tight', 'legend.frameon': False,
})

# ---- dados reais do tutorial GPAW ---------------------------------------
TUT_FREQ = np.array([1602.7, 3722.0, 3825.4])
TUT_NOMES = ['tesoura\n(bend)', 'estiramento\nsimetrico', 'estiramento\nantissimetrico']
TUT_IR = np.array([1.6509, 0.0679, 1.2355])          # (D/A)^2/amu
TUT_RAMAN_EST = np.array([0.87, 112.74, 27.21])      # A^4/amu (campo finito)
TUT_RAMAN_PZ0 = np.array([43.33, 154.76, 57.14])     # A^4/amu (LrTDDFT, 0 eV)

D = np.load(os.path.join(AQUI, 'toy', 'resultado_toy.npz'))


def salvar(fig, nome):
    p = os.path.join(FIG, nome)
    fig.savefig(p)
    plt.close(fig)
    print('escrito', p)


# =========================================================================
# 1. o pipeline
# =========================================================================
def fig_pipeline():
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    ax.set_axis_off()
    caixas = [
        (0.06, 0.70, 'relaxacao\nFIRE, fmax=0.01, h=0.20', S1,
         'geometria de equilibrio\n(relaxed.traj)'),
        (0.06, 0.38, 'deslocamentos finitos\nInfrared / Vibrations', S1,
         '6N+1 = 19 calculos DFT\nhessiana -> frequencias'),
        (0.40, 0.70, 'polarizabilidade estatica\ncampo eletrico finito', S3,
         'd(alpha)/dq  ->  Raman\nfora de ressonancia'),
        (0.40, 0.38, 'excitacoes LrTDDFT\nem cada deslocamento', S2,
         'alpha(omega) completo\n-> Raman ressonante'),
        (0.72, 0.54, 'Placzek\nsummary / get_spectrum', S4,
         'intensidades e espectro\npara cada cor de laser'),
    ]
    for x, y, titulo, cor, sub in caixas:
        ax.add_patch(FancyBboxPatch((x, y), 0.25, 0.20, transform=ax.transAxes,
                                    boxstyle='round,pad=0.012,rounding_size=0.02',
                                    fc=cor, ec='none', alpha=0.13))
        ax.text(x + 0.125, y + 0.152, titulo, transform=ax.transAxes,
                ha='center', va='center', fontsize=8.2, color=INK,
                fontweight='bold')
        ax.text(x + 0.125, y + 0.055, sub, transform=ax.transAxes,
                ha='center', va='center', fontsize=7.2, color=INK2)

    def flecha(a, b, cor=INK2):
        ax.add_patch(FancyArrowPatch(a, b, transform=ax.transAxes,
                                     arrowstyle='-|>', mutation_scale=11,
                                     color=cor, lw=1.2,
                                     connectionstyle='arc3,rad=0.0'))
    flecha((0.185, 0.70), (0.185, 0.585))
    flecha((0.31, 0.80), (0.40, 0.80))
    flecha((0.31, 0.48), (0.40, 0.48))
    flecha((0.65, 0.78), (0.72, 0.68))
    flecha((0.65, 0.46), (0.72, 0.58))
    ax.text(0.5, 0.20, 'etapa 1 (malha fina h=0.20): FREQUENCIAS   |   '
            'etapas 2-3 (malha grossa h=0.25): INTENSIDADES',
            transform=ax.transAxes, ha='center', fontsize=7.6, color=INK2)
    ax.text(0.5, 0.06, 'o custo cresce da esquerda para a direita: '
            'LrTDDFT em 19 geometrias e o gargalo',
            transform=ax.transAxes, ha='center', fontsize=7.6, color=S2)
    ax.set_title('Pipeline do tutorial: de uma molecula a um espectro',
                 loc='left', fontsize=10.5, fontweight='bold', pad=2)
    salvar(fig, 'fig01_pipeline.png')


# =========================================================================
# 2. diagrama de niveis (Rayleigh / Stokes / anti-Stokes / ressonante)
# =========================================================================
def fig_niveis():
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    ax.set_axis_off()
    ax.set_xlim(0, 10.6); ax.set_ylim(-0.5, 6.1)

    # estado fundamental: niveis vibracionais
    for v, y in enumerate([0.0, 0.42, 0.84]):
        ax.plot([0.3, 9.7], [y, y], color=INK, lw=1.6 if v == 0 else 1.0)
        ax.text(9.8, y, f'v={v}', fontsize=7.5, color=INK2, va='center')
    ax.text(0.3, -0.33, 'estado eletronico fundamental', fontsize=7.5, color=INK2)

    # estado excitado real
    for y in (4.6, 5.0, 5.4):
        ax.plot([0.3, 9.7], [y, y], color=S2, lw=1.4 if y == 4.6 else 0.9)
    ax.text(0.3, 5.62, 'estado eletronico excitado (real)  —  E_ex',
            fontsize=7.5, color=S2)

    # estado virtual
    ax.plot([0.3, 6.9], [2.7, 2.7], color=INK2, lw=1.0, ls=(0, (4, 3)))
    ax.text(0.35, 2.80, 'estado "virtual" — nao e um autoestado da molecula',
            fontsize=7.2, color=INK2)

    def seta(x, y0, y1, cor, largura=2.0):
        ax.add_patch(FancyArrowPatch((x, y0), (x, y1), arrowstyle='-|>',
                                     mutation_scale=10, color=cor, lw=largura))

    processos = [
        (1.1, 0.0, 2.7, 0.0, S1, 'Rayleigh', 'elastico\n(sem informacao\nvibracional)'),
        (3.0, 0.0, 2.7, 0.42, S3, 'Stokes', 'perde energia\npara a vibracao\n(o sinal usual)'),
        (4.9, 0.42, 2.7, 0.0, S4, 'anti-Stokes', 'ganha energia\nda vibracao\n(mais fraco)'),
        (7.6, 0.0, 4.6, 0.42, S2, 'RESSONANTE', 'laser bate na\nexcitacao real\nganho de 10$^3$-10$^6$'),
    ]
    for x, yi, ytop, yf, cor, nome, desc in processos:
        seta(x, yi, ytop, cor)
        seta(x + 0.55, ytop, yf, cor)
        ax.text(x + 0.28, 2.18, nome, ha='center', fontsize=8.4, va='bottom',
                color=cor, fontweight='bold')
        ax.text(x + 0.28, 2.02, desc, ha='center', fontsize=7.0, color=INK2, va='top', linespacing=1.5,
                bbox=dict(fc=SURF, ec='none', pad=1.5))

    ax.annotate('', xy=(7.15, 4.55), xytext=(7.15, 2.75),
                arrowprops=dict(arrowstyle='<->', color=INK2, lw=0.9))
    ax.text(7.05, 3.65, 'quanto menor essa distancia,\nmaior o sinal Raman',
            fontsize=7.0, color=INK2, ha='right', va='center')
    ax.set_title('Os quatro processos: o que o laser faz com a molecula',
                 loc='left', fontsize=10.5, fontweight='bold')
    salvar(fig, 'fig02_niveis.png')


# =========================================================================
# 3. os modos normais da agua (autovetores do toy model)
# =========================================================================
def fig_modos():
    pos = D['pos']
    cart = D['cart']
    freq = D['freq']
    reais = [k for k in range(len(freq)) if freq[k] > 500]
    nomes = ['tesoura (bend)', 'estiramento simetrico', 'estiramento antissimetrico']

    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.7))
    for ax, k, nome in zip(axes, reais, nomes):
        ax.set_axis_off()
        ax.set_aspect('equal')
        v = cart[k]
        v = v / np.abs(v).max() * 0.55
        for (x, _, z), cor, raio, rot in zip(pos, [S1, INK2, INK2],
                                             [0.20, 0.13, 0.13], 'OHH'):
            ax.add_patch(plt.Circle((x, z), raio, fc=cor, ec='none',
                                    alpha=0.85 if rot == 'O' else 0.45))
            ax.text(x, z, rot, ha='center', va='center', fontsize=7.5,
                    color='white' if rot == 'O' else INK)
        for i in range(2):
            ax.plot([pos[0, 0], pos[i + 1, 0]], [pos[0, 2], pos[i + 1, 2]],
                    color=INK2, lw=1.2, zorder=0, alpha=0.5)
        for i in range(3):
            ax.add_patch(FancyArrowPatch((pos[i, 0], pos[i, 2]),
                                         (pos[i, 0] + v[i, 0], pos[i, 2] + v[i, 2]),
                                         arrowstyle='-|>', mutation_scale=9,
                                         color=S2, lw=1.6))
        ax.set_xlim(-1.55, 1.55); ax.set_ylim(-0.75, 1.75)
        ax.set_title(f'{nome}\n{freq[k]:.0f} cm$^{{-1}}$  (tutorial: '
                     f'{TUT_FREQ[reais.index(k)]:.0f})',
                     fontsize=8.2, color=INK)
    fig.suptitle('Os 3 modos normais reais da agua (3N-6 = 3): '
                 'autovetores da hessiana ponderada por massa',
                 fontsize=10, fontweight='bold', x=0.02, ha='left', y=1.02)
    salvar(fig, 'fig03_modos.png')


# =========================================================================
# 4. superficie de energia + diferencas finitas
# =========================================================================
def fig_pes():
    q = np.linspace(-0.6, 0.6, 400)
    k = 12.0
    E = 0.5 * k * q**2 + 1.6 * q**4        # "verdade": harmonico + anarmonico
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.0))
    fig.subplots_adjust(wspace=0.32)

    ax1.plot(q, E, color=S1)
    ax1.plot(q, 0.5 * k * q**2, color=S2, ls='--', lw=1.4)
    ax1.text(0.03, 0.94, 'curva real  E(q)', transform=ax1.transAxes,
             fontsize=7.6, color=S1, va='top')
    ax1.text(0.44, 0.94, 'parabola ajustada =\naproximacao harmonica',
             transform=ax1.transAxes, fontsize=7.6, color=S2, va='top')
    d = 0.18
    for s_ in (-1, 1):
        ax1.plot([s_ * d, s_ * d], [0, 0.5 * k * d**2 + 1.6 * d**4], color=INK2,
                 lw=0.8, ls=':')
        ax1.plot(s_ * d, 0.5 * k * d**2 + 1.6 * d**4, 'o', ms=5, color=INK2)
    ax1.annotate('', xy=(d, -0.35), xytext=(-d, -0.35),
                 arrowprops=dict(arrowstyle='<->', color=INK2, lw=0.9))
    ax1.text(0, -0.78, r'$2\delta$ = 0.02 A (o padrao do ASE)', ha='center',
             fontsize=7.2, color=INK2)
    ax1.set_xlabel('deslocamento ao longo do modo  q')
    ax1.set_ylabel('energia [eV]')
    ax1.set_ylim(-1.0, 3.4)
    ax1.set_title('a curvatura do fundo do poco e a frequencia',
                  fontsize=8.6, loc='left', color=INK)

    deltas = np.logspace(-3.3, -0.3, 60)
    ruido = 3e-4
    trunc = 2 * 1.6 * deltas**2
    erro_ruido = ruido / deltas
    ax2.loglog(deltas, trunc, color=S1, lw=1.6)
    ax2.loglog(deltas, erro_ruido, color=S2, lw=1.6)
    ax2.loglog(deltas, trunc + erro_ruido, color=INK, lw=2.2)
    ax2.text(0.56, 0.20, 'truncamento\n(anarmonicidade)\n$\\sim \\delta^2$',
             transform=ax2.transAxes, fontsize=7.2, color=S1)
    ax2.text(0.04, 0.76, 'ruido numerico\nda forca  $\\sim 1/\\delta$',
             transform=ax2.transAxes, fontsize=7.2, color=S2)
    ax2.text(0.33, 0.62, 'erro total', transform=ax2.transAxes, fontsize=7.6,
             color=INK, fontweight='bold')
    ax2.axvline(0.01, color=INK2, lw=0.9, ls=':')
    ax2.text(0.0115, 0.90, '$\\delta$ = 0.01 A', fontsize=7.2, color=INK2,
             transform=ax2.get_xaxis_transform(),
             bbox=dict(fc=SURF, ec='none', pad=1.5))
    ax2.set_xlabel('passo da diferenca finita  $\\delta$ [A]')
    ax2.set_ylabel('erro na 2a derivada')
    ax2.set_title('por que o tutorial exige fmax=0.01 e h=0.20',
                  fontsize=8.6, loc='left', color=INK)
    salvar(fig, 'fig04_diferencas_finitas.png')


# =========================================================================
# 5. IR vs Raman estatico vs Placzek(0 eV) — dados REAIS do tutorial
# =========================================================================
def fig_ir_vs_raman():
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8), sharex=True)
    fig.subplots_adjust(wspace=0.42)
    dados = [(TUT_IR, 'IR: $|d\\mu/dq|^2$', '(D/A)$^2$/amu', S1),
             (TUT_RAMAN_EST, 'Raman estatico (campo finito)', 'A$^4$/amu', S3),
             (TUT_RAMAN_PZ0, 'Placzek/LrTDDFT em 0 eV', 'A$^4$/amu', S2)]
    x = np.arange(3)
    for ax, (v, tit, uni, cor) in zip(axes, dados):
        ax.bar(x, v, width=0.6, color=cor, alpha=0.9)
        for xi, vi in zip(x, v):
            ax.text(xi, vi + 0.03 * v.max(), f'{vi:.4g}', ha='center',
                    fontsize=7.0, color=INK)
        ax.set_xticks(x)
        ax.set_xticklabels([f'{f:.0f}' for f in TUT_FREQ], fontsize=7.5)
        ax.set_ylim(0, v.max() * 1.22)
        ax.set_title(tit, fontsize=8.2, loc='left', color=INK)
        ax.set_ylabel(uni, fontsize=7.5)
        ax.set_xlabel('modo [cm$^{-1}$]', fontsize=7.5)
        ax.grid(axis='x', visible=False)
    fig.suptitle('Mesmos 3 modos, tres observaveis: IR e Raman NAO veem a '
                 'mesma coisa', fontsize=10, fontweight='bold', x=0.02,
                 ha='left', y=1.07)
    salvar(fig, 'fig05_ir_vs_raman.png')


# =========================================================================
# 6. d(alpha)/dq: a inclinacao E a intensidade
# =========================================================================
def fig_dalpha():
    from modelo_agua import geometria_relaxada, polarizabilidade
    atoms = geometria_relaxada()
    pos0 = atoms.get_positions()
    m = atoms.get_masses()
    cart, freq = D['cart'], D['freq']
    reais = [k for k in range(len(freq)) if freq[k] > 500]
    nomes = ['tesoura', 'estir. simetrico', 'estir. antissimetrico']
    cores = [S1, S3, S2]

    passos = np.linspace(-0.12, 0.12, 25)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.0))
    fig.subplots_adjust(wspace=0.34)
    meio = len(passos) // 2
    for idx, (k, nome, cor) in enumerate(zip(reais, nomes, cores)):
        desl = cart[k] / np.sqrt((cart[k]**2 * m[:, None]).sum())
        iso, off = [], []
        for t in passos:
            atoms.set_positions(pos0 + t * desl)
            al = polarizabilidade(atoms, 0.0).real
            iso.append(np.trace(al) / 3)
            off.append(al[0, 2])
        for ax, serie in ((ax1, np.array(iso)), (ax2, np.array(off))):
            y = serie - serie[meio]
            ax.plot(passos, y, color=cor)
            ax.annotate(nome, (passos[-1], y[-1]), textcoords='offset points',
                        xytext=(7, 9 - 9 * idx), color=cor, fontsize=7.4,
                        va='center')
    atoms.set_positions(pos0)
    for ax, tit, lab in ((ax1, 'parte isotropica  $\\bar{\\alpha}$ = tr($\\alpha$)/3',
                          r'$\Delta \bar{\alpha}$  [A$^3$]'),
                         (ax2, 'parte anisotropica (componente $\\alpha_{xz}$)',
                          r'$\Delta \alpha_{xz}$  [A$^3$]')):
        ax.axhline(0, color=GRID, lw=0.8)
        ax.axvline(0, color=GRID, lw=0.8)
        ax.set_xlim(-0.13, 0.30)
        ax.set_xlabel('coordenada normal  Q  [A $\\sqrt{\\mathrm{amu}}$]',
                      fontsize=8)
        ax.set_ylabel(lab, fontsize=8)
        ax.set_title(tit, fontsize=8.4, loc='left', color=INK)
    fig.suptitle('A regra de selecao do Raman e literalmente uma inclinacao  '
                 '(I ~ |d$\\alpha$/dQ|$^2$)\n'
                 'o estiramento antissimetrico tem inclinacao ZERO na parte '
                 'isotropica — ele so aparece pela anisotropica',
                 fontsize=9.2, x=0.02, ha='left', y=1.14, color=INK)
    salvar(fig, 'fig06_dalpha_dq.png')


# =========================================================================
# 7. ganho ressonante: intensidade vs energia do laser
# =========================================================================
def fig_ressonancia():
    from modelo_agua import geometria_relaxada, polarizabilidade, E_EX
    sys.path.insert(0, os.path.join(AQUI, 'toy'))
    from pipeline_raman import derivadas_ao_longo_dos_modos, intensidade_raman

    atoms = geometria_relaxada()
    cart, freq = D['cart'], D['freq']
    reais = [k for k in range(len(freq)) if freq[k] > 500]
    omegas = np.linspace(0.2, 9.6, 200)
    _, dal = derivadas_ao_longo_dos_modos(atoms, cart, omegas)
    I = np.array([[intensidade_raman(dal[k, j]) for j in range(len(omegas))]
                  for k in reais])

    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    nomes = ['tesoura 1602', 'estir. sim. 3714', 'estir. antis. 3849']
    for i, (nome, cor) in enumerate(zip(nomes, [S1, S3, S2])):
        ax.semilogy(omegas, I[i], color=cor)
        ax.text(9.7, I[i, -1], nome, color=cor, fontsize=7.6, va='center')
    for e in E_EX:
        ax.axvline(e, color=INK2, lw=0.8, ls=':')
        ax.text(e, 0.02, f' E$_{{ex}}$ = {e} eV', fontsize=6.8, color=INK2,
                rotation=90, va='bottom', transform=ax.get_xaxis_transform())
    for x, txt in [(2.41, 'laser verde\n514 nm'), (8.0, 'UV de vacuo\n155 nm')]:
        ax.axvline(x, color=S4, lw=1.2)
        ax.text(x, 0.55, txt, fontsize=7.2, color=S4, ha='center',
                transform=ax.get_xaxis_transform(),
                bbox=dict(fc=SURF, ec='none', pad=1.5))
    ax.set_xlim(0, 11.6)
    ax.set_xlabel('energia do foton incidente [eV]')
    ax.set_ylabel('intensidade Raman (u.a., escala log)')
    ax.set_title('Ressonancia: a intensidade nao muda um pouco, muda ordens '
                 'de grandeza\n— e cada modo ganha de um jeito diferente '
                 '(modelo de brinquedo)',
                 fontsize=9.2, loc='left', color=INK)
    salvar(fig, 'fig07_ressonancia.png')


# =========================================================================
# 8. espectros em duas cores de laser (reproduz a figura do tutorial)
# =========================================================================
def fig_espectros():
    from modelo_agua import geometria_relaxada
    from pipeline_raman import (derivadas_ao_longo_dos_modos,
                               intensidade_raman, espectro)
    atoms = geometria_relaxada()
    cart, freq = D['cart'], D['freq']
    omg = np.array([2.41, 8.0])
    _, dal = derivadas_ao_longo_dos_modos(atoms, cart, omg)

    fig, axes = plt.subplots(2, 1, figsize=(7.2, 4.0), sharex=True)
    for j, (ax, w, cor) in enumerate(zip(axes, omg, [S1, S2])):
        I = np.array([intensidade_raman(dal[k, j]) for k in range(len(freq))])
        x, y = espectro(freq, I)
        ax.plot(x, y / y.max(), color=cor)
        ax.fill_between(x, 0, y / y.max(), color=cor, alpha=0.10)
        ax.text(0.02, 0.78, f'{w} eV', transform=ax.transAxes, fontsize=10,
                color=cor, fontweight='bold')
        ax.set_ylabel('secao de choque\n(normalizada)', fontsize=8)
        ax.set_ylim(0, 1.15)
        for k in range(len(freq)):
            if freq[k] > 500:
                ax.text(freq[k], min(I[k] / I[max(range(len(I)),
                        key=lambda i: I[i])] + 0.06, 1.05),
                        f'{freq[k]:.0f}', ha='center', fontsize=6.8, color=INK2)
    axes[1].set_xlabel('deslocamento Raman [cm$^{-1}$]')
    axes[0].set_title('O mesmo espectro, duas cores de laser: as alturas '
                      'RELATIVAS mudam\n(e o ponto da figura final do tutorial)',
                      fontsize=9.2, loc='left', color=INK)
    salvar(fig, 'fig08_espectros_2cores.png')


# =========================================================================
# 9. palitos -> Lorentzianas
# =========================================================================
def fig_alargamento():
    from pipeline_raman import espectro
    f = TUT_FREQ
    I = TUT_RAMAN_EST
    fig, ax = plt.subplots(figsize=(7.2, 2.7))
    ax.vlines(f, 0, I / I.max(), color=INK2, lw=1.4)
    ax.plot(f, I / I.max(), 'o', ms=5, color=INK2)
    for g, cor, lab in [(10, S1, 'gamma = 10 cm$^{-1}$'),
                        (60, S2, 'gamma = 60 cm$^{-1}$')]:
        x, y = espectro(f, I, gamma_cm=g, x=np.linspace(1400, 4100, 3000))
        ax.plot(x, y / I.max(), color=cor)
        ax.text(0.03, 0.92 - 0.12 * (g == 60), lab, transform=ax.transAxes,
                color=cor, fontsize=7.8)
    ax.text(0.03, 0.66, 'palitos = saida crua do calculo', transform=ax.transAxes,
            color=INK2, fontsize=7.8)
    ax.set_xlabel('deslocamento Raman [cm$^{-1}$]')
    ax.set_ylabel('intensidade (norm.)')
    ax.set_title('De linhas delta a um espectro: o alargamento Lorentziano e '
                 'um parametro, nao fisica',
                 fontsize=9.2, loc='left', color=INK)
    salvar(fig, 'fig09_alargamento.png')


if __name__ == '__main__':
    fig_pipeline()
    fig_niveis()
    fig_modos()
    fig_pes()
    fig_ir_vs_raman()
    fig_dalpha()
    fig_ressonancia()
    fig_espectros()
    fig_alargamento()
    print('\ntodas as figuras em', FIG)
