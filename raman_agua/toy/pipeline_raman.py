"""
pipeline_raman.py — o tutorial do GPAW inteiro, do zero, em numpy.

Rode:   ../../.venv/bin/python pipeline_raman.py

Faz, na ordem, EXATAMENTE as mesmas etapas do tutorial de agua do GPAW:

  etapa 0  geometria relaxada                (tutorial: FIRE -> relaxed.traj)
  etapa 1  hessiana por diferencas finitas   (tutorial: Infrared/Vibrations)
  etapa 2  modos normais + frequencias       (tutorial: ir.summary())
  etapa 3  d(mu)/dq  -> intensidades IR      (tutorial: coluna (D/A)^2/amu)
  etapa 4  d(alpha)/dq em omega=0 -> Raman estatico   (PlaczekStatic)
  etapa 5  d(alpha(omega))/dq     -> Raman ressonante (Placzek)
  etapa 6  espectro com alargamento Lorentziano       (pz.get_spectrum)

A diferenca e so o "backend": em vez de DFT/TDDFT usamos o modelo analitico
de `modelo_agua.py`. Os numeros nao sao quantitativos; o MECANISMO e.
"""

import numpy as np

from modelo_agua import (geometria_relaxada, polarizabilidade,
                         CampoDeForcaAgua)

# 1 sqrt(eV / (amu * A^2))  em numero de onda [cm^-1]
CM = 521.47
DELTA = 0.01          # deslocamento das diferencas finitas [A] (ASE usa 0.01)

# cargas parciais de brinquedo, so para ter um dipolo e uma intensidade IR
CARGAS = np.array([-0.82, 0.41, 0.41])


# ---------------------------------------------------------------------------
# etapa 1: hessiana por diferencas finitas
# ---------------------------------------------------------------------------
def hessiana(atoms, delta=DELTA):
    """H[i,j] = d^2E / dx_i dx_j, obtida derivando as FORCAS.

    Esta e a rotina que o `ase.vibrations.Vibrations` executa: para cada um
    dos 3N graus de liberdade ele desloca +delta e -delta e guarda as forcas.
    Custo: 6N+1 calculos de estrutura eletronica (para a agua, 19).
    E por isso que o tutorial diz que essa parte precisa de forcas MUITO bem
    convergidas (fmax=0.01, h=0.20): erro na forca -> erro na frequencia.
    """
    pos0 = atoms.get_positions()
    n = pos0.size
    H = np.zeros((n, n))
    for i in range(n):
        for sinal in (+1, -1):
            pos = pos0.copy().ravel()
            pos[i] += sinal * delta
            atoms.set_positions(pos.reshape(-1, 3))
            f = atoms.get_forces().ravel()
            H[i] -= sinal * f / (2 * delta)     # -dF/dx = d2E/dx2
    atoms.set_positions(pos0)
    return 0.5 * (H + H.T)                      # simetriza (ASE faz igual)


def modos_normais(atoms, H):
    """Resolve o problema de autovalor com massa: H w = omega^2 M w.

    Truque padrao: pondere pela massa (H~_ij = H_ij / sqrt(m_i m_j)) e o
    problema generalizado vira um autovalor simetrico comum — ou seja, uma
    `numpy.linalg.eigh`. Autovalor -> frequencia; autovetor -> o desenho do
    movimento (o "modo normal").
    """
    m = np.repeat(atoms.get_masses(), 3)
    W = 1.0 / np.sqrt(m)
    Hm = H * np.outer(W, W)
    vals, vecs = np.linalg.eigh(Hm)

    # autovalor negativo -> frequencia imaginaria. No tutorial as 5 primeiras
    # linhas aparecem com "i" (223.0i, 195.1i, ...): sao as translacoes e
    # rotacoes, que deveriam dar 0 e dao um residuo numerico. Nao sao fisica,
    # sao ruido. O proprio texto avisa: "only the last three are meaningful".
    freq = np.sign(vals) * CM * np.sqrt(np.abs(vals))
    # autovetores em coordenadas cartesianas (deslocamento real dos atomos)
    cart = (vecs.T * W).reshape(len(vals), -1, 3)
    return freq, vecs, cart


# ---------------------------------------------------------------------------
# etapas 3-5: derivadas de mu e de alpha ao longo de cada modo
# ---------------------------------------------------------------------------
def derivadas_ao_longo_dos_modos(atoms, cart, omegas, delta=DELTA):
    """Para cada modo k: d(mu)/dQ_k  e  d(alpha)/dQ_k, por diferenca central.

    Q_k e a coordenada normal (ponderada por massa). Deslocamos a molecula
    "para frente" e "para tras" ao longo do modo e olhamos como mu e alpha
    mudam. Isso e o coracao do Raman:

        Raman  <->  d(alpha)/dQ != 0      (a luz precisa sentir a vibracao
        IR     <->  d(mu)/dQ    != 0       na polarizabilidade)
    """
    pos0 = atoms.get_positions()
    m = atoms.get_masses()
    nmodos = len(cart)
    dmu = np.zeros((nmodos, 3))
    dalpha = np.zeros((nmodos, len(omegas), 3, 3), dtype=complex)

    for k in range(nmodos):
        # normaliza o passo em coordenada ponderada por massa
        desl = cart[k]
        norma = np.sqrt((desl**2 * m[:, None]).sum())
        desl = desl / norma                      # dQ em A*sqrt(amu)

        acc_mu, acc_al = [], []
        for sinal in (+1, -1):
            atoms.set_positions(pos0 + sinal * delta * desl)
            p = atoms.get_positions()
            acc_mu.append((CARGAS[:, None] * p).sum(axis=0))
            acc_al.append([polarizabilidade(atoms, w) for w in omegas])
        dmu[k] = (acc_mu[0] - acc_mu[1]) / (2 * delta)
        dalpha[k] = (np.array(acc_al[0]) - np.array(acc_al[1])) / (2 * delta)

    atoms.set_positions(pos0)
    return dmu, dalpha


def intensidade_raman(da):
    """Invariantes do tensor derivada -> intensidade Raman (nao polarizada).

        I  ~  45 |alpha_medio'|^2 + 7 |gamma'|^2

    alpha_medio' = traco/3  (parte isotropica, "respiracao")
    gamma'       = parte anisotropica (deformacao da nuvem eletronica)

    Sao esses dois invariantes que sobrevivem a media sobre todas as
    orientacoes da molecula no gas — no experimento a molecula esta girando.
    """
    a = np.trace(da) / 3.0
    d = da - a * np.eye(3)
    # gamma'^2 = 1.5 * soma |d_ij|^2  (identidade valida porque d tem traco 0)
    gamma2 = 1.5 * np.sum(np.abs(d)**2)
    return 45 * np.abs(a)**2 + 7 * gamma2


def espectro(freqs, intens, gamma_cm=20.0, x=None):
    """Soma de Lorentzianas: o que o `pz.get_spectrum(...)` devolve.

    O calculo da linhas infinitamente finas (delta de Dirac). O experimento
    tem largura (tempo de vida, resolucao, rotacoes). `gamma` e o parametro
    cosmetico que transforma o "espectro de palitos" num espectro parecido
    com o medido.
    """
    if x is None:
        x = np.linspace(1000, 4200, 4000)
    y = np.zeros_like(x)
    for f, i in zip(freqs, intens):
        if f <= 1.0:
            continue
        y += i * (gamma_cm / 2)**2 / ((x - f)**2 + (gamma_cm / 2)**2)
    return x, y


# ---------------------------------------------------------------------------
def main():
    np.set_printoptions(precision=3, suppress=True)
    atoms = geometria_relaxada()
    atoms.calc = CampoDeForcaAgua()

    print('=' * 68)
    print('etapa 0 — geometria relaxada')
    print('=' * 68)
    print(atoms.get_positions())
    print('forca maxima [eV/A]:', np.abs(atoms.get_forces()).max())

    print()
    print('=' * 68)
    print('etapa 1-2 — hessiana (diferencas finitas) e modos normais')
    print('=' * 68)
    H = hessiana(atoms)
    freq, _, cart = modos_normais(atoms, H)

    omegas = np.array([0.0, 2.41, 5.0, 6.5, 7.0, 7.45, 8.0])
    dmu, dalpha = derivadas_ao_longo_dos_modos(atoms, cart, omegas)

    ir = (dmu**2).sum(axis=1)
    raman = np.array([[intensidade_raman(dalpha[k, j])
                       for j in range(len(omegas))]
                      for k in range(len(freq))])

    print('-' * 68)
    print(' modo   freq [cm^-1]    IR (u.a.)   Raman est.   Raman 8.0 eV')
    print('-' * 68)
    for k in range(len(freq)):
        f = freq[k]
        rot = f'{abs(f):8.1f}i' if f < 0 else f'{f:9.1f}'
        print(f'  {k}   {rot}     {ir[k]:9.3f}   {raman[k, 0]:10.2f}   '
              f'{raman[k, -1]:12.2f}')
    print('-' * 68)
    print('as 6 primeiras linhas sao translacoes/rotacoes = ruido numerico')
    print('(no tutorial elas aparecem como 223.0i, 195.1i, ... e 239.9)')

    print()
    print('=' * 68)
    print('etapa 5 — dependencia com a energia do laser (efeito ressonante)')
    print('=' * 68)
    reais = [k for k in range(len(freq)) if freq[k] > 500]
    cab = '  '.join(f'{freq[k]:7.0f}' for k in reais)
    print(f' laser [eV] |  modos: {cab}   (cm^-1)')
    for j, w in enumerate(omegas):
        linha = '  '.join(f'{raman[k, j]:7.1f}' for k in reais)
        print(f'   {w:5.2f}    |          {linha}')
    print()
    print('note como as intensidades RELATIVAS mudam: perto de 7.45 eV (a')
    print('primeira excitacao do modelo) o modo de estiramento explode,')
    print('porque e ele que "empurra" a molecula na direcao do estado')
    print('excitado. E esse o efeito Raman ressonante.')

    np.savez('resultado_toy.npz', freq=freq, cart=cart, ir=ir,
             raman=raman, omegas=omegas, H=H,
             pos=atoms.get_positions(), Z=atoms.get_atomic_numbers())
    print('\ndados salvos em resultado_toy.npz (usados por gerar_figuras.py)')


if __name__ == '__main__':
    main()
