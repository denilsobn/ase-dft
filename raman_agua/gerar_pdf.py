"""
gerar_pdf.py — monta o guia em PDF a partir das figuras da pasta figuras/.

Rode:  .venv/bin/python gerar_pdf.py
Saida: Raman_Ressonante_Agua_Guia.pdf
"""
import os
import hashlib

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from reportlab.lib import colors
from reportlab.lib.enums import TA_JUSTIFY
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import (BaseDocTemplate, Frame, Image, KeepTogether,
                                NextPageTemplate, PageBreak, PageTemplate,
                                Paragraph, Preformatted, Spacer, Table,
                                TableStyle)

AQUI = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(AQUI, 'figuras')
EQ = os.path.join(AQUI, 'figuras', 'eq')
os.makedirs(EQ, exist_ok=True)
SAIDA = os.path.join(AQUI, 'Raman_Ressonante_Agua_Guia.pdf')

INK = colors.HexColor('#0b0b0b')
INK2 = colors.HexColor('#52514e')
S1 = colors.HexColor('#2a78d6')
S2 = colors.HexColor('#eb6834')
S3 = colors.HexColor('#1baf7a')
BG = colors.HexColor('#f4f4f1')
RULE = colors.HexColor('#dcdbd6')

ss = getSampleStyleSheet()
P = ParagraphStyle('P', parent=ss['BodyText'], fontName='Helvetica',
                   fontSize=9.6, leading=14.2, alignment=TA_JUSTIFY,
                   textColor=INK, spaceAfter=7)
H1 = ParagraphStyle('H1', parent=P, fontName='Helvetica-Bold', fontSize=16,
                    leading=19, spaceBefore=16, spaceAfter=9,
                    alignment=0, textColor=INK)
H2 = ParagraphStyle('H2', parent=P, fontName='Helvetica-Bold', fontSize=11.5,
                    leading=14, spaceBefore=11, spaceAfter=5, alignment=0)
CAP = ParagraphStyle('CAP', parent=P, fontSize=8.2, leading=11,
                     textColor=INK2, alignment=0, spaceBefore=3, spaceAfter=10)
LI = ParagraphStyle('LI', parent=P, leftIndent=12, bulletIndent=2,
                    spaceAfter=3.5)
CODE = ParagraphStyle('CODE', parent=ss['Code'], fontName='Courier',
                      fontSize=7.4, leading=9.4, textColor=INK,
                      backColor=BG, borderPadding=6, spaceBefore=3,
                      spaceAfter=9)
NOTE = ParagraphStyle('NOTE', parent=P, fontSize=9.0, leading=13,
                      leftIndent=9, rightIndent=6, borderPadding=7,
                      backColor=colors.HexColor('#eef4fc'), spaceBefore=6,
                      spaceAfter=10)


def eq(latex, tamanho=13, cor='#0b0b0b'):
    """Renderiza uma formula (mathtext do matplotlib) como imagem."""
    nome = hashlib.md5((latex + str(tamanho)).encode()).hexdigest()[:12]
    caminho = os.path.join(EQ, nome + '.png')
    if not os.path.exists(caminho):
        fig = plt.figure(figsize=(0.01, 0.01))
        fig.text(0, 0, f'${latex}$', fontsize=tamanho, color=cor)
        fig.savefig(caminho, dpi=330, bbox_inches='tight',
                    pad_inches=0.06, transparent=True)
        plt.close(fig)
    from PIL import Image as PILImage
    w, h = PILImage.open(caminho).size
    esc = 72.0 / 330.0
    img = Image(caminho, width=w * esc, height=h * esc)
    img.hAlign = 'CENTER'
    return KeepTogether([Spacer(1, 3), img, Spacer(1, 7)])


def figura(nome, legenda, largura=16.0 * cm):
    from PIL import Image as PILImage
    caminho = os.path.join(FIG, nome)
    w, h = PILImage.open(caminho).size
    img = Image(caminho, width=largura, height=largura * h / w)
    img.hAlign = 'CENTER'
    return KeepTogether([Spacer(1, 4), img, Paragraph(legenda, CAP)])


def codigo(txt, arquivo=None):
    partes = []
    if arquivo:
        partes.append(Paragraph(f'<font face="Courier" size="8" '
                                f'color="#52514e">{arquivo}</font>',
                                ParagraphStyle('f', parent=P, spaceAfter=1)))
    partes.append(Preformatted(txt.strip('\n'), CODE))
    return KeepTogether(partes)


def tabela(dados, larguras, destaque_cabecalho=True, fonte=8.2):
    linhas = [[Paragraph(f'<b>{c}</b>' if (i == 0 and destaque_cabecalho)
                         else c,
                         ParagraphStyle('t', parent=P, fontSize=fonte,
                                        leading=fonte * 1.35, alignment=0,
                                        spaceAfter=0))
               for c in linha] for i, linha in enumerate(dados)]
    t = Table(linhas, colWidths=larguras, hAlign='LEFT')
    t.setStyle(TableStyle([
        ('VALIGN', (0, 0), (-1, -1), 'TOP'),
        ('LINEBELOW', (0, 0), (-1, 0), 0.8, INK2),
        ('LINEBELOW', (0, 1), (-1, -2), 0.3, RULE),
        ('TOPPADDING', (0, 0), (-1, -1), 4),
        ('BOTTOMPADDING', (0, 0), (-1, -1), 4),
        ('LEFTPADDING', (0, 0), (-1, -1), 2),
    ]))
    if len(dados) > 5:                 # tabelas longas podem quebrar pagina
        return [Spacer(1, 3), t, Spacer(1, 10)]
    return [KeepTogether([Spacer(1, 3), t, Spacer(1, 10)])]


def bullets(itens):
    return [Paragraph(i, LI, bulletText='•') for i in itens]


# ===========================================================================
#  CONTEUDO
# ===========================================================================
h = []
add = h.append
adds = h.extend


def secao(titulo):
    add(Paragraph(titulo, H1))


def sub(titulo):
    add(Paragraph(titulo, H2))


def p(txt):
    add(Paragraph(txt, P))


def nota(txt):
    add(Paragraph(txt, NOTE))


# ---------------------------------------------------------------- capa -----
add(Spacer(1, 3.2 * cm))
add(Paragraph('Espectroscopia Raman ressonante,<br/>do zero ao código',
              ParagraphStyle('capa', parent=P, fontName='Helvetica-Bold',
                             fontSize=27, leading=32, alignment=0)))
add(Spacer(1, 0.5 * cm))
add(Paragraph('Um guia para quem vem da computação, construído em cima do '
              'tutorial <i>(Resonant-)Raman spectra of gas-phase water</i> '
              'do GPAW',
              ParagraphStyle('sub', parent=P, fontSize=13, leading=18,
                             textColor=INK2, alignment=0)))
add(Spacer(1, 1.2 * cm))
add(figura('fig08_espectros_2cores.png', '', largura=15 * cm))
add(Spacer(1, 0.3 * cm))
add(Paragraph('O que você vai encontrar aqui: a física do espalhamento Raman '
              'explicada em termos de derivadas e álgebra linear; cada linha '
              'dos sete scripts do tutorial comentada; um modelo de brinquedo '
              'em <font face="Courier">numpy</font> que reproduz o pipeline '
              'inteiro em milissegundos no seu notebook; e as figuras deste '
              'documento, todas geradas pelo código que acompanha o material.',
              ParagraphStyle('capa2', parent=P, fontSize=9.6, leading=14,
                             textColor=INK2)))
add(PageBreak())

# ------------------------------------------------------------- sumário -----
secao('Como ler este material')
p('Você disse que sabe o básico da área e vem da computação. Então o material '
  'está organizado em três camadas independentes — dá para ler só uma delas.')
adds(tabela([
    ['Camada', 'O que é', 'Onde está'],
    ['1. Conceitos',
     'O que é espalhamento Raman, o que é polarizabilidade, o que é um modo '
     'normal, o que significa "ressonante". Nada de DFT ainda.',
     'Capítulos 1 a 5'],
    ['2. O pipeline',
     'Como esses conceitos viram sete scripts Python: o que cada objeto do '
     'ASE/GPAW faz, o que cada parâmetro controla, e onde está o custo '
     'computacional.',
     'Capítulos 6 a 8'],
    ['3. Mão na massa',
     'Um "DFT de brinquedo" que roda no seu notebook e faz exatamente as '
     'mesmas etapas, para você mexer nos números e ver o que acontece.',
     'Capítulo 9 + pasta <font face="Courier">toy/</font>'],
], [2.6 * cm, 9.4 * cm, 4 * cm]))

sub('A pergunta que o tutorial responde')
p('<b>Dado apenas o número atômico dos átomos e onde eles estão, prever o '
  'espectro Raman que um experimental mediria — incluindo como esse espectro '
  'muda quando você troca a cor do laser.</b> Nenhum parâmetro empírico, '
  'nenhum ajuste a dados experimentais. É isso que "<i>ab initio</i>" '
  'significa.')

nota('<b>Resumo executivo em cinco linhas.</b> Uma molécula vibra em alguns '
     'modos bem definidos. Cada modo deforma a nuvem eletrônica de um jeito, '
     'e portanto muda o quanto a molécula é "esticável" por um campo elétrico '
     '(a polarizabilidade <i>α</i>). A luz do laser é um campo elétrico '
     'oscilante: se <i>α</i> muda quando a molécula vibra, parte da luz sai '
     'espalhada com a energia trocada com a vibração. O espectro Raman é o '
     'gráfico dessa troca. Calcular tudo isso é, no fundo, calcular derivadas '
     'numéricas de <i>α</i> em relação às posições dos átomos.')

# =======================================================================
secao('1. O fenômeno: o que o laser faz com a molécula')
p('Você joga um feixe monocromático (um laser) numa amostra. A esmagadora '
  'maioria dos fótons volta com exatamente a mesma energia — isso é o '
  'espalhamento <b>Rayleigh</b>, elástico e inútil para nós. Mas cerca de '
  '1 em 10<super>6</super> a 10<super>8</super> fótons volta com energia '
  '<i>diferente</i>: ele deixou (ou pegou) um quantum de energia vibracional '
  'da molécula.')
add(figura('fig02_niveis.png',
           '<b>Figura 1.</b> Os processos. O "estado virtual" da figura não é '
           'um estado real da molécula — é uma ficção contábil que representa '
           'a soma sobre todos os estados eletrônicos reais. Quando a energia '
           'do laser chega perto de um estado <i>real</i> (à direita), essa '
           'soma é dominada por um único termo e o sinal explode: é o Raman '
           '<i>ressonante</i>.'))
adds(bullets([
    '<b>Stokes</b>: o fóton perde energia, a molécula ganha um quantum '
    'vibracional. É o sinal que se mede normalmente.',
    '<b>anti-Stokes</b>: o fóton ganha energia de uma molécula que já estava '
    'vibrando. Mais fraco, porque poucas moléculas estão excitadas (Boltzmann).',
    '<b>Ressonante</b>: o laser tem energia próxima de uma excitação '
    'eletrônica real. Ganho de 10<super>3</super> a 10<super>6</super> vezes, '
    'e — o mais interessante — <i>seletivo</i>: só os modos ligados àquela '
    'excitação são amplificados.',
]))
add(Spacer(1, 6))
p('O eixo x de um espectro Raman não é a energia do fóton espalhado, e sim a '
  '<b>diferença</b> entre o fóton que entrou e o que saiu, em número de onda '
  '(cm<super>-1</super>). Essa diferença é uma propriedade da molécula, não '
  'do laser — trocar o laser desloca o pico absoluto, mas não o '
  'deslocamento Raman. O que a troca de laser muda são as <i>alturas</i> '
  'relativas dos picos. Esse é, literalmente, o ponto da última figura do '
  'tutorial do GPAW.')

nota('<b>Unidade:</b> cm<super>-1</super> ("número de onda") é energia '
     'disfarçada. 1 eV = 8065.5 cm<super>-1</super>. Os modos da água ficam '
     'em 1600–3800 cm<super>-1</super>, isto é, 0.2–0.47 eV. Já as energias '
     'de laser aparecem em eV (2.41 eV = 514 nm, o verde do laser de argônio).')

# =======================================================================
secao('2. A grandeza central: polarizabilidade')
p('Ligue um campo elétrico <b>E</b> numa molécula. A nuvem eletrônica '
  'desloca-se em relação aos núcleos e a molécula adquire um dipolo induzido:')
add(eq(r'\vec{\mu}_{\rm ind} = \alpha\, \vec{E}'))
p('<b>α não é um número, é uma matriz 3×3.</b> Empurrar a nuvem eletrônica '
  'ao longo de x pode produzir um dipolo com componente em z, porque a '
  'molécula tem uma forma. É um tensor simétrico — em código, um '
  '<font face="Courier">array (3, 3)</font>, e é exatamente isso que a '
  'função <font face="Courier">static_polarizability(atoms)</font> do GPAW '
  'devolve.')
p('Como se mede α num computador? Do jeito mais direto possível: liga-se um '
  'campo pequeno em cada direção, calcula-se o dipolo resultante, e '
  'divide-se. <b>Diferenças finitas outra vez</b> — agora no campo elétrico '
  'em vez das coordenadas. É por isso que o script 3 do tutorial precisa de '
  'vários cálculos autoconsistentes por geometria.')

sub('E a luz? α depende da frequência')
p('Um campo <i>estático</i> dá a polarizabilidade estática α(0). Mas a luz é '
  'um campo oscilante, e a nuvem eletrônica tem inércia e ressonâncias '
  'próprias — exatamente como um oscilador forçado. A resposta correta é '
  'dependente da frequência, e a expressão vem da soma de '
  '<b>Kramers–Heisenberg</b> sobre todos os estados excitados <i>n</i> da '
  'molécula:')
add(eq(r'\alpha_{ij}(\omega) \;=\; \sum_{n}\;'
       r'\frac{2\,E_n\, \mu_i^{(n)} \mu_j^{(n)}}'
       r'{E_n^{2} - (\hbar\omega)^{2} - i\,\hbar\omega\,\gamma}'))
adds(bullets([
    '<b>E<sub>n</sub></b>: energia da excitação eletrônica <i>n</i> '
    '(no tutorial: o que o LrTDDFT calcula).',
    '<b>μ<super>(n)</super></b>: o dipolo de transição — o quanto a luz '
    '"consegue" provocar aquela excitação.',
    '<b>γ</b>: largura/amortecimento. Sem ele, α diverge quando '
    '<i>E</i><sub>laser</sub> = E<sub>n</sub>. No tutorial é o argumento '
    '<font face="Courier">gamma=0.2</font> (eV). Fisicamente é o tempo de '
    'vida finito do estado excitado; numericamente, é o que impede uma '
    'divisão por zero.',
]))
p('Olhe o denominador: quando <i>E</i><sub>laser</sub> se aproxima de E<sub>n</sub>, aquele termo '
  'domina a soma inteira. <b>Toda a física do Raman ressonante está nesse '
  'denominador.</b> Para <i>E</i><sub>laser</sub> muito pequeno comparado a todos os '
  'E<sub>n</sub>, a soma vira um número real independente de ω: recuperamos '
  'a polarizabilidade estática, e o caso "Raman normal".')

# =======================================================================
secao('3. Vibrações: de uma superfície de energia a modos normais')
p('Uma molécula com N átomos tem 3N coordenadas. A energia eletrônica total '
  'é uma função dessas 3N coordenadas — a <b>superfície de energia potencial</b> '
  '(PES). Para a computação, é só uma função escalar caríssima de avaliar: '
  'cada chamada é um cálculo DFT autoconsistente.')
p('Perto de um mínimo, expandimos em Taylor. O termo linear é zero (é um '
  'mínimo — e é para isso que serve o relaxamento com '
  '<font face="Courier">fmax=0.01</font>), então o primeiro termo que '
  'importa é o quadrático:')
add(eq(r'E(\vec{x}) \approx E_0 + \frac{1}{2}\sum_{ij} H_{ij}\,'
       r'\Delta x_i \Delta x_j, \qquad '
       r'H_{ij} = \frac{\partial^2 E}{\partial x_i \partial x_j}'))
p('<b>H é a hessiana</b> — 3N×3N. Nada mais que a matriz de derivadas '
  'segundas que você já viu em otimização. A diferença é que aqui não temos '
  'derivada analítica: obtém-se por diferenças finitas das <i>forças</i> '
  '(que o DFT fornece diretamente, e que já são as derivadas primeiras). '
  'Desloca-se cada coordenada em ±δ e mede-se como a força muda:')
add(eq(r'H_{ij} \;\approx\; -\,\frac{F_j(x_i + \delta) - F_j(x_i - \delta)}'
       r'{2\delta}'))
p('Custo: <b>6N + 1</b> cálculos de estrutura eletrônica. Para a água, '
  'N = 3, portanto 19 cálculos. É exatamente o que '
  '<font face="Courier">Infrared(atoms).run()</font> faz — e é por isso que '
  'ele escreve um arquivo por deslocamento: serve de cache, para você poder '
  'matar o processo e retomar.')
add(figura('fig04_diferencas_finitas.png',
           '<b>Figura 2.</b> À esquerda: a aproximação harmônica é o ajuste '
           'de uma parábola ao fundo do poço; a frequência sai da curvatura. '
           'À direita: por que δ = 0.01 Å. Passo muito pequeno amplifica o '
           'ruído numérico da força (~1/δ); passo muito grande sai da região '
           'harmônica (~δ²). Se a força tiver erro grande, a curva preta sobe '
           'inteira e <i>nenhum</i> δ salva o cálculo — daí o rigor do '
           'tutorial com <font face="Courier">h=0.20</font> e '
           '<font face="Courier">fmax=0.01</font>.'))

sub('Modos normais = um problema de autovalor')
p('Átomos diferentes têm massas diferentes, então a equação do movimento é '
  'um problema de autovalor <i>generalizado</i>, H w = ω² M w. O truque '
  'padrão é ponderar pela massa e transformá-lo num autovalor simétrico '
  'comum:')
add(eq(r'\tilde{H}_{ij} = \frac{H_{ij}}{\sqrt{m_i m_j}}'
       r'\quad\Longrightarrow\quad \tilde{H}\,w = \omega^2 w'))
p('Ou seja: <font face="Courier">numpy.linalg.eigh</font>. Os '
  '<b>autovalores</b> dão as frequências (ω = √λ); os <b>autovetores</b> são '
  'os modos normais — o "desenho" do movimento coletivo. Uma molécula não '
  'linear tem 3N − 6 modos reais; os 6 restantes são translações e rotações '
  'do corpo todo, que não custam energia e deveriam dar frequência zero.')
add(figura('fig03_modos.png',
           '<b>Figura 3.</b> Os três modos da água, desenhados a partir dos '
           'autovetores calculados pelo modelo de brinquedo deste material. '
           'As frequências entre parênteses são as que o tutorial do GPAW '
           'publica com DFT/PBE de verdade.'))

nota('<b>Aquelas frequências imaginárias na saída do tutorial não são um '
     'bug.</b> A tabela do tutorial mostra 223.0i, 195.1i, 167.0i, 157.4i, '
     '132.5i e depois 239.9 cm<super>-1</super>. São as 6 translações e '
     'rotações, que deveriam dar 0. O que aparece é <i>ruído numérico</i>: a '
     'grade real do GPAW não é invariante por translação (o famoso efeito '
     '"egg-box"), então mover a molécula pela caixa muda a energia um '
     'pouquinho. Um autovalor ligeiramente negativo vira uma raiz quadrada '
     'de número negativo, e o ASE imprime com um "i". Por isso o tutorial '
     'diz, duas vezes: <i>"only the last three vibrations are meaningful"</i>.')

# =======================================================================
secao('4. A regra de seleção: por que IR e Raman veem coisas diferentes')
p('Um modo só aparece num espectro se ele <b>modula</b> a grandeza que a luz '
  'enxerga. São duas grandezas diferentes, e portanto duas regras:')
adds(tabela([
    ['Técnica', 'O que a luz acopla', 'Modo é ativo quando'],
    ['Infravermelho (IR)',
     'o dipolo permanente <b>μ</b> da molécula',
     'd<b>μ</b>/dQ ≠ 0 — a vibração muda a separação de cargas'],
    ['Raman',
     'a polarizabilidade <b>α</b>',
     'd<b>α</b>/dQ ≠ 0 — a vibração muda a "esticabilidade" da nuvem'],
], [3.6 * cm, 5.4 * cm, 7 * cm]))
p('Q é a <b>coordenada normal</b> do modo: um único número que mede o quanto '
  'a molécula avançou ao longo daquele padrão de movimento. Deslocar a '
  'molécula ao longo de Q e observar α é exatamente o que o código faz.')
add(figura('fig06_dalpha_dq.png',
           '<b>Figura 4.</b> A regra de seleção do Raman é literalmente uma '
           'inclinação. À esquerda, a parte isotrópica de α: o estiramento '
           'simétrico tem inclinação enorme (as duas ligações esticam juntas, '
           'a molécula inteira "incha"), a tesoura quase nada, e o '
           'antissimétrico <i>exatamente zero</i> — por simetria, esticar uma '
           'ligação e encolher a outra deixa o volume médio inalterado. À '
           'direita, a parte anisotrópica: é por ela que o modo antissimétrico '
           'aparece no espectro.'))
p('A intensidade não é só |dα/dQ|²: no gás as moléculas estão giradas ao '
  'acaso, e o que sobrevive à média sobre orientações são dois invariantes do '
  'tensor — o traço (isotrópico) e a anisotropia:')
add(eq(r"I_k \;\propto\; 45\,|\bar{\alpha}'_k|^{2} + 7\,|\gamma'_k|^{2},"
       r"\qquad \bar{\alpha}' = \frac{1}{3}\,\mathrm{tr}\left("
       r"\frac{d\alpha}{dQ_k}\right)"))
p('Os fatores 45 e 7 saem da média sobre as orientações de um tensor de '
  'posto 2; eles não são ajustáveis.')
add(figura('fig05_ir_vs_raman.png',
           '<b>Figura 5.</b> Os mesmos três modos, três colunas de números — '
           'todos reproduzidos exatamente das tabelas publicadas no tutorial. '
           'A tesoura em 1602 cm<super>-1</super> é a <i>mais forte</i> no IR '
           'e a <i>mais fraca</i> no Raman estático. Regras de seleção '
           'diferentes; é por isso que as duas técnicas são complementares no '
           'laboratório.'))
p('Repare também na diferença entre a segunda e a terceira colunas: as duas '
  'são "Raman em frequência zero", mas uma vem de campo elétrico finito e a '
  'outra da soma sobre excitações do LrTDDFT. A discrepância (sobretudo na '
  'tesoura: 0.87 contra 43.33) mede quanto a soma sobre estados foi '
  'truncada em <font face="Courier">energy_range=17</font> eV e quanto a '
  'malha mais grossa (h = 0.25) custou. <b>É um diagnóstico útil, não um '
  'erro:</b> se as duas colunas divergem muito, aumente '
  '<font face="Courier">energy_range</font>.')

# =======================================================================
secao('5. Raman ressonante e a aproximação de Placzek')
p('Junte as duas peças. A amplitude de espalhamento Raman do modo k para um '
  'laser de energia <i>E</i><sub>laser</sub> é a derivada da polarizabilidade <i>dependente da '
  'frequência</i>:')
add(eq(r'\left.\frac{\partial \alpha_{ij}(\omega)}{\partial Q_k}\right|_{0}'
       r'\qquad\Longrightarrow\qquad I_k(\omega)'))
p('Essa é a <b>aproximação de Placzek</b>, e é o que o tutorial usa. Ela vale '
  'quando a vibração é lenta comparada à resposta eletrônica — a molécula '
  '"congela" numa geometria enquanto a nuvem responde ao campo. A alternativa '
  'exata é somar sobre estados vibracionais do estado excitado '
  '(Kramers–Heisenberg completo), que é muito mais caro; o artigo de Walter '
  'e Moseler citado no tutorial é exatamente sobre quando Placzek basta e '
  'quando não basta.')
p('Agora, por que a ressonância é <i>seletiva</i>? Derivando a soma de '
  'Kramers–Heisenberg em relação a Q<sub>k</sub>, um dos termos que aparece é:')
add(eq(r'\frac{\partial \alpha}{\partial Q_k} \;\sim\;'
       r'\frac{\partial \mu^{(n)}}{\partial Q_k} \;+\;'
       r'\frac{\partial E_n}{\partial Q_k}\,\cdot\,'
       r'\frac{2E_n}{\left[E_n^2-(\hbar\omega)^2\right]}'))
p('<font size="8.5" color="#52514e">O primeiro termo diz "a vibração muda o '
  'dipolo de transição"; o segundo diz "a vibração muda a energia da '
  'excitação" — e só este segundo tem o denominador que fica pequeno na '
  'ressonância.</font>')
p('O segundo termo tem o denominador pequeno <i>e</i> o fator '
  '∂E<sub>n</sub>/∂Q<sub>k</sub>. Traduzindo: <b>o modo é amplificado na '
  'proporção em que ele desloca a energia daquele estado excitado</b> — '
  'ou, em linguagem química, na proporção em que a geometria do estado '
  'excitado difere da do fundamental ao longo daquele modo. Modos que o '
  'estado excitado "não sente" não são amplificados, por mais intensos que '
  'sejam fora de ressonância.')
add(figura('fig07_ressonancia.png',
           '<b>Figura 6.</b> Intensidade contra energia do laser, em escala '
           'logarítmica (modelo de brinquedo, com estados excitados em 7.45, '
           '9.2 e 9.93 eV). Fora de ressonância, tudo é praticamente '
           'constante — é o regime "Raman normal", onde a aproximação '
           'estática basta. Perto de uma excitação, o estiramento simétrico '
           'ganha <i>três ordens de grandeza</i> enquanto os outros dois mal '
           'se mexem. Essa seletividade é a razão de existir da técnica: com '
           'o laser certo, você ilumina um pedaço específico de uma molécula '
           'grande.'))
nota('<b>Por que isso é útil na prática.</b> Numa proteína com milhares de '
     'átomos, sintonizar o laser na absorção do grupo heme faz aparecer '
     'praticamente só as vibrações do heme. O resto da proteína some do '
     'espectro. Você ganhou um microscópio químico sintonizável — e é por '
     'isso que vale a pena pagar o custo computacional do LrTDDFT em cada '
     'deslocamento.')

# =======================================================================
secao('6. Do resultado ao espectro: alargamento')
p('O cálculo devolve uma lista de pares (frequência, intensidade): linhas '
  'infinitamente finas. O experimento mede picos com largura, por várias '
  'razões físicas (tempo de vida, estrutura rotacional, temperatura) e '
  'instrumentais. A ponte é convoluir cada linha com uma lorentziana:')
add(eq(r'S(\tilde{\nu}) = \sum_k I_k \,'
       r'\frac{(\Gamma/2)^2}{(\tilde{\nu}-\tilde{\nu}_k)^2 + (\Gamma/2)^2}'))
p('É o que <font face="Courier">pz.get_spectrum(omega, gamma, start, end, '
  'type=\'Lorentzian\')</font> faz. <b>Γ aqui é cosmético</b> — escolhido para '
  'a figura ficar comparável ao experimento, não calculado. Não confunda com '
  'o γ da soma de Kramers–Heisenberg, que é físico e entra <i>dentro</i> do '
  'cálculo da intensidade; infelizmente os dois se chamam '
  '"<font face="Courier">gamma</font>" em contextos vizinhos do código.')
add(figura('fig09_alargamento.png',
           '<b>Figura 7.</b> A saída crua do cálculo são os palitos. O '
           'espectro é o que você desenha por cima deles.'))

# =======================================================================
add(PageBreak())
secao('7. O pipeline: como isso vira sete scripts')
add(figura('fig01_pipeline.png',
           '<b>Figura 8.</b> O fluxo completo do tutorial e a divisão de '
           'trabalho entre as etapas.'))
p('A observação mais importante de engenharia no tutorial inteiro é esta: '
  '<b>frequências e intensidades têm exigências de precisão diferentes</b>, '
  'e por isso são calculadas com malhas diferentes e depois combinadas. '
  'Frequência vem da segunda derivada da energia — precisão alta, malha fina '
  '(h = 0.20). Intensidade vem de uma razão entre grandezas grandes — '
  'tolerante, malha grossa (h = 0.25), que é o que torna as 19 rodadas de '
  'TDDFT viáveis. No script 6 isso aparece literalmente:')
add(codigo("""
pz = Placzek(atoms, LrTDDFT,
             name='ir',                 # FREQUENCIAS: vem da etapa 1 (h=0.20)
             exname='rraman_erange17')  # INTENSIDADES: vem da etapa 5 (h=0.25)
"""))

sub('Os parâmetros que realmente importam')
adds(tabela([
    ['Parâmetro', 'Onde', 'O que controla / por que esse valor'],
    ['<font face="Courier">h=0.20</font> / '
     '<font face="Courier">h=0.25</font>',
     'GPAW',
     'Espaçamento da grade real, em Å. É o "tamanho do pixel" da função de '
     'onda. Menor = mais preciso e mais caro (custo ~ h<super>-3</super>). '
     'Fino para forças, grosso para excitações.'],
    ['<font face="Courier">fmax=0.01</font>', 'FIRE',
     'Critério de parada do relaxamento, em eV/Å. Apertado porque o termo '
     'linear da expansão de Taylor precisa mesmo ser zero.'],
    ['<font face="Courier">adjust_cell(atoms, 4, h=h)</font>', 'GPAW',
     'Põe 4 Å de vácuo em volta. Molécula isolada em grade real precisa de '
     'caixa; vácuo de menos faz a função de onda bater na parede.'],
    ['<font face="Courier">FermiDirac(width=0.1)</font>', 'GPAW',
     'Suaviza as ocupações eletrônicas. Numa molécula não tem significado '
     'físico — é um lubrificante numérico para o SCF convergir.'],
    ['<font face="Courier">symmetry={\'point_group\': False}</font>', 'GPAW',
     '<b>Crítico.</b> Ao deslocar um átomo você quebra a simetria. Se o '
     'código insistir em usar a simetria do equilíbrio, ele "conserta" o '
     'deslocamento e as forças saem erradas. Aparece em todos os scripts de '
     'deslocamento.'],
    ['<font face="Courier">nbands=50</font>', 'GPAW (etapa 5)',
     'Uma excitação é um elétron pulando de um orbital ocupado para um '
     'vazio — é preciso <i>ter</i> orbitais vazios calculados. A água tem 4 '
     'orbitais ocupados; 50 bandas dão espaço de sobra.'],
    ['<font face="Courier">convergence={\'bands\': -10}</font>', 'GPAW',
     'Converge todas as bandas menos as 10 de cima. As últimas bandas de um '
     'diagonalizador iterativo são sempre lixo; exigir convergência delas '
     'trava o cálculo.'],
    ['<font face="Courier">energy_range=17</font>', 'LrTDDFT',
     'Teto, em eV, das excitações incluídas. É o principal botão de '
     'custo × qualidade da etapa mais cara. Baixo demais trunca a soma de '
     'Kramers–Heisenberg e estraga α.'],
    ['<font face="Courier">eps=0.4</font>', 'LrTDDFT',
     'Descarta pares ocupado→vazio com peso menor que isso. Poda da matriz '
     'de Casida.'],
    ['<font face="Courier">gamma=0.2</font>', 'Placzek',
     'O amortecimento da soma de Kramers–Heisenberg, em eV. Evita a '
     'divergência exatamente na ressonância.'],
    ['<font face="Courier">eigensolver=\'cg\'</font>', 'GPAW',
     'Gradiente conjugado: mais robusto que o padrão quando há muitas bandas '
     'vazias.'],
], [4.1 * cm, 2.4 * cm, 9.5 * cm]))

nota('<b>Sobre o custo.</b> A etapa 1 faz 19 cálculos DFT. A etapa 5 faz 19 '
     'cálculos DFT <i>mais</i> 19 resoluções do problema de resposta linear, '
     'cada uma envolvendo uma matriz cujo tamanho é (n<sub>ocupados</sub> × '
     'n<sub>vazios</sub>)². É por isso que o tutorial chama essa etapa de '
     '"the most time consuming part" e baixa a malha para h = 0.25. Para uma '
     'molécula de 30 átomos, o mesmo pipeline vira trabalho de cluster.')

# =======================================================================
add(PageBreak())
secao('8. Os scripts, um a um')
p('Todos os sete estão na pasta <font face="Courier">scripts_gpaw/</font> '
  'deste material, com comentários linha a linha em português. Aqui vai o '
  'mapa e o que olhar em cada um.')

sub('8.1 — Relaxar e obter as vibrações')
p('Duas coisas num script só: primeiro achar o mínimo da PES, depois fazer '
  'os deslocamentos finitos em volta dele. A troca de calculadora no meio '
  '(<font face="Courier">calc.new(symmetry=...)</font>) é o detalhe fácil de '
  'passar batido e que arruína o resultado se esquecido.')
add(codigo("""
h = 0.20
atoms = molecule('H2O')            # geometria inicial tabelada do ASE
adjust_cell(atoms, 4, h=h)         # 4 A de vacuo em volta

calc = GPAW(mode='fd', xc='PBE', h=h, occupations=FermiDirac(width=0.1))
atoms.calc = calc
dyn = optimize.FIRE(atoms)
dyn.run(fmax=0.01)                 # <- o minimo tem que ser um minimo mesmo
atoms.write('relaxed.traj')        # todo o resto parte deste arquivo

atoms.calc = calc.new(symmetry={'point_group': False})
ir = Infrared(atoms, name='ir')
ir.run()                           # 6N+1 = 19 calculos, um arquivo cada
""", 'scripts_gpaw/01_relax_ir.py'))
p('<font face="Courier">mode=\'fd\'</font> = <i>finite difference</i>: as '
  'funções de onda vivem numa grade real (o GPAW também tem base de ondas '
  'planas e LCAO). <font face="Courier">name=\'ir\'</font> nomeia o diretório '
  'de cache; rodar de novo aproveita o que já existe, o que na prática é '
  'essencial — esses cálculos caem no meio do caminho.')

sub('8.2 — Ler o cache e imprimir a tabela')
p('Barato: não roda DFT nenhum, só lê os arquivos da etapa anterior. A saída '
  'publicada no tutorial é:')
add(codigo("""
 Mode    Frequency        Intensity
  #    meV     cm^-1   (D/A)^2 amu^-1
-------------------------------------
  0   27.6i    223.0i     0.0190     <- translacoes e rotacoes:
  1   24.2i    195.1i     0.5695        ruido numerico, ignore
  2   20.7i    167.0i     4.5901
  3   19.5i    157.4i     0.1126
  4   16.4i    132.5i     0.0030
  5   29.7     239.9      1.8388
  6  198.7    1602.7      1.6509     <- tesoura            (H-O-H fecha/abre)
  7  461.5    3722.0      0.0679     <- estiramento simetrico
  8  474.3    3825.4      1.2355     <- estiramento antissimetrico
-------------------------------------
Zero-point energy: 0.582 eV
Maximum force on atom in `equilibrium`: 0.0094 eV/A
"""))
p('Confira sempre a última linha: a força residual no equilíbrio '
  '(0.0094 eV/Å) tem que estar abaixo do '
  '<font face="Courier">fmax</font> que você pediu. Os valores '
  'experimentais da água em fase gasosa são 1595, 3657 e 3756 '
  'cm<super>-1</super>; o erro de 2 % aqui é o erro típico de PBE harmônico, '
  'não um bug. A energia de ponto zero (0.582 eV) é a soma de metade de cada '
  'quantum vibracional: a molécula vibra mesmo a 0 K.')

sub('8.3 — Raman estático')
add(codigo("""
class Polarizability:
    def __call__(self, atoms):
        return static_polarizability(atoms)      # devolve o tensor 3x3

ram = StaticRamanCalculator(atoms, Polarizability, name='static_raman')
ram.run()        # para cada deslocamento: um alpha completo
ram.summary()
""", 'scripts_gpaw/03_raman_estatico.py'))
p('Repare no padrão: o ASE não quer o tensor, quer um <i>callable</i> que '
  'sabe produzir o tensor a partir de uma geometria. É injeção de '
  'dependência clássica — o mesmo <font face="Courier">'
  'StaticRamanCalculator</font> serve para qualquer código de estrutura '
  'eletrônica, desde que você forneça o adaptador. A mesma ideia aparece na '
  'etapa 5, onde o segundo argumento é a <i>classe</i> '
  '<font face="Courier">LrTDDFT</font>.')

sub('8.4 e 8.5 — Raman ressonante com LrTDDFT')
add(codigo("""
atoms.calc = GPAW(mode='fd', xc=xc, h=0.25, nbands=50,
                  occupations=FermiDirac(width=0.1),
                  eigensolver='cg', symmetry={'point_group': False},
                  convergence={'eigenstates': 1.e-5, 'bands': -10})
atoms.get_potential_energy()

erange = 17
rr = ResonantRamanCalculator(
    atoms, LrTDDFT, name='rraman_erange17', exname='rraman_erange17',
    exkwargs={'restrict': {'energy_range': erange, 'eps': 0.4}})
rr.run()          # 19 geometrias x (DFT + resposta linear)
""", 'scripts_gpaw/05_rraman_lrtddft.py'))
p('<b>LrTDDFT</b> = <i>linear response TDDFT</i>, na formulação de Casida. '
  'Em uma frase: monte a matriz de todos os pares (orbital ocupado → orbital '
  'vazio), some as correções de Coulomb e de troca-correlação, diagonalize; '
  'os autovalores são as energias de excitação e os autovetores dizem quais '
  'pares compõem cada excitação. Em código, é outra '
  '<font face="Courier">eigh</font> — só que a matriz tem dimensão '
  'n<sub>ocupados</sub> × n<sub>vazios</sub>, e é ela que '
  '<font face="Courier">energy_range</font> e '
  '<font face="Courier">eps</font> podam.')

sub('8.6 e 8.7 — Intensidades e espectro')
add(codigo("""
pz = Placzek(atoms, LrTDDFT, name='ir', exname='rraman_erange17')

for i, omega in enumerate([2.41, 8]):            # energias do foton, em eV
    x, y = pz.get_spectrum(omega, gamma=0.2,
                           start=1000, end=4000, type='Lorentzian')
    plt.plot(x, y)
""", 'scripts_gpaw/07_rraman_espectro.py'))
p('2.41 eV são 514 nm, o laser verde de argônio, um clássico de laboratório: '
  'bem longe das excitações da água, regime não ressonante. 8 eV são 155 nm, '
  'UV de vácuo, já dentro da região de absorção da água — regime ressonante. '
  'O contraste entre os dois painéis é a mensagem final do tutorial.')
p('A tabela do Placzek em ω = 0 publicada no tutorial (43.33 / 154.76 / 57.14 '
  'para tesoura / simétrico / antissimétrico) deve ser comparada com a do '
  'Raman estático de campo finito (0.87 / 112.74 / 27.21). Mesma física, '
  'dois caminhos numéricos; a diferença mede o truncamento.')

# =======================================================================
add(PageBreak())
secao('9. Mão na massa: o modelo de brinquedo')
p('O tutorial real precisa de GPAW compilado, libxc, setups PAW e algumas '
  'horas de CPU. Para aprender o <i>algoritmo</i>, isso é um obstáculo '
  'desnecessário. Na pasta <font face="Courier">toy/</font> há uma versão '
  'que roda em menos de um segundo e faz exatamente as mesmas etapas, '
  'trocando o DFT por duas funções analíticas.')
adds(tabela([
    ['O que o tutorial usa', 'O que o brinquedo usa', 'O que fica igual'],
    ['GPAW: energia e forças por DFT',
     'Campo de força harmônico (2 molas + 1 mola angular)',
     'Hessiana por diferenças finitas, ponderação por massa, '
     '<font face="Courier">eigh</font>'],
    ['<font face="Courier">static_polarizability</font>: campo elétrico finito',
     'α(geometria) analítico, soma de polarizabilidades de ligação',
     'dα/dQ por diferenças finitas, invariantes, intensidades'],
    ['LrTDDFT: excitações em cada deslocamento',
     'Três estados excitados de brinquedo, com E<sub>n</sub> dependendo do '
     'comprimento das ligações',
     'A soma de Kramers–Heisenberg e todo o efeito ressonante'],
], [4.8 * cm, 5.6 * cm, 5.6 * cm]))
add(codigo("""
cd raman_agua/toy
../../.venv/bin/python pipeline_raman.py
""", 'terminal'))
p('A saída reproduz a estrutura da tabela do tutorial:')
add(codigo("""
 modo   freq [cm^-1]    IR (u.a.)   Raman est.   Raman 8.0 eV
--------------------------------------------------------------------
  6      1602.1         0.219         9.28           8.92
  7      3714.0         0.156        25.47         176.58
  8      3849.1         0.245        17.41          16.36

 laser [eV] |  modos:    1602     3714     3849   (cm^-1)
    0.00    |              9.3     25.5     17.4
    2.41    |              9.3     25.8     17.4
    7.00    |              8.7    289.4     18.0
    7.45    |             38.2  61163.5     17.3      <- em cima da excitacao
    8.00    |              8.9    176.6     16.4
"""))
p('Frequências de 1602 / 3714 / 3849 cm<super>-1</super> contra 1602.7 / '
  '3722.0 / 3825.4 do tutorial — as constantes de mola foram ajustadas para '
  'isso, então não é uma previsão, é uma calibração. O que <b>não</b> foi '
  'ajustado e mesmo assim sai certo é a <i>ordenação</i> das intensidades '
  'Raman (simétrico &gt; antissimétrico &gt; tesoura, igual ao tutorial) e '
  'todo o comportamento ressonante. Esse é o ponto: o mecanismo não depende '
  'do backend.')

sub('O coração do código')
add(codigo("""
def hessiana(atoms, delta=0.01):
    \"\"\"H[i,j] = d^2E/dx_i dx_j, derivando as FORCAS.\"\"\"
    pos0 = atoms.get_positions()
    n = pos0.size
    H = np.zeros((n, n))
    for i in range(n):                      # 3N coordenadas
        for sinal in (+1, -1):              # x2 deslocamentos
            pos = pos0.copy().ravel()
            pos[i] += sinal * delta
            atoms.set_positions(pos.reshape(-1, 3))
            f = atoms.get_forces().ravel()  # <- aqui e' onde o DFT entraria
            H[i] -= sinal * f / (2 * delta)
    atoms.set_positions(pos0)
    return 0.5 * (H + H.T)                  # simetriza


def modos_normais(atoms, H):
    m = np.repeat(atoms.get_masses(), 3)
    W = 1.0 / np.sqrt(m)
    vals, vecs = np.linalg.eigh(H * np.outer(W, W))
    freq = np.sign(vals) * 521.47 * np.sqrt(np.abs(vals))   # -> cm^-1
    return freq, (vecs.T * W).reshape(len(vals), -1, 3)
""", 'toy/pipeline_raman.py (trecho)'))
p('São dezessete linhas. O resto do tutorial — GPAW, PAW, TDDFT — existe '
  'para que a chamada <font face="Courier">atoms.get_forces()</font> '
  'devolva números confiáveis. A estrutura do cálculo é essa aí.')

sub('Coisas para experimentar')
adds(bullets([
    'Em <font face="Courier">modelo_agua.py</font>, mude '
    '<font face="Courier">DE_DR</font> (o quanto a excitação desce quando a '
    'ligação estica) para zero e rode de novo: o ganho ressonante '
    '<i>desaparece</i>. Esse único número é a ponte entre a vibração e o '
    'estado excitado.',
    'Mude <font face="Courier">E_EX[0]</font> de 7.45 para 2.5 eV e veja o '
    'espectro em 2.41 eV mudar de figura.',
    'Aumente <font face="Courier">GAMMA_EX</font> de 0.2 para 1.0 e observe '
    'o pico de ressonância achatar — é o efeito de um estado excitado de '
    'vida curta.',
    'Em <font face="Courier">pipeline_raman.py</font>, mude '
    '<font face="Courier">DELTA</font> de 0.01 para 0.5 Å e veja as '
    'frequências errarem: você saiu da região harmônica (é a curva azul da '
    'Figura 2).',
    'Some um ruído aleatório de 10<super>-3</super> eV/Å às forças e refaça '
    'a hessiana várias vezes: as translações/rotações deixam de dar zero e '
    'você reproduz, de propósito, as frequências imaginárias do tutorial.',
]))

# =======================================================================
secao('10. Armadilhas frequentes')
adds(tabela([
    ['Sintoma', 'Causa provável'],
    ['Muitas frequências imaginárias, e grandes',
     'A geometria não está num mínimo de verdade (fmax frouxo), ou a malha é '
     'grossa demais para as forças. Se uma frequência imaginária for <i>grande</i> '
     'e corresponder a um movimento interno real, você está num ponto de sela, '
     'não num mínimo.'],
    ['Frequências mudam quando eu movo a molécula na caixa',
     'Efeito "egg-box" da grade real. Malha mais fina, ou modo LCAO/ondas '
     'planas.'],
    ['Intensidades Raman absurdas ou negativas',
     'Soma sobre estados truncada: <font face="Courier">energy_range</font> '
     'baixo demais, ou poucas <font face="Courier">nbands</font>.'],
    ['O cálculo de excitações não converge',
     'Bandas vazias mal convergidas. Use '
     '<font face="Courier">eigensolver=\'cg\'</font> e '
     '<font face="Courier">convergence={\'bands\': -10}</font>.'],
    ['Forças erradas nos deslocamentos',
     'Esqueceu <font face="Courier">symmetry={\'point_group\': False}</font>.'],
    ['Resultados não batem entre duas rodadas',
     'Cache velho na pasta <font face="Courier">ir/</font> ou '
     '<font face="Courier">rraman_erange17/</font> com parâmetros '
     'diferentes. O ASE não checa se os parâmetros mudaram: apague a pasta.'],
    ['Frequências ~2% acima do experimento',
     'Isso é esperado. DFT harmônico superestima estiramentos; comparações '
     'sérias usam fatores de escala ou cálculo anarmônico.'],
], [5.2 * cm, 10.8 * cm]))

# =======================================================================
secao('11. Glossário: computação ↔ química quântica')
adds(tabela([
    ['Termo daqui', 'O que é, em termos que você já usa'],
    ['DFT', 'Método para obter a energia de um conjunto de núcleos e elétrons '
     'resolvendo um problema autoconsistente (ponto fixo) em vez da equação '
     'de Schrödinger de muitos corpos.'],
    ['SCF', 'O laço de ponto fixo do DFT: chuta a densidade, calcula o '
     'potencial, resolve, gera nova densidade, repete até convergir.'],
    ['Funcional (PBE)', 'A "regra de negócio" aproximada que dá a energia de '
     'troca-correlação a partir da densidade. PBE é um padrão do meio-termo '
     'custo/qualidade.'],
    ['Grade real / h', 'Discretização do espaço. h é o tamanho do voxel, em Å.'],
    ['PAW / setups', 'Pseudopotenciais: substituem os elétrons de caroço, que '
     'não fazem química, por uma descrição efetiva. Menos graus de liberdade.'],
    ['Hessiana', 'Matriz de derivadas segundas. Exatamente a mesma da '
     'otimização numérica.'],
    ['Modo normal', 'Autovetor da hessiana ponderada por massa. Uma base em '
     'que o movimento desacopla.'],
    ['Coordenada normal Q', 'A coordenada escalar ao longo de um autovetor.'],
    ['Polarizabilidade α', 'Tensor 3×3 de resposta: dipolo induzido por '
     'campo unitário.'],
    ['TDDFT / resposta linear',
     'Como o sistema responde a uma perturbação pequena e oscilante. '
     'Numericamente: montar e diagonalizar a matriz de Casida.'],
    ['Força de oscilador', 'Peso adimensional de uma transição — o quanto ela '
     'contribui para a absorção.'],
    ['Aproximação de Placzek', 'Supor que a nuvem eletrônica responde '
     'instantaneamente comparada ao movimento dos núcleos. Permite escrever a '
     'intensidade como derivada de α.'],
    ['eV, Å, cm<super>-1</super>, amu',
     'As unidades da casa. 1 eV = 8065.5 cm<super>-1</super>; 1 Å = '
     '10<super>-10</super> m; amu = massa do próton, aproximadamente.'],
], [4 * cm, 12 * cm]))

# =======================================================================
secao('12. Conteúdo do material e referências')
add(codigo("""
raman_agua/
  Raman_Ressonante_Agua_Guia.pdf   <- este documento
  gerar_figuras.py                 <- gera todas as figuras
  gerar_pdf.py                     <- gera este PDF
  figuras/                         <- os PNGs (e as formulas renderizadas)
  scripts_gpaw/                    <- os 7 scripts do tutorial, comentados
      01_relax_ir.py               relaxacao + deslocamentos finitos
      02_ir_resumo.py              tabela de frequencias
      03_raman_estatico.py         polarizabilidade de campo finito
      04_raman_estatico_resumo.py  tabela do Raman estatico
      05_rraman_lrtddft.py         excitacoes LrTDDFT (etapa cara)
      06_rraman_resumo.py          intensidades para um dado laser
      07_rraman_espectro.py        a figura final
  toy/
      modelo_agua.py               campo de forca + alpha(omega) analiticos
      pipeline_raman.py            o pipeline inteiro em numpy
"""))
p('Para rodar os scripts do GPAW de verdade você precisa do GPAW instalado '
  '(<font face="Courier">pip install gpaw</font> mais libxc e os setups PAW, '
  'via <font face="Courier">gpaw install-data</font>), e de paralelismo: '
  '<font face="Courier">gpaw -P 4 python 01_relax_ir.py</font>. O modelo de '
  'brinquedo só precisa de numpy, matplotlib e ase.')
sub('Referências')
adds(bullets([
    'Tutorial original: <i>(Resonant-)Raman spectra of gas-phase water</i>, '
    'documentação do GPAW — gpaw.readthedocs.io/tutorialsexercises/'
    'vibrational/rraman/resonant_raman_water.html',
    'M. Walter e M. Moseler, <i>Ab-initio wave-length dependent Raman '
    'spectra: Placzek approximation and beyond</i>, J. Chem. Theory Comput. '
    '<b>16</b> (2020) 576–586. É a referência teórica que o tutorial cita, e '
    'onde estão as aproximações além de Placzek.',
    'D. A. Long, <i>The Raman Effect</i> (Wiley, 2002) — a referência '
    'enciclopédica sobre os invariantes de tensor e as regras de seleção.',
    'Documentação do ASE, módulos <font face="Courier">ase.vibrations</font> '
    ' e <font face="Courier">ase.vibrations.placzek</font>.',
]))
add(Spacer(1, 10))
p('<font color="#52514e" size="8">As figuras 3, 4, 6 e 7 e os números do '
  'capítulo 9 foram gerados pelo modelo de brinquedo que acompanha este '
  'material e são qualitativos. As figuras 5 e 7 (barras e palitos) e todas '
  'as tabelas de saída usam os valores exatamente como publicados no '
  'tutorial do GPAW.</font>')


# ===========================================================================
def rodape(canv, doc):
    canv.saveState()
    canv.setStrokeColor(RULE)
    canv.setLineWidth(0.5)
    canv.line(2.2 * cm, 1.6 * cm, A4[0] - 2.2 * cm, 1.6 * cm)
    canv.setFont('Helvetica', 7.5)
    canv.setFillColor(INK2)
    if doc.page > 1:
        canv.drawString(2.2 * cm, 1.15 * cm,
                        'Raman ressonante da agua — guia baseado no tutorial '
                        'do GPAW')
        canv.drawRightString(A4[0] - 2.2 * cm, 1.15 * cm, str(doc.page))
    canv.restoreState()


doc = BaseDocTemplate(SAIDA, pagesize=A4,
                      leftMargin=2.2 * cm, rightMargin=2.2 * cm,
                      topMargin=1.9 * cm, bottomMargin=2.1 * cm,
                      title='Raman ressonante da agua — guia',
                      author='material de estudo')
quadro = Frame(doc.leftMargin, doc.bottomMargin,
               doc.width, doc.height, id='n')
doc.addPageTemplates([PageTemplate(id='corpo', frames=[quadro],
                                   onPage=rodape)])
doc.build(h)
print('PDF escrito em', SAIDA)
