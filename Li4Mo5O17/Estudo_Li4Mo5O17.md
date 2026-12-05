# Estudo computacional do Li₄Mo₅O₁₇

## Objetivo e estado do trabalho

O arquivo `instrucoes.txt` pede quatro propriedades: espectros Raman e infravermelho (IR) teóricos, estrutura de bandas e HOMO/LUMO. Este documento organiza o estudo, explica os dados cristalográficos e dá um roteiro reproduzível para obter as propriedades por DFT.

**Estado atual — SCF de triagem concluído na geometria experimental.** O GPAW 26.7.0 convergiu em 10 iterações com PBE, base LCAO/DZP e apenas o ponto Γ. O [log da execução](scf.txt) registra o cálculo e o arquivo `scf.gpw` guarda o estado eletrônico. As etapas seguintes estão descritas em [Execução na VM](#4-protocolo-gpaw-em-python-e-execução-na-vm).

| Etapa | Evidência e estado |
|---|---|
| Estrutura inicial | 52 átomos, grupo espacial P -1, célula e posições do CIF |
| SCF em Γ | Concluído com energia −368,940075 eV por célula na referência do GPAW |
| Bordas em Γ | Banda ocupada a 2,660 eV e banda vazia a 5,757 eV na referência interna do cálculo. Separação de 3,097 eV |
| Relaxação | Pendente. A geometria inicial teve força máxima de 1,652 eV/Å |
| Bandas e bordas de triagem | Caminho curto de 12 pontos calculado sobre a densidade em Γ. Separação de 2,930 eV no caminho. Veja o [gráfico](triagem/bandas_12k/bandas.png) e o [resumo](triagem/bandas_12k/bandas_resumo.txt). A busca na zona de Brillouin ainda está pendente |
| Fônons, IR e Raman | Pendentes. Os scripts estão preparados para a VM, sem uma execução completa nesta sessão |

O setup PAW padrão do Mo usou 14 elétrons por átomo, o Li usou 1 e o O usou 6. A célula tem 352 elétrons de valência e 176 bandas ocupadas no cálculo sem polarização de spin. A diferença entre as duas bordas é comparável dentro do mesmo cálculo. As energias individuais têm referência interna e não estão alinhadas ao vácuo.

## 1. O que o CIF informa

| Campo | Valor | Interpretação |
|---|---:|---|
| Fórmula | Li₄Mo₅O₁₇ | Fórmula da unidade química |
| Sistema cristalino | triclínico | Três comprimentos e três ângulos independentes |
| Grupo espacial | P -1 (nº 2) | Grupo centrosimétrico mais simples; operações identidade e inversão |
| a, b, c | 6,7775; 9,461; 10,802 Å | Vetores da célula convencional |
| α, β, γ | 73,16°; 88,98°; 69,760° | Ângulos entre vetores cristalográficos |
| Volume | 619,38 Å³ | Volume da célula |
| Z | 2 | Duas fórmulas Li₄Mo₅O₁₇ por célula |
| Temperatura da difração | 300 K | Temperatura da estrutura experimental citada |
| Densidade experimental | 4,18 g cm⁻³ | Dado informado no CIF |
| Sítios assimétricos | 5 Mo + 4 Li + 17 O | Cada sítio tem multiplicidade 2; inversão gera a outra posição |
| Átomos na célula | 52 | Li₈Mo₁₀O₃₄, isto é, 2 fórmulas |

As coordenadas no CIF são **fracionárias**: (x,y,z) especifica a combinação x·a + y·b + z·c, não distâncias cartesianas. Por exemplo, (0,5; 0,5; 0,5) é o centro da célula. Em P -1, a posição inversa é (-x,-y,-z), reduzida módulo 1 para ficar entre 0 e 1. O CIF lista os cinco Mo, quatro Li e dezessete O independentes; a multiplicidade 2 produz 52 átomos.

O rótulo `Mo6+`, `Li1+`, `O2-` indica estados formais de oxidação atribuídos na estrutura. A neutralidade confere: 4(+1)+5(+6)+17(-2)=0. Isso é uma contagem iônica formal, não uma carga Bader nem a carga DFT integrada em cada átomo.

## 2. O que significa cada propriedade pedida

### 2.1 Raman e infravermelho

Uma célula com N=52 átomos tem 3N=156 graus de liberdade vibracionais no ponto Γ. Três são modos acústicos; ficam 153 modos ópticos (frequências e autovetores da matriz dinâmica). Em um cristal centrosimétrico, modos no centro da zona de Brillouin podem ser classificados como pares/inversão par ou ímpar: os pares são Raman ativos, os ímpares são IR ativos. A regra de exclusão mútua vale para modos Γ ideais; defeitos, temperatura e superfície podem relaxá-la experimentalmente.

**IR:** frequências vêm dos fônons Γ e a intensidade depende da derivada do dipolo/macroscópica polarização em relação ao modo (cargas efetivas de Born). **Raman:** além das frequências, a intensidade depende da derivada do tensor de suscetibilidade/dielectricidade em relação ao modo. Portanto, calcular somente a Hessiana fornece frequências, mas não um espectro de intensidades completo.

Um espectro teórico requer escolher temperatura, resolução/alargamento e geometria/polarização. Harmônico DFT prevê frequências de modos; anharmonicidade e temperatura podem deslocar e alargar as linhas. Modos em Γ são a aproximação usual para espectroscopia óptica de primeira ordem.

### 2.2 Bandas e “HOMO/LUMO”

Em sólidos periódicos os orbitais moleculares viram bandas Eₙ(k), com energia em função do vetor de onda k. “HOMO” e “LUMO” não são os rótulos adequados para um cristal infinito. Os equivalentes são:

- **VBM**: máximo da banda de valência ocupada;
- **CBM**: mínimo da banda de condução desocupada;
- **gap fundamental**: E(CBM)-E(VBM), que pode ser direto se ambos ocorrerem no mesmo k ou indireto se ocorrerem em k distintos.

O CIF não contém energias eletrônicas; nem ocupação formal determina o valor do gap. DFT semilocal (por exemplo PBE) costuma subestimar gaps. Um gap confiável pode exigir funcional híbrido ou GW, com custo maior. Se a disciplina exige literalmente HOMO/LUMO, explique que VBM/CBM são os conceitos correspondentes para o cristal e reporte também os pontos k onde ocorrem.

## 3. Protocolo computacional sugerido (Quantum ESPRESSO)

Esta seção é uma alternativa caso se opte pelo Quantum ESPRESSO. Ela não é necessária para quem seguirá o protocolo GPAW em Python descrito a seguir.

### 3.1 Preparação e convergência

1. Converter o CIF sem alterar os parâmetros experimentais e conferir a composição Li₈Mo₁₀O₃₄, volume e grupo espacial.
2. Escolher pseudopotenciais PAW ou ultrasoft consistentes para Li, Mo e O, todos do mesmo conjunto/repositório e compatíveis com o funcional. Para Mo, verificar se os estados semicore recomendados pelo fornecedor estão incluídos. Registre nomes, versão, funcional, valência e hash dos arquivos.
3. Fazer convergência de energia total e forças em relação à energia de corte e malha k. Um ponto de partida para esta célula grande pode ser 2×2×2 ou 3×3×3, mas isso **não é** garantia de convergência. Teste, por exemplo, cortes em sequência e malhas crescentes até que as diferenças sejam menores que a tolerância definida no relatório.
4. Relaxar posições atômicas; decida explicitamente se também relaxa a célula. A estrutura experimental a 300 K e a estrutura DFT de equilíbrio a 0 K não são idênticas. Para espectros e bandas finais, use uma geometria convergida e registre a escolha.
5. Guardar entradas, saídas completas, versões, pseudopotenciais e critérios de convergência. Essa estrutura de 52 átomos é custosa para fônons por diferenças finitas.

Exemplo de comandos (ajuste recursos, nomes de arquivos e parâmetros):

```bash
pw.x -in relax.in > relax.out
pw.x -in scf.in > scf.out
pw.x -in bands_scf.in > bands_scf.out
pw.x -in bands_nscf.in > bands_nscf.out
bands.x -in bands_pp.in > bands_pp.out
```

Em cada entrada, `ibrav=0` representa a célula triclínica usando `CELL_PARAMETERS`; posições fracionárias podem ser fornecidas com `ATOMIC_POSITIONS crystal`. Para células triclínicas, não copie uma rota de alta simetria de outro sistema: determine-a para a rede recíproca (por exemplo com SeeK-path/spglib), documente a convenção adotada e amostre o caminho. Calcule VBM/CBM em malha k densa; um gráfico apenas sobre o caminho de alta simetria pode não encontrar os extremos verdadeiros.

### 3.2 Bandas e bordas eletrônicas

Faça SCF convergido; depois calcule estados não autoconsistentes ao longo de caminho de alta simetria e em uma malha k densa. Projete estados por orbital/espécie (PDOS) para interpretar a contribuição de O, Mo e Li. Alinhe energias ao VBM (0 eV) ou a um potencial/eletrodo claramente definido. Reporte gap direto e indireto, k do VBM/CBM, funcional, pseudopotenciais e malhas. Se houver estados parcialmente ocupados, investigar convergência, magnetismo e natureza metálica antes de definir gap.

### 3.3 Fônons e IR/Raman

Para um primeiro estudo, obtenha fônons Γ por DFPT (`ph.x`, q=0) sobre a densidade convergida. Confirme que os três modos acústicos ficam próximos de zero; frequências imaginárias (valores negativos na convenção de frequência) podem indicar instabilidade estrutural ou convergência insuficiente. Ative o tratamento não analítico (NAC) e calcule cargas efetivas/dielectricidade para LO-TO splitting e intensidades IR quando aplicável.

Para Raman, a derivada do tensor dielétrico em relação aos modos pode ser calculada por perturbação apropriada ou deslocamentos finitos com cálculos de resposta dielétrica para geometrias deslocadas. Confirme suporte na versão instalada do código; Raman não é automaticamente fornecido por um cálculo de bandas nem por `ph.x` básico. Um cálculo por diferenças finitas precisa de deslocamentos ±δ para os modos/átomos relevantes e teste de convergência em δ. A célula primitiva contém 52 átomos: a Hessiana completa envolve muitas perturbações e pode demandar bastante CPU/disco.

Em seguida, classifique cada modo por simetria/inversão, associe frequências e intensidades, aplique alargamento (por exemplo Lorentziano ou Gaussiano, com largura explicitada) e gere espectros IR e Raman em eixos separados. Não compare intensidade absoluta sem descrever unidade, normalização, temperatura e configuração experimental simulada.

## 4. Protocolo GPAW em Python e execução na VM

### 4.1 Transferência e preparação

Copie a pasta `Li4Mo5O17/` inteira ou transfira `Li4Mo5O17.cif`, os scripts `01_scf.py` a `05_raman.py` e o checkpoint `scf.gpw`. Leve também `scf.txt`, `instrucoes.txt` e este guia para consultar a origem dos resultados. Crie um ambiente Python na VM. Os exemplos abaixo partem da pasta que contém os cinco scripts, o CIF e o checkpoint. Em uma VM Linux Ubuntu ou Debian com `sudo`, instale as bibliotecas do sistema se ainda estiverem ausentes.

```bash
sudo apt update
sudo apt install build-essential python3-dev python3-venv libxc-dev libopenblas-dev openmpi-bin libopenmpi-dev
python3 -m venv .venv
source .venv/bin/activate
python -m pip install 'gpaw==26.7.0' 'ase==3.29.0' 'gpaw-data==1.2.1' matplotlib spglib
export MPLBACKEND=Agg OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
nproc
free -h
df -h .
python -c 'import gpaw, ase; print(gpaw.__version__, ase.__version__, gpaw.setup_paths)'
mpiexec -n 2 gpaw python -c 'from gpaw.mpi import world; print(world.rank, world.size)'
```

O último comando deve mostrar dois ranks com `size=2`. Se a VM já oferece GPAW com MPI, use esse ambiente e confira a versão e o número de ranks. Os exemplos usam quatro ranks como ponto de partida. O comando `python script.py` usa um processo no GPAW 26.7.0. [Instalação](https://gpaw.readthedocs.io/install.html) · [Execução paralela](https://gpaw.readthedocs.io/documentation/parallel_runs/parallel_runs.html)

### 4.2 Retome as bandas da triagem

O primeiro comando detalha o [caminho curto que já foi calculado](triagem/bandas_12k/bandas_resumo.txt). Reutiliza o estado em Γ de `scf.gpw` e calcula autovalores com densidade fixa em um caminho triclínico do ASE. Os pontos são divididos em lotes para controlar o uso de RAM. Reduza `--batch` se a memória subir demais. O gráfico sai em `triagem/bandas/bandas.png`, acompanhado da tabela de autovalores em `.npz` e do resumo. O resultado ainda depende da densidade eletrônica calculada só em Γ e da geometria inicial. Se quiser começar diretamente os cálculos de produção, vá à seção 4.3. [Método de bandas do GPAW](https://gpaw.readthedocs.io/tutorialsexercises/electronic/bandstructures/bandstructures.html)

```bash
mpiexec -n 4 gpaw python -- 02_bandas.py --scf scf.gpw \
  --npoints 48 --batch 4 --out triagem/bandas
```

### 4.3 Converja os parâmetros e relaxe a estrutura

Os comandos a seguir são pontos de partida em ondas planas PBE/PAW, mantendo o setup padrão do Mo. Primeiro compare cortes a malha fixa, depois malhas a corte fixo. Compare energia por unidade de fórmula (divida a energia da célula por 2), forças e bordas amostradas de cada rodada. Se necessário, aumente o corte ou a malha. Use a geometria experimental como entrada de todos os testes e documente a tolerância, por exemplo 1 meV/fórmula para diferenças de energia e 0,01 eV/Å para diferenças de força. Confira também a mudança nas bordas com o refinamento. Os números são alvos de triagem e podem ser apertados para os espectros.

```bash
for ecut in 400 500 600; do
  mpiexec -n 4 gpaw python -- 01_scf.py --ecut "$ecut" --kpts 2 2 2 \
    --energy-tol 1e-6 --density-tol 1e-6 --out "convergencia/pw_$ecut" || break
done
mpiexec -n 4 gpaw python -- 01_scf.py --ecut 600 --kpts 3 3 3 \
  --energy-tol 1e-6 --density-tol 1e-6 --out convergencia/pw_600_k333
cat convergencia/pw_*/scf_resumo.txt
```

Em `forcas.txt`, cada linha contém as três componentes da força de um átomo. Para comparar duas rodadas, calcule a norma da diferença por átomo e tome o maior valor. O exemplo abaixo compara 500 e 600 eV. Faça a mesma comparação entre as malhas 2×2×2 e 3×3×3 mantendo o corte escolhido.

```bash
python - <<'PY'
import numpy as np
f500 = np.loadtxt('convergencia/pw_500/forcas.txt')
f600 = np.loadtxt('convergencia/pw_600/forcas.txt')
print('Maior mudança de força (eV/Å):', np.linalg.norm(f600 - f500, axis=1).max())
PY
```

Se 600 eV e 3×3×3 forem adequados, use o comando abaixo. Ajuste os valores a partir da comparação. A primeira relaxação mantém os vetores experimentais e a simetria P -1 e move as posições com BFGS. O arquivo `relaxada.traj` é gravado ao atingir o limiar de força. Se o otimizador esgotar as iterações, leia `relax.log` e use o último quadro com `--input relax/relax.traj --out relax_continuacao` e os mesmos parâmetros. Repita a checagem de convergência na geometria relaxada.

```bash
mpiexec -n 4 gpaw python -- 01_scf.py --ecut 600 --kpts 3 3 3 \
  --energy-tol 1e-6 --density-tol 1e-6 --relax --fmax 0.01 --out relax
mpiexec -n 4 gpaw python -- 02_bandas.py --scf relax/scf.gpw \
  --npoints 120 --batch 4 --out eletronica/caminho
mpiexec -n 4 gpaw python -- 02_bandas.py --scf relax/scf.gpw \
  --mesh 4 4 4 --batch 4 --out eletronica/malha_444
mpiexec -n 4 gpaw python -- 02_bandas.py --scf relax/scf.gpw \
  --mesh 6 6 6 --batch 4 --out eletronica/malha_666
```

O caminho gera o gráfico E(k). A malha tridimensional procura o máximo da valência e o mínimo da condução, que podem estar fora do caminho. Compare os extremos e os gaps entre malhas antes de concluir se o gap é direto ou indireto. O arquivo `malha_resumo.txt` registra os pontos encontrados e o menor gap direto amostrado. Se houver sobreposição das bandas, confira ocupações e convergência antes de interpretar as bordas.

### 4.4 Fônons em Γ

O piloto executa o equilíbrio e seis deslocamentos e permite medir tempo, RAM e espaço em disco. A execução completa reaproveita o cache e chega a 312 deslocamentos mais o equilíbrio. Com supercélula 1×1×1, o deslocamento representa um padrão repetido em fase e entrega uma primeira matriz dinâmica em Γ. Confira os três modos acústicos próximos de zero e investigue modos ópticos imaginários antes de calcular espectros. Para testar a derivada numérica, repita por exemplo com `--delta 0.005` em outra pasta. Para o acoplamento Raman, também é preciso comparar a interação com imagens periódicas em supercélulas maiores. Uma supercélula 2×2×2 teria 416 átomos em cada cálculo. [Fônons no ASE](https://docs.ase-lib.org/examples_generated/03-tutorials/phonons.html) · [Deslocamentos para Raman no GPAW](https://gpaw.readthedocs.io/tutorialsexercises/vibrational/elphraman/elphraman.html)

```bash
mpiexec -n 4 gpaw python -- 03_fonons.py relax/relaxada.traj --out fonons/celula \
  --ecut 600 --kpts 3 3 3 --potenciais --piloto
mpiexec -n 4 gpaw python -- 03_fonons.py relax/relaxada.traj --out fonons/celula \
  --ecut 600 --kpts 3 3 3 --potenciais
```

`--potenciais` grava as forças e os potenciais que alimentam o Raman. Se rodar apenas fônons/IR, retire essa opção dos dois comandos e use uma pasta diferente. Para ampliar a supercélula, use `--supercell`, ajuste a malha para a nova célula e use uma pasta nova. Se interromper o ASE no meio de um deslocamento, confira se o último arquivo de cache tem zero bytes antes de retomar. Mova somente o arquivo vazio, com o processo parado. O script gera `frequencias_gamma.txt` e `fonons_gamma.npz`.

### 4.5 IR teórico

Na geometria relaxada e isolante, a fase de Berry calcula como cada deslocamento altera a polarização e produz o tensor de cargas de Born por átomo. A projeção desses tensores nos autovetores dos fônons dá a força de cada linha. A saída é um espectro transversal em Γ com média nas três direções cartesianas. Para incluir a separação longitudinal LO–TO, calcule também o tensor dielétrico eletrônico e defina a direção de propagação. A rotina de Born usa novamente 312 geometrias. Guarda as fases calculadas para permitir retomada e mantém um arquivo temporário de funções de onda por vez. Use uma pasta nova ao alterar malha, corte ou geometria. [Cargas efetivas de Born no GPAW](https://gpaw.readthedocs.io/tutorialsexercises/electronic/berry/berry_tutorial.html)

```bash
mkdir -p ir
(cd ir && mpiexec -n 4 gpaw python -- ../04_ir.py ../relax/relaxada.traj \
  ../fonons/celula/fonons_gamma.npz --ecut 600 --kpts 3 3 3)
```

Resultados esperados: `born_charges.json`, `ir_modos.txt`, `ir_espectro.txt` e `ir.png`. A malha também deve ser convergida para as cargas efetivas.

### 4.6 Raman teórico

Use os deslocamentos com potenciais da seção 4.4. A etapa `matriz` projeta as variações do potencial nos orbitais locais. A etapa `bloch` calcula os estados eletrônicos LCAO em toda a zona de Brillouin, os elementos de momento e o acoplamento por fônon. A etapa `espectro` calcula o tensor Raman por polarização e aplica largura gaussiana de 5 cm⁻¹ e fatores de Stokes a 300 K. O laser de 532 nm é um exemplo e deve ser trocado pela condição do experimento se houver uma. Para comparar intensidades, refine a malha, a quantidade de bandas vazias e a supercélula. A base DZP delimita a expansão eletrônica usada no Raman. [Raman periódico no GPAW](https://gpaw.readthedocs.io/tutorialsexercises/vibrational/elphraman/elphraman.html)

```bash
mkdir -p raman
cd raman
mpiexec -n 4 gpaw python -- ../05_raman.py matriz ../relax/relaxada.traj \
  ../fonons/celula/deslocamentos --kpts 2 2 2 --super-kpts 3 3 3 --nbands 200
python ../05_raman.py bloch ../relax/relaxada.traj \
  ../fonons/celula/deslocamentos --kpts 2 2 2 --super-kpts 3 3 3 --nbands 200
mpiexec -n 4 gpaw python -- ../05_raman.py espectro ../relax/relaxada.traj \
  ../fonons/celula/deslocamentos --kpts 2 2 2 --super-kpts 3 3 3 --nbands 200 --laser-nm 532
cd ..
```

A malha `--super-kpts` deve corresponder à dos deslocamentos. `--kpts` vale para a célula primitiva na etapa eletrônica do Raman. A matriz `gsqklnn.npy` ocupa cerca de 0,8 GB para 200 bandas, 8 pontos k e 156 modos. A projeção também grava 156 matrizes na base DZP de 772 funções por célula. Em uma supercélula 2×2×2, essas matrizes correspondem a cerca de 48 GB em representação binária real e o cache JSON pode ocupar bem mais. Mantenha `bloch` em um processo, conforme o tutorial. Refaça em uma pasta própria ao alterar a configuração. Os resultados finais incluem o tensor do termo ressonante avaliado pelo GPAW no cache `Raman_532.0nm` e as curvas em `.txt` e `.png`.

## 5. Resultados que já podem ser afirmados

- A célula cristalográfica informada é triclínica, P -1, com 52 átomos e 2 unidades de fórmula.
- A composição e os estados formais citados no CIF são eletricamente neutros.
- A simetria centrosimétrica sugere exclusão mútua entre atividade IR e Raman para modos Γ ideais.
- Em Γ, cada um dos 26 pares relacionados por inversão contribui com 3 modos pares e 3 ímpares. No total são 78 A_g permitidos por Raman e 78 A_u, dos quais 3 são translações acústicas e 75 são permitidos por IR. A contagem pressupõe que a estrutura mantenha P -1 e não prevê frequências ou intensidades.
- O CIF sozinho não determina frequências, intensidades ópticas, bandas ou gap.

O SCF forneceu a separação de 3,097 eV em Γ na estrutura inicial. No caminho curto de 12 pontos, as bordas amostradas ocorreram em k = (0,5; 0,5; 0,5), em coordenadas da célula recíproca. A diferença cai para 2,930 eV, o que mostra a influência da amostragem. Faltam refinar as bandas, localizar as bordas na zona de Brillouin e calcular as frequências e intensidades ópticas. Os parâmetros das sequências para a VM são pontos de partida. A relaxação, os fônons e os espectros ainda não foram executados de ponta a ponta.

## 6. Modelo de tabela para completar após os cálculos

### Bandas

| Funcional | Malha k SCF/NSCF | VBM (eV, k) | CBM (eV, k) | Gap indireto (eV) | Gap direto mínimo (eV) |
|---|---|---|---|---:|---:|
| preencher | preencher | preencher | preencher | preencher | preencher |

### Modos ópticos Γ

| Índice | Frequência (cm⁻¹) | Simetria/paridade | IR (intensidade) | Raman (atividade/tensor) | Atribuição visual |
|---:|---:|---|---|---|---|
| preencher | preencher | preencher | preencher | preencher | preencher |

## 7. Referências e proveniência

- Estrutura de partida: CIF `Li4Mo5O17.cif`, código ICSD 85439. O CIF cita M. Wiesmann, H. Weitzel, I. Svoboda e H. Fuess, *The crystal structure of lithiumpentamolybdate Li₄Mo₅O₁₇*, Zeitschrift für Kristallographie **212** (1997), 795–800.
- Dados estruturais são experimentais e vêm do CIF; quaisquer resultados DFT futuros devem ser identificados separadamente como calculados.
- Registrar a versão do Quantum ESPRESSO e dos pseudopotenciais usados no relatório final. A escolha do conjunto de pseudopotenciais altera custo e resultados e deve ser citada a partir da página do fornecedor.
- GPAW: documentação de [Raman em sistemas estendidos](https://gpaw.readthedocs.io/documentation/elph/raman.html), [setups PAW](https://gpaw.readthedocs.io/setups/setups.html) e [fônons no ASE](https://docs.ase-lib.org/examples_generated/03-tutorials/phonons.html). A compatibilidade e a sintaxe devem ser conferidas na versão instalada (26.7.0).
