# Estudo computacional do Li₄Mo₅O₁₇

## Objetivo e estado do trabalho

O arquivo `instrucoes.txt` pede quatro propriedades: espectros Raman e infravermelho (IR) teóricos, estrutura de bandas e HOMO/LUMO. Este documento organiza o estudo, explica os dados cristalográficos e dá um roteiro reproduzível para obter as propriedades por DFT.

**Estado atualizado:** GPAW 26.7.0 e ASE 3.29.0 estão instalados no ambiente virtual local `.venv`. Também estão presentes os setups PAW PBE necessários para Li, Mo e O (incluindo opções de Mo com 6 elétrons de valência e setup padrão). Assim, os cálculos podem ser conduzidos por scripts Python com GPAW. O GPAW implementa fônons periódicos e Raman de fônons em Γ; obter um estudo confiável ainda requer convergência, escolher cuidadosamente o setup de Mo, executar os cálculos e analisar os resultados. Nenhuma frequência, intensidade, banda ou gap numérico foi calculado ainda. Use `.venv/bin/python` para executar scripts deste projeto; o Python de sistema não tem GPAW instalado.

O protocolo Quantum ESPRESSO descrito adiante é uma alternativa, não uma dependência obrigatória. Para seguir com Python, veja a seção “Protocolo GPAW em Python”.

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

## 4. Protocolo GPAW em Python

Os scripts devem importar a estrutura com ASE e atribuir um calculador `GPAW` em modo periódico. Use o setup PBE e compare os resultados com mais de uma configuração razoável para Mo (o setup padrão e `Mo: 6` incluem diferentes números de elétrons de valência). O setup mais caro pode ser necessário para validar efeitos semicore. Cite o setup realmente usado.

Sequência recomendada: (a) validar célula e coordenadas lidas do CIF; (b) relaxar posições e, se necessário, a célula com convergência testada; (c) testar malhas k e espaçamento de grade; (d) calcular bandas em caminho de alta simetria triclinicamente adequado e encontrar VBM/CBM também numa malha densa; (e) calcular fônons em Γ; (f) obter cargas efetivas e resposta dielétrica para IR; (g) calcular Raman de fônons Γ usando a implementação periódica de acoplamento elétron-fônon do GPAW; (h) gerar espectros com alargamento explicitado.

O cálculo de Raman de sólidos do GPAW usa teoria de perturbação de terceira ordem e requer dados de acoplamento elétron-fônon; não é apenas uma chamada ao pós-processador de fônons. Consulte a documentação da versão instalada, pois as etapas e interfaces podem evoluir. Para um cristal de 52 átomos, os cálculos podem ser demorados e usar bastante memória. Primeiro execute um teste de convergência em uma configuração reduzida, sem confundir esse teste com resultado final.

Ative o ambiente correto e confirme a versão:

```bash
cd /caminho/para/dft
.venv/bin/python -c "import gpaw, ase; print(gpaw.__version__, ase.__version__)"
```

O GPAW disponível neste ambiente é a instalação do projeto em `.venv`; usar simplesmente `python`/`gpaw` pode apontar para outro ambiente. Em particular, o comando `gpaw info` deste ambiente tentou iniciar MPI e falhou por restrição de sockets do ambiente de execução. Isso não significa que o módulo Python esteja ausente; a importação direta funciona. Para executar cálculos paralelos no computador local, use o ambiente MPI configurado para essa instalação.

## 5. Resultados que já podem ser afirmados

- A célula cristalográfica informada é triclínica, P -1, com 52 átomos e 2 unidades de fórmula.
- A composição e os estados formais citados no CIF são eletricamente neutros.
- A simetria centrosimétrica sugere exclusão mútua entre atividade IR e Raman para modos Γ ideais.
- Há 153 modos ópticos em Γ antes de considerar degenerescências e modos silenciosos.
- O CIF sozinho não determina frequências, intensidades ópticas, bandas ou gap.

**Ainda não são resultados:** tabelas de frequências DFT, espectros calculados, diagrama E(k), gap numérico, VBM/CBM ou orbitais de fronteira. Para preencher essas seções é necessário executar o protocolo com um motor DFT e os pseudopotenciais escolhidos.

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
- GPAW: documentação de [Raman em sistemas estendidos](https://gpaw.readthedocs.io/documentation/elph/raman.html), [setups PAW](https://gpaw.readthedocs.io/setups/setups.html) e [fônons](https://gpaw.readthedocs.io/documentation/phonons/phonons.html). A compatibilidade e a sintaxe devem ser conferidas na versão instalada (26.7.0).
