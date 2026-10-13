# Raman ressonante da água — material de estudo

Material completo construído em cima do tutorial do GPAW
[*(Resonant-)Raman spectra of gas-phase water*](https://gpaw.readthedocs.io/tutorialsexercises/vibrational/rraman/resonant_raman_water.html).

## Comece por aqui

**[`Raman_Ressonante_Agua_Guia.pdf`](Raman_Ressonante_Agua_Guia.pdf)** — 17 páginas,
da física do espalhamento até cada parâmetro dos scripts. Feito para quem vem
da computação: tudo é traduzido para derivadas numéricas, autovalores e custo
de algoritmo.

## Rodar o modelo de brinquedo (segundos, sem GPAW)

```bash
cd toy && ../../.venv/bin/python pipeline_raman.py
```

Faz as mesmas etapas do tutorial — hessiana por diferenças finitas, modos
normais, dα/dQ, intensidades, efeito ressonante — trocando o DFT por um campo
de força analítico. Frequências: 1602 / 3714 / 3849 cm⁻¹ (tutorial com DFT
real: 1602.7 / 3722.0 / 3825.4).

Mexa em `toy/modelo_agua.py` para ver o que muda:

| Parâmetro | O que acontece se mudar |
|---|---|
| `DE_DR = 0` | o ganho ressonante **desaparece** |
| `E_EX[0] = 2.5` | o espectro em 2.41 eV vira ressonante |
| `GAMMA_EX = 1.0` | o pico de ressonância achata |
| `DELTA = 0.5` (em `pipeline_raman.py`) | as frequências erram: você saiu da região harmônica |

## Regerar figuras e PDF

```bash
../.venv/bin/python gerar_figuras.py && ../.venv/bin/python gerar_pdf.py
```

## Rodar o tutorial de verdade

Os sete scripts em `scripts_gpaw/` são os do tutorial, comentados linha a
linha. Precisam de GPAW instalado (`pip install gpaw`, libxc e
`gpaw install-data`) e de paralelismo:

```bash
cd scripts_gpaw && gpaw -P 4 python 01_relax_ir.py
```

Ordem: `01` → `02` → `03` → `04` → `05` → `06` → `07`. O passo `05`
(LrTDDFT em 19 geometrias) é o caro.

## Estrutura

```
Raman_Ressonante_Agua_Guia.pdf   o guia
gerar_figuras.py                 gera figuras/*.png
gerar_pdf.py                     monta o PDF
figuras/                         PNGs + fórmulas renderizadas
scripts_gpaw/                    os 7 scripts do tutorial, comentados
toy/modelo_agua.py               campo de força + alpha(omega) analíticos
toy/pipeline_raman.py            o pipeline inteiro em numpy
```

Dependências do que roda localmente: `numpy`, `scipy`, `matplotlib`, `ase`,
`reportlab`, `pillow` — já instalados no venv em `../.venv`.
