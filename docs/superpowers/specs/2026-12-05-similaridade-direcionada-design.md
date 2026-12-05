# Cotejo — ranqueamento por similaridade direcionada ao que já trata

Projeto: **Cotejo** (pacote `cotejo/`). Cotejar = comparar lado a lado: o
desconhecido é cotejado com o perfil de quem trata (e de quem causa) a condição.
Data: 2026-12-05
Branch: `claude/drug-prospection-pipeline-mzz4qe`
Estado: **aprovado** (plano de implementação a seguir; nada de código ainda)

---

## 1. Intenção e o porquê

Prospectar e reposicionar fármacos a partir de **listas de substâncias
desconhecidas** (produtos naturais, compostos sem bioatividade registrada),
**sem penalizar o desconhecido**.

O pipeline existente deste repo ranqueia por **evidência de alvo** (ChEMBL
medido + preditor PP4CKD). Ele é bom, mas por construção **deixa o desconhecido
de fora**: quem não tem evidência cai na faixa 3 e não ranqueia. Isso é correto
para a pergunta dele, e insuficiente para a pergunta de prospecção.

A virada deste projeto: em vez de exigir que o desconhecido *tenha* evidência,
medir nele as **mesmas características das etapas 2 e 3** (descritores
físico-químicos + as 104 colunas do ADMET-AI) e **compará-lo com o perfil
mensurável dos fármacos que já tratam** a condição declarada no `config`. O
desconhecido é julgado por *parecer-se, no perfil, com o que funciona* — e por
**não** se parecer com o que *causa* a condição.

Isto ataca a falha medida que derrubou o QED (AUC 0,384, abaixo do acaso): não
é "drogabilidade genérica", é **proximidade a quem trata esta condição
específica**, com um **contraste negativo** (quem a causa) que separa o sinal
de druglikeness pura.

### O que isto é, e o que não é

Isto ranqueia **compatibilidade de perfil farmacocinético/físico-químico**, que
é um **gerador de hipóteses para priorização** — não prova de eficácia. O
pipeline deve dizer isso em todo lugar: no README, no manifesto e nas colunas
de incerteza do `ranking.csv`.

---

## 2. Objetivos, não-objetivos, anti-objetivos

### Objetivos
- Receber `input.csv` (colunas: `nome`, `smiles`) e `config.txt` (doença,
  sintomas, alvos moleculares).
- Montar, a partir do `config`, um conjunto de **referência** `trata`/`causa`
  derivado do acervo openFDA (fonte B), com SMILES resolvidos.
- Enriquecer input e referência com as mesmas features das etapas 2/3
  (InChIKey, massa, descritores RDKit, 104 colunas ADMET-AI) → `admet.csv`.
- Ranquear cada substância de `input.csv` por **similaridade direcionada**
  (próxima de `trata`, longe de `causa`), estratégia híbrida (§5) → `ranking.csv`.
- Reportar **incerteza** honestamente: cobertura de features por composto, n da
  referência, e a confiabilidade *medida* do classificador.
- Não penalizar o desconhecido: feature ausente é imputada/ignorada, **nunca**
  empurra o composto para o fim.

### Não-objetivos
- Provar eficácia terapêutica.
- Substituir ou alterar o pipeline de evidência existente.
- Treinar um modelo grande ou exigir rede em tempo de execução do ranqueamento.
- Fazer do LLM uma peça obrigatória do núcleo.

### Anti-objetivos (fariam isto um fracasso mesmo "funcionando")
- Um ranking que, em silêncio, rebaixa compostos só porque têm poucas features
  medidas (penalizaria o desconhecido — o oposto do objetivo).
- Um juízo de LLM em texto livre dentro do núcleo do ranqueamento (quebraria a
  reprodutibilidade).
- Um classificador apresentado como confiável **sem** a confiabilidade medida
  (repetiria a armadilha do AUC 0,484 que o repo já documentou).
- Modificar o código existente do repo.

---

## 3. Restrições

- **"Não o mude":** o código existente **não é alterado**. O trabalho novo nasce
  num pacote próprio ao lado `cotejo/`, e **reaproveita** os
  módulos de química, propriedades e ADMET-AI **por importação**, como
  biblioteca. Guarda-teste: a suíte existente continua verde, intocada.
- **Reprodutibilidade:** CPU por padrão (o próprio ADMET-AI não é determinístico
  em GPU — já medido no repo); a **versão do acervo openFDA** (data da carga)
  entra no manifesto e nas chaves de repetição. Mesma entrada + mesmo acervo =
  mesma saída, bit-a-bit onde possível.
- **Sem rede em tempo de execução do ranqueamento.** A rede (ou o acervo
  baixado) é tocada só na montagem da referência, uma vez, com procedência
  gravada — mesma disciplina do `instantaneo.py`.
- **n pequeno é a norma, não a exceção.** Todo método estatístico assume
  referência pequena (às vezes < 10 por grupo) e é escolhido/regularizado para
  isso; a incerteza é reportada, não escondida.
- **Entrada CSV.** `input.csv` é CSV (o repo usa TSV; o adaptador lê CSV com
  `utf-8-sig`/`newline=""`, come BOM do Notepad, como o repo já faz para TSV).
- **ADMET-AI é requerido aqui (não opcional).** No pipeline existente o ADMET
  degrada; aqui as 104 colunas são o **núcleo** do espaço de features. Sem o
  pacote `admet_ai`/`torch`, o ranqueamento roda em **modo degradado explícito**
  (só os ~8 descritores RDKit), marcado alto no manifesto — nunca em silêncio.

---

## 4. Abordagens consideradas (para o motor de ranqueamento)

Problema: transformar "mesmas features + referência trata/causa" numa ordem.

- **1. Perfil de referência, sem treino.** Padroniza cada feature pela
  distribuição da referência e pontua *proximidade a `trata` menos proximidade
  a `causa`* (Mahalanobis regularizada ou z-score por feature). Transparente,
  explica por feature, **não superajusta** com n pequeno. *Fraco:* ignora
  correlação entre features se usarmos só z-score diagonal.
- **2. Classificador treinado `trata`-vs-`causa`.** Regressão logística /
  gradient boosting → P(trata) nos desconhecidos. É o "modelo treinado" do
  pedido original. *Fraco:* com n≈12 superajusta feio — é a família que já deu
  AUC 0,484 (azar) fora do conjunto de origem. Só honesto com CV medida.
- **3. Híbrido — ESCOLHIDA.** O **perfil (1)** é o núcleo que sempre produz
  ordem + explicação por feature; o **classificador (2)** roda ao lado como
  comparador, com a **confiabilidade medida por leave-one-out**. Se a AUC-LOO
  não supera o acaso, o pipeline **marca o classificador como não confiável
  para este `config`** e não o deixa dirigir a ordem. Reconcilia o "modelo
  treinado" pedido com o que já foi medido.

**Fonte da referência — escolhida: (B) openFDA**, derivada do `config` a cada
execução (adapta-se ao que o usuário declara). (A) lista manual, (C) ativos do
ChEMBL nos alvos e (D) sugestão por LLM ficam como **suplementos opcionais**,
nunca como núcleo. (C) usa os alvos do `config` (ver §7, questão em aberto).

---

## 5. O desenho decidido

Três etapas, cada uma publicando tabela + manifesto (mesma disciplina atômica
do repo: escreve em temporário, troca junto; falha no meio não publica nada).

### Etapa A — montar a referência (`cotejo/referencia.py`)
Entrada: `config.txt`. Saída: `referencia.csv` (+ manifesto).

1. Lê doença/sintomas do `config`. Consulta o **acervo openFDA** (reaproveita
   `mods/openfda_massa.py` e a lógica de `mods/portao/bula.py`, sem alterá-los):
   - `trata` ← termo em `indications_and_usage`;
   - `causa` ← termo em `boxed_warning`/`warnings`/`adverse_reactions`, com o
     mesmo **desconto da indicação** que a bula já aplica (um fármaco indicado
     *para* a condição não entra como `causa`).
2. Resolve **nome → SMILES** (reaproveita o caminho name→ChEMBL já existente;
   fallback opcional). Biológico/mistura/sem estrutura pequena: **anotado e
   descartado**, com contagem no manifesto. Dedup por forma parental
   (`mods/quimica.py`).
3. Grava procedência: versão/data do acervo openFDA, termos consultados,
   contagens por grupo, descartados e motivo.
4. **Cobertura:** se um grupo fica abaixo de um piso (proposta: < 5), marca
   `referencia_insuficiente` no manifesto. Comportamento: **continua** com o
   sinalizador alto (não aborta), e aceita **suplemento opcional** declarado no
   `config` (lista manual, estilo `controle.*.tsv`). *Minha decisão; confirmar.*

### Etapa B — features (`cotejo/caracteristicas.py`) → `admet.csv`
Entrada: `input.csv` + `referencia.csv`. Saída: `admet.csv` (+ manifesto).

- Calcula, para **input e referência**, as mesmas features das etapas 2/3:
  InChIKey + forma parental, massa e descritores RDKit (`mods/portao/
  propriedades.py`), e as **104 colunas do ADMET-AI** (`mods/portao/admet.py`),
  tudo por importação, sem tocar nos módulos.
- `admet.csv` = `input.csv` enriquecido (é a saída nomeada no pedido original).
- Feature ausente: registrada como ausente; na etapa C é **imputada pela mediana
  da referência ou ignorada**, nunca penaliza.

### Etapa C — ranqueamento direcionado (`cotejo/ranquear.py`) → `ranking.csv`
Entrada: `admet.csv` (input + referência com features). Saída: `ranking.csv`.

- Padroniza features pela distribuição da referência (robusto: mediana/MAD).
- **Seleção/peso de feature:** por padrão, pesa pelas features que **separam
  `trata` de `causa`** (poder discriminante medido na referência). Peso por LLM
  (relevância à doença) é **opcional, atrás de flag, fora do padrão**.
- **Núcleo (perfil):** `score = d(x, causa) − d(x, trata)` com distância de
  Mahalanobis regularizada (shrinkage/diagonal, por causa do n). Produz ordem +
  **contribuição por feature** (o "porquê").
- **Comparador (treinado):** logística/GBM `trata`-vs-`causa`, **AUC por
  leave-one-out** medida e gravada; aplicado aos desconhecidos → `p_trata`. Se
  AUC-LOO ≤ acaso, marca `classificador_confiavel = não` e não dirige a ordem.
- **Faixas + incerteza:** faixa pelo score; cada linha carrega `cobertura_features`
  (quantas das N features o composto tinha medidas) e herda `n_referencia` e
  `referencia_insuficiente` do manifesto.
- `ranking.csv`: `nome, smiles, inchikey, score_perfil, faixa, p_trata,
  classificador_confiavel, por_feature (top contribuições), cobertura_features,
  incerteza`. Ordena por `score_perfil`. **Nada some**; baixa cobertura é
  sinalizada, não rebaixada.

### Orquestração
Um `cotejo/main.py` próprio (ou subcomando), espelhando a disciplina do
`main.py` existente (subprocesso por etapa, retomada por MD5 de entrada, pior
código de saída), **sem importar nem alterar** o orquestrador atual.

### LLM (opcional, padrão desligado)
Dois usos, ambos fora do núcleo e atrás de flag: (1) expandir sinônimos do termo
de doença para a busca openFDA; (2) ponderar relevância de features. Pluggável
(qwen ou outro). Desligado = reprodutível. Nunca emite veredito de ranqueamento.

---

## 6. O que fica a cargo de quem constrói
- Formato exato do `config.txt` (proposta: blocos `doenca:`, `sintomas:`,
  `alvos:`, `referencia_extra:` — simples, documentado, lido sem dependência).
- Escolha concreta da distância regularizada (Mahalanobis com Ledoit-Wolf vs
  z-score diagonal) — **a decidir medindo** no conjunto-controle `trata`/`causa`
  que já existe (`exemplos/controle.dor_neuropatica.tsv`), que vira o primeiro
  caso de validação.
- Piso de cobertura e de n (propostas: 5) — calibrar com o controle.
- Testes no estilo do repo: sem rede (fixtures de acervo openFDA já existem em
  `tests/dados/respostas/`), sem depender de checkpoint real.

---

## 7. Decisões do pesquisador (resolvidas)
1. **Papel dos `alvos moleculares` do `config`:** **fonte suplementar** da
   referência — ativos do ChEMBL nesses alvos entram como `trata` quando o
   openFDA devolve pouco (fonte C, §4). Não são o núcleo do ranqueamento.
   *(Confirmado.)*
2. **Validação inicial:** medir por **leave-one-out** sobre
   `exemplos/controle.dor_neuropatica.tsv` (trata/causa) se a similaridade
   direcionada separa os dois grupos. É o primeiro caso de validação do motor.
   *(Confirmado.)*
