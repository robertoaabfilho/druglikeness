# Drogabilidade — ranqueamento de compostos por evidência de alvo

Pipeline que responde a uma pergunta: **dada uma lista de compostos e uma lista
de alvos, quais compostos têm evidência de agir sobre esses alvos, e em que
ordem?**

A resposta tem duas metades, e as duas são entregues:

- **o que se mede** — bioatividade publicada (ChEMBL) sobre aqueles alvos;
- **o que se prevê** — para o composto sem medida, a probabilidade do preditor,
  acompanhada da leitura que a sustenta (a quem o composto se parece, quanto, e
  a AUROC medida na faixa de similaridade em que ele caiu).

Nenhuma das duas substitui a outra, e **as duas nunca se somam no mesmo
número**.

Três etapas, com papéis que não se misturam:

```
etapa 1  COLETAR    o que se sabe           -> nunca decide
etapa 2  O PORTÃO   o que fica marcado      -> quase nunca reprova
etapa 3  RANQUEAR   a ordem usando os alvos -> faixas de evidência
```

Cada etapa publica a própria tabela com o próprio manifesto ao lado. **Tabela
sem manifesto não é citável**, e é por isso que as duas são escritas em
temporários e trocadas juntas: uma falha no meio não publica nada.

---

## Arquitetura

```mermaid
flowchart TB
    subgraph VOCE["o que VOCÊ fornece — input/"]
        LIG["ligantes.tsv<br/>nome + smiles"]
        ALV["alvos.txt<br/>IDs do ChEMBL"]
        SIN["sintomas.txt"]
        MED["evidencias_chembl.csv<br/>bioatividade medida"]
    end

    subgraph MODELO["modelo/ — fora do git"]
        CKPT["ecfp4_fold_4.pt<br/>PP4CKD, 7.676 alvos"]
        ROT["target_labels.tsv"]
    end

    ORQ["main.py<br/>orquestrador: chama cada etapa<br/>como processo separado"]

    E1["etapa 1 · COLETAR<br/>mods/coletar_evidencias.py<br/><b>nunca decide</b>"]
    E2["etapa 2 · O PORTÃO<br/>mods/aplicar_portao.py<br/><b>quase nunca reprova</b>"]
    E3["etapa 3 · RANQUEAR<br/>mods/ranquear.py<br/><b>faixas de evidência</b>"]

    T1["tsv/etapa1/<br/>evidencias.tsv<br/>alvos_enriquecidos.tsv<br/>manifesto.json"]
    T2["tsv/portao/<br/>propriedades.tsv · portao.tsv<br/>alertas_bula.tsv · alvos_anotados.tsv<br/>manifesto.json"]
    T3["tsv/ranking/<br/><b>lista.tsv</b> · ranking.tsv<br/>nao_ranqueados.tsv<br/>manifesto.json"]

    PAINEL["painel.py<br/>Operar escreve · Analisar só lê"]

    LIG & ALV & SIN & MED --> E1
    CKPT & ROT --> E1
    ORQ -.->|subprocesso| E1 & E2 & E3
    E1 --> T1
    T1 --> E2
    E2 --> T2
    T1 & T2 --> E3
    CKPT --> E3
    E3 --> T3
    T1 & T2 & T3 --> PAINEL
    PAINEL -.->|dispara| ORQ

    REDE[("rede<br/>ChEMBL · Open Targets<br/>Reactome · openFDA · UniProt")] -.-> E1 & E2
```

**Por que subprocesso, e não um processo só.** Se a etapa 3 falhar, a etapa 2
continua publicada e citável. Rodar tudo num processo deixaria uma falha no
fim derrubando o que já estava pronto. O custo é carregar o checkpoint duas
vezes — e ele tem 33,8 MB.

**O painel não orquestra.** Ele lança `python main.py` como processo separado e
lê a tabela `ETAPAS` dele. Se a sequência das etapas virasse código de
interface, sairia do alcance de qualquer script.

**O único acoplamento entre operar e analisar é o sistema de arquivos.**
Execução disparada no terminal aparece no painel; execução disparada no painel
é lida por um script.

### Mapa dos módulos

| módulo | responsabilidade |
|---|---|
| `main.py` | a sequência das etapas, a retomada, o código de saída |
| `mods/caminhos.py` | onde fica cada coisa. Sem efeito colateral: nada é criado no import |
| `mods/config.py` | as 50 flags das três etapas num arquivo só, validadas |
| `mods/dependencias.py` | confere o ambiente e instala o que falta, pelo `pip` do interpretador corrente |
| `mods/quimica.py` | forma parental (`Cleanup` → maior fragmento orgânico → neutralização), que é a chave de identidade |
| `mods/modelo.py` | carrega o PP4CKD e calcula o ECFP4 (Morgan r=2, 4.096 bits) |
| `mods/evidencias/` | a etapa 1: entrada, evidência medida, prevista, enriquecimento, cache de rede, PDB, manifesto, escrita atômica |
| `mods/portao/` | a etapa 2: propriedades, ADMET, bula, expressão, decisão |
| `mods/ranque/` | a etapa 3: faixa, zona de domínio, canal negativo |
| `mods/openfda_massa.py` | o acervo do openFDA baixado e respondido localmente |
| `mods/coletar_pdb.py` | a única peça que consulta o UniProt: preenche o cache UniProt → PDB |
| `mods/anotar_pchembl.py` | acrescenta `pchembl` a `dados/referencias_alvo.tsv`, por junção, sem mexer no conjunto de linhas |
| `mods/resolver_pubchem.py` | nome de fármaco → SMILES e InChIKey (PubChem PUG REST), escreve um `ligantes.tsv` |
| `mods/coletar_chembl.py` | gera `evidencias_chembl.csv` consultando o ChEMBL **por composto** |
| `mods/painel/` | a biblioteca do painel, testável sem servidor |
| `mods/instantaneo.py` | traz os dados de origem para `input/`, com procedência |
| `mods/empacotar.py` | o pacote para rodar noutra máquina |
| `mods/validar_modelo.py` | mede o preditor contra bioatividade medida (recall@10) |
| `mods/metricas.py` | AUROC, recall@k e o erro-padrão de Hanley–McNeil |

---

## Início rápido

Num clone limpo:

```bash
git clone https://github.com/robertoaabfilho/druglikeness.git
cd druglikeness
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python -m pytest -q                                  # 1.210 testes, nenhum usa rede
```

Depois:

```bash
python main.py              # as três etapas
streamlit run painel.py     # a interface
```

O que **não** vem no repositório, e precisa ser trazido:

| o que falta | por que | como trazer |
|---|---|---|
| `modelo/` | 33,8 MB de pesos, não redistribuíveis daqui | `python mods/instantaneo.py --modelo-origem <pasta>` |
| `input/ligantes.tsv` | instantâneo de dezenas de MB (a última execução real: 126.240 linhas lidas → **107.123 ligantes**, 17.305 sem nome ou SMILES, 1.812 duplicadas por forma parental) | `python mods/instantaneo.py --ligantes-origem <arquivo>` |
| `input/alvos.txt`, `input/sintomas.txt` | **são seus**: o pipeline não os deduz | copie de `exemplos/` e edite |
| `input/evidencias_chembl.csv` | 60 MB de bioatividade medida | `--evidencias-origem <arquivo>` |
| `dados/openfda/` | o acervo de bulas, ~3,7 GB com o índice | `python main.py --baixar-acervo` |

Modelo e dados ficam **fora do git**; `input/procedencia.json` **é**
versionado, e guarda origem, data, MD5 e contagens de cada instantâneo. Os
dados saem do repositório; o registro deles fica.

Sem o modelo, a etapa 1 **degrada**: ela roda só com a evidência medida e diz
o que falta, em vez de falhar.

---

## A árvore

```
main.py                    orquestrador das três etapas
painel.py                  interface: operar e analisar
input/                     o que VOCÊ fornece
    ligantes.tsv           instantâneo convertido da base de origem
    alvos.txt
    sintomas.txt
    evidencias_chembl.csv  evidência medida (fora do git: 60 MB)
    procedencia.json       origem, data e MD5 de cada instantâneo
mods/                      código: as etapas, as CLIs e a infraestrutura
modelo/                    pesos .pt e target_labels.tsv (fora do git)
json/
    config.json            o parâmetro de cada etapa, num lugar só
    cache_rede/<versao>/   uma subpasta por versão dos serviços
tsv/
    .execucao/ estado da execução que o painel disparou: rodando.pid,
               main.log, ritmo.csv, ultimo.json
    etapa1/    evidencias.tsv, alvos_enriquecidos.tsv, manifesto.json
    portao/    propriedades.tsv, portao.tsv, alertas_bula.tsv,
               alvos_anotados.tsv, manifesto.json
    ranking/   lista.tsv, ranking.tsv, nao_ranqueados.tsv, manifesto.json
dados/                     dado de referência versionado, com licença própria
    referencias_alvo.tsv   ativos conhecidos por alvo: a base da zona de domínio
    validacao_neuro_prospector.tsv   222 compostos rotulados, para medir
    openfda/               o acervo de bulas (fora do git)
exemplos/                  listas de alvos e sintomas prontas, e um controle
benchmark_externo/         o registro das medições, com os scripts que as refazem
tests/                     a suíte; nenhum teste usa rede
```

`input/` é o que você fornece; `tsv/` é o que a máquina gerou. A regra que
desempata, porque ligantes e alvos também são TSV: **procedência, não
extensão.**

## Instalação

```bash
pip install -r requirements.txt              # instala num clone limpo, sem compilador
pip install -r requirements-opcionais.txt    # pesada: torch (evidência prevista)
```

Os dois arquivos são separados porque o pip **instala toda linha que
encontrar**, comentada como "opcional" ou não.

Sem `torch`, ou sem os pesos em `modelo/`, a etapa 1 roda em **modo
degradado**: só com evidência medida, e dizendo isso. É o `main.py` que
garante isso — ele confere os caminhos do modelo antes de rodar e, se os
arquivos não estiverem lá, retira as duas chaves da linha de comando e avisa
o que fazer para trazê-los. Chamando a CLI da etapa 1 à mão com um
`--checkpoint` que não existe, você recebe erro, não modo degradado.

## Primeiro passo: o instantâneo

O pipeline **não lê nada de outro projeto em tempo de execução**. O que vem de
fora entra uma vez, como instantâneo datado, com origem e MD5 gravados em
`input/procedencia.json`:

```bash
python mods/instantaneo.py \
    --ligantes-origem CAMINHO/atividades_compostos.csv \
    --evidencias-origem CAMINHO/evidencias_chembl.csv \
    --modelo-origem CAMINHO/models
```

Isso não é zelo. A base de compostos de origem pode estar sendo **escrita por
uma execução em curso**. Lida em tempo de execução, a lista de ligantes mudaria
debaixo do pipeline, e duas etapas da mesma execução poderiam ver conjuntos
diferentes. Linha truncada é **contada e nomeada** (código 3), nunca somada ao
bolo de "sem SMILES utilizável".

A conversão recalcula dois InChIKeys: o da molécula como está e o da **forma
parental** (*Cleanup → maior fragmento orgânico → neutralização*). A parental é
a identidade: é ela que reconhece que sal e base livre são o mesmo composto, e
é por ela que a deduplicação acontece.

> **O `.pt` e o `target_labels.tsv` têm de ser do mesmo PP4CKD.** A coluna *i*
> de um não é o alvo *i* do outro, e pontuar assim atribuiria a probabilidade
> de um alvo ao nome de outro. Por isso o instantâneo copia os dois juntos, e a
> etapa 1 **recusa** um par cuja largura de saída do checkpoint não seja o
> número de rótulos.

### Alvos e sintomas são seus

O instantâneo traz os ligantes e a evidência medida. **`input/alvos.txt` e
`input/sintomas.txt` são escolha sua** — é o que define a pergunta —, e nenhuma
ferramenta os cria. Para começar, copie um exemplo versionado:

```bash
cp exemplos/alvos.dor_neuropatica.txt input/alvos.txt
cp exemplos/sintomas.dor_neuropatica.txt input/sintomas.txt
```

Formatos aceitos em `--alvos`:

| forma | exemplo |
|---|---|
| ID do ChEMBL | `CHEMBL233  # receptor opioide mu` |
| **acesso UniProt** | `Q15858  # SCN9A, Nav1.7` |
| nome + organismo | `DNA gyrase \| Escherichia coli` |
| TSV | coluna `alvo_chembl_id`, ou `uniprot`, ou `alvo` + `organismo` |

**Organismo é obrigatório quando o alvo vem por nome**: o mesmo nome existe em
várias espécies, e adivinhar a espécie escolheria o alvo no lugar do
pesquisador.

**O acesso UniProt expande para todos os alvos do ChEMBL que o contêm**, e não
para o melhor deles. A mesma proteína aparece como `SINGLE PROTEIN` e dentro de
`PROTEIN COMPLEX`, `PROTEIN FAMILY` ou `SELECTIVITY GROUP`, e **cada um desses
alvos tem o seu conjunto de ensaios** — ficar com um só jogaria fora a medida
dos outros. Não há risco de dobrar ensaio nisso: IDs do ChEMBL diferentes têm
conjuntos diferentes, e a faixa agrega por `max`. A etapa diz quantos alvos
cada acesso produziu, porque um acesso que vira quatro alvos muda o que a
execução mede.

O acesso declarado fica em `uniprot_declarado`; `uniprot` continua sendo a
identidade **anotada**. Se o acesso pedido fosse escrito em `uniprot`, todos os
alvos da expansão teriam a mesma chave de identidade e a deduplicação os
reduziria a um — desfazendo a expansão.

Declarar por UniProt conserta **identidade, não cobertura**: se nenhum alvo do
ChEMBL contém o acesso, não há acervo medido nem coluna no modelo, e a linha é
recusada com essa frase — a proteína existe no UniProt e não é alvo ali. É o
caso das enzimas de sialilação do LOS de *Campylobacter jejuni*.

O `main.py` confere esses caminhos **antes** de rodar qualquer etapa, e diz
quais faltam. Sem essa conferência, a etapa 1 leria os 107 mil ligantes antes
de abrir o arquivo de alvos, e o "arquivo não encontrado" chegaria depois de
minutos de RDKit.

A lista pode ser toda de produtos naturais, toda de sintéticos, ou mista: o
pipeline não faz suposição nenhuma sobre a origem dos compostos, e não há
coluna que a declare.

### Se você só tem nomes

`ler_ligantes` exige `nome` **e** `smiles`, e linha sem SMILES é erro. Listas
reais são listas de nome — o Orange Book da FDA dá nome de produto e número de
aplicação, nunca estrutura. Dois passos resolvem isso, cada um com cache e
manifesto próprios:

```bash
python -m mods.resolver_pubchem --nomes nomes.txt \
    --saida input/ligantes.tsv --cache dados/pubchem_por_nome.tsv

python -m mods.coletar_chembl --ligantes input/ligantes.tsv \
    --saida input/evidencias_chembl.csv
```

O resolvedor prefere o SMILES **com estereoquímica** — a InChIKey completa é a
chave exata com que a evidência medida casa, e a forma sem estereoquímica
casaria o enantiômero errado. Nome ambíguo não é resolvido em silêncio: usa o
primeiro CID, diz quantos havia e registra os outros em
`pubchem_cids_alternativos`. **Nome que o PubChem não conhece não gera linha** —
inventar estrutura é pior que faltar uma, porque um SMILES errado produz
fingerprint, previsão e faixa, e nada na tabela diria que o composto não é o
que o nome diz.

Sal e éster ficam como o PubChem os devolve; quem reduz à forma parental é
`ler_ligantes`, pelo RDKit, e é ela que deduplica — as quatro formas de
eritromicina do Orange Book colapsam em uma, com aviso nomeando as descartadas.

Os dois **retomam**: uma interrupção não custa a rede já gasta. O resolvedor
guarda o progresso no `--cache`; o coletor, em `<saida>.parcial`, e
`--retomar` o lê. O destino nunca é tocado por uma execução incompleta — uma
coleta completa anterior não é substituída por um parcial.

O coletor de evidência consulta **por composto**, e a aritmética é o motivo:
por alvo é 1 requisição por ~1.000 ensaios do alvo, barato com poucos alvos e
inviável com os ~939 alvos humanos que o enriquecimento de uma doença produz;
por composto é 1 requisição por composto e cobre todos os alvos de uma vez. Com
isso a **versão do ChEMBL entra no manifesto** — antes o MD5 de um arquivo de
138 MB era tudo que amarrava a medida.

## Rodar

```bash
python main.py                       # as três etapas, da primeira à última
python main.py --retomar             # pula etapa cuja saída já existe
python main.py --a-partir-de portao  # começa numa etapa
python main.py --somente ranking     # roda só uma
python main.py --sem-instalar        # confere o ambiente e não instala nada
python main.py --baixar-acervo       # baixa e indexa o acervo do openFDA antes
```

**Nada é implícito.** Sem `--retomar`, tudo roda — pular etapa cuja saída
existe é economia legítima, mas feita por omissão ela entrega resultado velho
como novo, e num pipeline cuja execução real são ~23 milhões de pares ninguém
notaria.

E `--retomar` **confere a entrada**, não só a existência da saída: ele lê
`versoes.ligantes_md5` do manifesto daquela etapa e compara com o arquivo que
a configuração aponta. Se não bate, a entrada mudou desde que aquela etapa
rodou, e ele **refaz** a etapa — aproveitar a saída misturaria duas execuções
numa, e abortar mandaria você recomeçar ~23 milhões de pares por algo que o
orquestrador pode refazer. Se o manifesto não registra o MD5, a conferência
sai `indeterminado` e a etapa roda de novo.

| código de saída | significa |
|---|---|
| 0 | execução completa |
| 3 | **parcial**: a saída existe, mas linhas de entrada foram descartadas |
| 1 | nenhuma entrada utilizável (nada é escrito) |
| 2 | erro (nada é publicado; as saídas anteriores ficam intactas) |

O `main.py` devolve o **pior** código entre as etapas que rodou. O 3 existe
porque automação não lê o `stderr`.

### A partida confere o ambiente

Antes de qualquer etapa, o orquestrador verifica as dependências e **instala o
que falta** — pelo `pip` do interpretador corrente (`sys.executable -m pip`,
nunca o `pip` do PATH, que pode ser de outro ambiente), usando a linha do
`requirements.txt` e não só o nome do pacote: instalar `numpy` onde o arquivo
pede `numpy>=2` satisfaria o nome e não a restrição.

Ele **diz antes de instalar**, e depois **confere de novo** — instalou e o
pacote continua ausente é falha, não sucesso. Se o ambiente continuar
incompleto, para com código 2: nenhuma etapa roda com biblioteca faltando,
porque ela quebraria no meio, depois de horas.

Duas coisas que ele **não** faz:

- **não instala as opcionais.** `torch` são alguns GB, e o pipeline *degrada*
  sem ele: a etapa 1 roda só com evidência medida e a etapa 3 deixa o canal
  negativo `indeterminado`, nunca 0. O que a partida faz é dizer o que a falta
  **desliga** — baixar GB sem pedir seria decidir por você num ponto em que
  você tem alternativa;
- **não mexe no que já está instalado.** Sem `--upgrade`: a tarefa é suprir o
  que falta, não atualizar o que funciona.

`--sem-instalar` é para ambiente compartilhado, automação ou máquina sem rede:
confere, diz o que falta, e para. O painel também **não instala** — mostra o
estado na barra lateral e o comando, porque instalar por clique mexeria no
ambiente de quem abriu a aba.

## O painel

```bash
streamlit run painel.py
```

Duas abas, e a separação é deliberada:

- **Operar** escreve. As três entradas (upload grava em `input/` e **diz o que
  substituiu**, com o MD5 de antes e de depois), a revisão da lista de alvos
  enriquecidos, os parâmetros de cada etapa (cada número com a medição que o
  escolheu ao lado, vinda do `_nota_*` do `config.json`), e o disparo: quais
  etapas, com ou sem `--retomar`.
- **Analisar** **só lê**. Sete telas sobre as tabelas publicadas em `tsv/`:
  **Ranking** (com filtro por faixa e por alvo), **Nao ranqueados** (com o
  motivo), **Portao**, **Propriedades**, **Bula** (com o trecho literal),
  **Alvos** (anotados, com expressão) e **Evidencias** (as linhas da etapa 1).
  Cada tela mostra também o **manifesto da etapa** que a publicou. Tabela sem
  manifesto aparece com um aviso de que não é citável; ela não é escondida.

Isso evita o acidente de mexer num parâmetro enquanto se interpreta um
resultado e depois não saber qual número gerou o quê.

**O painel não decide nada.** Marcar, reprovar, ordenar e enriquecer ficam nas
etapas; a sequência das etapas fica no `main.py`, de onde o painel a lê. Ele
também não reimplementa o orquestrador: o botão "Rodar" lança
`python main.py` como processo separado.

**A execução sobrevive ao fechamento da aba.** O processo sai do grupo do
Streamlit, e o painel o reencontra pelo `tsv/.execucao/rodando.pid`, que guarda
o PID e o instante de início. Reabrir o painel (ou abrir numa segunda aba)
mostra a execução em curso, com o log e o **ritmo observado** — taxa medida,
não barra de progresso: o total depende de quantos pares sobrevivem a cada
filtro, e uma barra assim seria invenção apresentada como medida.

Enquanto uma etapa roda, a tabela dela ainda não existe (a publicação é
atômica). O que o painel mostra é uma **cópia do temporário**, sempre sem a
última linha, que pode estar cortada no meio de um campo.

Para parar uma execução, use o botão **Encerrar** da aba Operar: ele manda
`SIGTERM`, e a etapa publica por troca de nome, então o resultado anterior fica
intacto. Ao terminar — por conta própria ou encerrada —, o painel **colhe o
processo** e mostra o código de saída.

Duas abas não lançam duas execuções: a tranca `tsv/.execucao/rodando.pid` é
criada com exclusividade antes do processo existir, e a segunda aba encontra a
primeira e recusa. **Não apague essa tranca com uma execução de pé** — é o
caminho para ter dois `main.py` escrevendo as mesmas saídas. Se o painel
insistir que há execução quando não há (um PID reciclado pelo sistema), o
arquivo expira em 24 h; apagá-lo à mão só é seguro com o pipeline parado.

## A configuração

`json/config.json` tem uma seção por etapa, e cada chave é o nome da flag da
CLI daquela etapa, com `-` trocado por `_`. **Chave desconhecida é erro (código
2)**, nunca ignorada em silêncio: uma política que o pesquisador acredita estar
valendo e não está é pior que uma mensagem de erro. Chave ausente não entra na
linha de comando — a CLI aplica o próprio padrão, que é onde os padrões moram.

Uma chave que comece com `_` é comentário. É assim que o arquivo carrega, ao
lado de cada número, a medição que o escolheu.

**CPU é o padrão em todas as etapas.** Medido na etapa 2: 36 de 312 colunas
diferem entre duas execuções de GPU, e 0 de 312 entre duas de CPU.
Reprodutibilidade vale mais que velocidade aqui, e o dispositivo entra no
manifesto — sem isso, duas tabelas diferentes seriam indistinguíveis.

---

## As três etapas

### Etapa 1 — coletar (`mods/coletar_evidencias.py`)

Transforma ligantes, alvos e sintomas em `evidencias.tsv`. Uma linha é **uma
evidência** sobre um par ligante/alvo: um par com três ensaios medidos e uma
previsão são quatro linhas.

A regra que não pode ser ignorada: **`pchembl` é a única coluna de evidência
medida.** Previsto nunca se mistura com medido.

`pchembl` vem da fonte, com **uma exceção declarada**: concentração em massa
por volume (MIC em µg/mL) é convertida em molaridade pela massa molar do
SMILES, e `pchembl_origem` diz qual dos dois casos é — `fonte` ou
`derivado_de_concentracao_massica`. A conversão existe porque o ChEMBL deriva
`pchembl` do **mesmo** MIC quando a unidade é nM e não o deriva quando é
µg/mL: medido no painel de 20 antibióticos contra *Streptococcus agalactiae*,
**0 de 471 ensaios** traziam `pchembl`, a faixa medida não existia e quatro
compostos com ensaio publicado saíam como `sem evidência` — a vancomicina,
segunda linha padrão em GBS, entre eles. A derivação exige as três pontas
(unidade na tabela declarada, relação `=`, massa molar do ligante) e, faltando
qualquer uma, a célula fica vazia. O acervo de produção não é afetado:
175.286 das suas linhas estão em nM e **nenhuma** em unidade de massa.

A entrada é lida **offline**, antes de o cache de rede abrir: entrada vazia,
coluna faltando e organismo ausente têm de virar erro sem gastar requisição. O
UniProt — que é a identidade do alvo — exige rede, e por isso é anotado numa
segunda passada, com o cache em mãos, que também **dobra** os alvos que só o
UniProt revela serem a mesma proteína.

A identidade do alvo tem três níveis, na mesma ordem em toda a árvore:
**UniProt**, depois **ID do ChEMBL**, depois **nome + organismo**. As três
junções da etapa 3 usam essa ordem; se divergissem, o join erraria em silêncio.

Opcionalmente enriquece a lista de alvos (Open Targets com escore **≥ 0,1**;
Reactome por via, com teto de 150 proteínas).

**O corte de associação é `0,1`, declarado e não ajustável por conveniência.**
Ele já foi `0,4`, escolhido em dor neuropática — onde dava 44 alvos contra 30
em `0,5`, e os 14 a mais eram canais de sódio (Nav1.7) e adrenoceptores α2,
alvos reconhecidos da condição. Em outra doença o mesmo número não se sustenta:
em Guillain-Barré (`MONDO_0016218`) ele deixa passar **um** alvo — PMP22, com
`0,5995`, que não está no modelo e é proteína estrutural de mielina, sem
bolsão. O segundo é FCGRT, `0,3453`. Em `0,1` entram ~13, e quatro passam nos
três testes que importam — estão no modelo, têm treino e são alvo de molécula
pequena: **PDE4D** (roflumilaste), **NR3C1** (corticoide), **TNF** e **C5**.

Não foi escolhido por AUC, e isso é deliberado: a comparação `0,6146` contra
`0,5145` que já se citou aqui foi medida num conjunto onde a mediana de
`p_afirmativo` é `0,0012` em quem trata e `0,0016` em quem causa, e a AUC geral
deu `0,484`. Não havia sinal para ordenar, e **AUC medida sem sinal não arbitra
parâmetro**.

Para a escolha não ser cega, a etapa imprime a **sensibilidade do corte** —
quantos alvos cada corte daria, com o corte em uso marcado. Sai de graça: as
associações já são buscadas inteiras, e a tabela é retrato da **doença**, não
da execução, então não depende do corte aplicado.

```
[info] sensibilidade do corte de associacao (Open Targets):
[info]   escore >= 0.5: 1 alvo(s)
[info]   escore >= 0.4: 1 alvo(s)
[info]   escore >= 0.3: 3 alvo(s)
[info]   escore >= 0.2: 5 alvo(s)
[info]   escore >= 0.1: 7 alvo(s)   <-- em uso
[info]   escore >= 0.05: 8 alvo(s)
``` Sintoma → EFO **nunca é escolhido
em silêncio**: sem `--efo`, o sintoma não é enriquecido e a CLI pede a escolha.

O alvo que o enriquecimento acrescenta e que está **fora do espaço do modelo**
(os 7.676 alvos do PP4CKD) **entra na lista**, marcado `no_modelo = não`. Ele
recebe evidência **medida** — que ranqueia em `1b`, acima de qualquer previsão
— e **não** recebe prevista: o preditor não tem saída para ele, e a coluna
`observacao` da linha diz isso, para que zero previsões não seja lido como
"sem atividade". Quanto do espectro fica fora do modelo sai medido no
manifesto (`contagens.teto_do_modelo`; veja *Limitações conhecidas*).

Entrar na lista **não é ser ranqueado**: a etapa 3 separa procedência por
sub-faixa, e alvo do enriquecimento só alcança `1b`, `2b` ou `3` — nunca as
faixas do alvo que você declarou. É isso que torna seguro coletar largo.

**O produto diz por onde o alvo entrou.** `alvo_via_origem` e `alvo_semente`
nomeiam a via do Reactome e a semente de que o alvo decisor foi alcançado, e
`medida_triagem_hts` diz se o ensaio que decidiu foi varredura de painel ou
ensaio dirigido. As três existiam em `alvos_enriquecidos.tsv` e
`evidencias.tsv` e **não atravessavam para o produto** — quem lia `lista.tsv`
via `alvo_procedencia = via` e tinha de abrir outro arquivo e casar à mão.

Medido no painel de GBS como doença: **125 das 126 linhas** decidem por alvo de
procedência `via`, e a linha da ceftazidima publicava `pchembl 6,75` no NR1I2
(PXR) sem dizer que o alvo está a dois passos de uma semente, por qual via nem
de qual semente. Alvo **declarado** não tem via nem semente, e a célula vazia é
a resposta certa: não é dado faltando, é dado que não existe.

Nenhuma das três valida nem invalida resultado — nenhuma coluna faz isso. O que
elas fazem é a linha **dizer o que ela é**.

> **Consequência em aberto da publicação completa.** A sub-faixa é preferência
> **absoluta** de procedência, não comparação de valor. Com previsão publicada
> para todo par e `--corte-faixa 0`, todo composto tem previsão num alvo seu,
> logo cai em `2a`, e `2b` fica inalcançável. Um composto com `0,0001` no alvo
> que você pediu e `0,95` num alvo da doença é ordenado pelo `0,0001`.
> Resolver isso pede ordenação em camadas em vez de sub-faixa rígida, e é
> decisão de desenho ainda não tomada.

**Doença como entrada funciona numa execução.** Se você não declarar alvo
nenhum e der um sintoma com EFO fixado, a lista de alvos vem do enriquecimento
e **a coleta desta mesma execução usa essa lista** — você não monta uma segunda
configuração à mão. Toda evidência passa a ter procedência de enriquecimento,
logo sub-faixa `1b`/`2b` e nunca `1a`/`2a`, que é o certo: nenhum alvo foi
pedido. Alvo derivado sem ID do ChEMBL fica fora da coleta (sem ID não há o que
casar na medida nem coluna no modelo) e continua publicado na lista, marcado.

Quando você **declara** alvos, nada disso muda: a lista enriquecida é acréscimo
sobre a sua escolha, e a etapa avisa que a coleta usou só os seus.

**A previsão é publicada para todo par ligante × alvo**, sem corte. O `corte`
existe e é só o que diz ser — um limite de **tamanho de arquivo** —, e o padrão
é `0`. Ele já foi `0,1`, e naquele regime decidia coisa que não é dele: a
etapa 3 usava a *existência* da linha prevista como critério de sub-faixa, logo
um filtro de tamanho escolhia a faixa de todo composto; e `p_afirmativo` saía
vazia para quem ficasse abaixo, sem distinguir `0,09` de `0,0001`. Quem
qualifica a faixa agora é `--corte-faixa`, declarado na etapa 3.

Escala, para quem for rodar a base inteira: **107.123 ligantes × ~272 alvos ≈
29,1 milhões de linhas** em `evidencias.tsv`. Quem precisar de limite declara
`corte` no `config.json`.

**O cache de rede** fica em `json/cache_rede/<versão>/`, uma subpasta por
versão dos serviços (Open Targets + ChEMBL + Reactome), com uma resposta por
arquivo, gravada na hora. Versão de serviço indeterminada **para** a execução:
servir cache de uma versão sob o nome de outra produziria um manifesto que
descreve uma execução que não houve.

As 28 colunas de `evidencias.tsv`:

| bloco | colunas |
|---|---|
| ligante | `ligante`, `ligante_inchikey_parental`, `ligante_chembl_id`, `correspondencia_ligante` |
| alvo | `alvo_chembl_id`, `alvo_uniprot`, `alvo`, `organismo`, `tipo_alvo`, `origem_alvo` |
| classe | `tipo_evidencia` (medida ou prevista), `fonte` |
| a medida | `atividade_relatada`, `medida`, `relacao`, `valor`, `unidade`, `pchembl`, `pchembl_origem` |
| o ensaio | `tipo_ensaio`, `ensaio_descricao`, `triagem_hts`, `confianca_ensaio` |
| o alvo no modelo | `n_moleculas_treino` |
| a citação | `documento`, `pmid`, `ano` |
| rastro | `procedencia` |

### Etapa 2 — o portão (`mods/aplicar_portao.py`)

O nome descreve a posição na linha, não a severidade. São **cinco critérios**,
e **por padrão só dois reprovam**: SMILES que o RDKit não lê (não há molécula
para avaliar) e alerta forte de bula (0 de 6 falsos positivos medidos no
controle). `alerta_estrutural`, `toxicidade` e `expressao` **marcam**.

Isso não é timidez — é o que a medição manda. No conjunto-controle de 12
fármacos, cada critério plausível de exclusão apaga os próprios positivos de
referência: PAINS reprovaria a **amitriptilina**; BRENK, **65% da base**;
expressão abaixo de 1 TPM, **SERT (0,454) e NET** — os alvos da duloxetina e da
amitriptilina. Com `--reprovar alerta_estrutural`, o controle de 12 perde 8 — e
continua aprovando o ciprofloxacino, que *causa* a condição.

Três regras atravessam a etapa:

1. **`indeterminado` nunca tira um ligante**, com política nenhuma. Ausência de
   dado não é evidência de problema.
2. **Critério que a execução não pediu sai `indeterminado`, nunca `passa`.**
   "Não perguntei" não é a mesma afirmação que "sem alerta".
3. **Nada desaparece em silêncio.** Reprovado continua na tabela, com o
   critério e o valor que decidiram.

Quatro tabelas saem daqui:

| tabela | uma linha por | o que traz |
|---|---|---|
| `portao.tsv` | ligante | `aprovado`, `motivos`, e por critério o `*_veredito` e o `*_valor` que o decidiu, mais a `politica` que valia |
| `propriedades.tsv` | ligante | peso molecular, doadores e aceptores de ligação de hidrogênio, TPSA, ligações rotacionáveis, refratividade molar, átomos pesados, QED, e os três alertas estruturais (PAINS, BRENK, NIH) |
| `alertas_bula.tsv` | ocorrência | o `termo` casado, a `secao` da bula, a `forca`, o `trecho` literal, `n_bulas_consultadas` (a janela) e `n_bulas_com_o_termo` (o acervo inteiro) |
| `alvos_anotados.tsv` | alvo | a lista enriquecida mais a expressão por tecido e o veredito de `expressao` |

`expressao` é critério de **alvo** e por isso não cabe em `portao.tsv`, que tem
uma linha por ligante: um alvo de expressão baixa não reprova um ligante,
porque o ligante pode ter outros alvos.

### Etapa 3 — ranquear (`mods/ranquear.py`)

A ordem vem de uma chave em **camadas**, e cada camada só é consultada quando
a anterior empata — sem nenhuma constante arbitrada:

```
faixa  ->  zona de domínio  ->  valor  ->  escore de associação  ->  inchikey
```

| faixa | quem cai nela | o que ordena dentro |
|---|---|---|
| **1a** | medida em alvo **seu** | `pchembl` agregado |
| **1b** | medida em alvo do enriquecimento | `pchembl` agregado |
| **2a** | só prevista, alvo **seu** | `max p × (1 − p_negativo)` |
| **2b** | só prevista, alvo do enriquecimento | idem |
| **3** | nenhuma evidência em alvo afirmativo | **não ranqueia** |

Nunca soma: somar evidências de alvos diferentes somaria grandezas que não se
somam, e premiaria o composto promíscuo. Entre alvos é sempre o **máximo** —
o melhor alvo manda.

**O que qualifica uma previsão para a faixa é `--corte-faixa`, da etapa 3**, e
o padrão é `0`: toda previsão publicada qualifica. Não confundir com o `corte`
da etapa 1, que é tamanho de arquivo — a faixa não depende mais de quais linhas
a etapa anterior resolveu escrever, e é essa separação que torna as faixas
reprodutíveis. Acima de zero, a previsão abaixo do piso **continua publicada**
em `p_afirmativo`, com o alvo que a produziu, e só deixa de ordenar.

Não use `0,1` por reflexo: as duas AUC medidas deste projeto saem de
`classificar` sobre o controle de 12, onde a melhor previsão da pregabalina
entre os 9 alvos pedidos é `0,0217`. Com piso `0,1` ela cai na faixa 3, fica
sem `valor`, e a AUC sai `nan`.

**Dentro de um alvo, a agregação depende do tipo dele**, e `medida_agregacao`
diz qual regra valeu:

| tipo do alvo | regra | por quê |
|---|---|---|
| `ORGANISM`, `CELL-LINE`, `TISSUE` | **mediana** | o ensaio mede fenótipo e depende de inóculo, meio, tempo e critério de leitura; `max` escolheria o laboratório mais otimista |
| alvo molecular, ou tipo ausente | **máximo** | entre dois IC50 do mesmo alvo, o do ensaio melhor conduzido tende a ser o mais potente |

Não é constante nova: `tipo_alvo` já vem da etapa 1. O que motivou a distinção
está medido no painel de 20 antibióticos contra *S. agalactiae*: `max`
publicava, para a **penicilina G**, `pchembl 7,32` — vindo de um único ensaio
de `0,016 µg/mL` entre **59** —, enquanto a mediana dos 59 é `0,25 µg/mL`
(`pchembl 6,13`), que é o valor de livro-texto. Dezesseis vezes de diferença,
escolhida pelo laboratório mais otimista. Com a mediana a penicilina saiu de 3º
para 12º, e os 17 compostos deixaram de se amontoar na faixa do melhor caso.

Com mediana de número **par** de ensaios o valor publicado pode não ser o de
nenhuma linha; aí o bloco `medida_*` cita o ensaio de `pchembl` mais próximo
dele, e é por isso que `medida_agregacao` existe — para o leitor saber que o
número é agregado e não a citação exata.

**A dispersão sai publicada, porque a escolha de agregação não pode ser
invisível.** `medida_pchembl_min/q1/q3/max` e `medida_n_comparaveis` descrevem
os ensaios do alvo que decidiu a faixa, em `pchembl` — onde **maior é mais
potente**, o inverso da leitura em µg/mL. `medida_pchembl_max` é, de propósito,
exatamente o número que a regra `max` publicaria: as duas leituras ficam na
mesma linha.

O caso que motivou isso está medido. No painel de 126 antibióticos do Orange
Book contra *Campylobacter jejuni*, a eritromicina saiu com `pchembl 4,36` —
mediana de `MIC = 32 µg/mL`, **faixa resistente** — sobre 106 ensaios assim
distribuídos:

```
min 0,06   Q1 8   mediana 32   Q3 64   max 1024 µg/mL
≤ 0,5 µg/mL: 15 de 106
```

O acervo do ChEMBL para aquele alvo é de **vigilância de resistência**, não de
isolados selvagens: a mediana mede a população resistente, não a atividade
intrínseca do fármaco. Com `max`, a eritromicina publicaria `7,2` e subiria de
5º para 2º — a leitura clínica esperada.

**Nenhuma das duas agregações é certa sem saber o que o acervo amostrou, e o
pipeline não sabe** — o ChEMBL não traz essa coluna. O que ele faz é publicar
as duas e a faixa entre elas.

`medida_n_comparaveis` é o denominador da dispersão, e **não** é
`medida_n_ensaios`: aquele conta toda linha medida do alvo, inclusive a sem
`pchembl` comparável, porque ela foi um ensaio. Sem este, os quartis ficam sem
ancoragem.

O antialvo não é declarado, é **deduzido**, e tem **duas partes desligáveis
em separado**:

| parte | o que entra | padrão | medido no controle de 12 |
|---|---|---|---|
| não humano | alvo não afirmativo, com organismo preenchido, ≥ 50 moléculas de treino, **de espécie diferente de toda espécie declarada** | **ligada** | **0,8056** |
| humano | alvo humano que não é afirmativo — não foi pedido nem veio do enriquecimento | **desligada** (`--com-antialvo-humano`) | 0,7778 com ela; **0,6944** só com ela |

Sem canal nenhum: `0,7500`. O padrão segue a medição: a parte humana **custa
0,028 de AUC**, e sozinha fica abaixo de não ter canal. O motivo tem nome —
atividade humana não pedida está associada a **tratar**, e a amitriptilina
pontua `0,910` no canal com humano. Punir isso repetiria o erro do PAINS na
etapa 2. A parte existe, é ligável, e o manifesto registra qual rodou.

**A guarda de espécie** compara o nome do organismo com contenção nos dois
sentidos, porque o ChEMBL rotula o mesmo organismo em três granularidades —
`Streptococcus`, `Streptococcus agalactiae`, `Streptococcus agalactiae serotype
V (strain …)`. Um táxon que **contém** a espécie declarada não é "outra
espécie": um ensaio de célula inteira rotulado só com o gênero pode ter sido
feito na própria espécie declarada. Outra espécie do mesmo gênero **entra** —
*S. pneumoniae* é antialvo de quem pediu *S. agalactiae*.

Isso corrige um caso real: no painel de GBS, a guarda antiga comparava **nome
de alvo** exato, `"Streptococcus"` não é igual a `"Streptococcus agalactiae"`,
e a penicilina G levava `p_negativo 0,764` do alvo de organismo
`CHEMBL612313 Streptococcus` — o gênero do alvo que o usuário pediu. Com a
guarda de espécie ela cai para `0,701`. O controle de 12 não pode medir esse
caso, porque todos os 9 alvos dele são humanos; ali a guarda é inerte e a AUC
sai idêntica à de antes.

A guarda de **ortólogo por nome de alvo** continua: ela cobre o `CHEMBL304`
(NET de rato) quando o NET humano foi pedido. Com `--sem-canal-negativo` ele sai da conta; sem `torch`, o canal
fica `indeterminado`, nunca 0.

#### `lista.tsv` é o produto; as outras duas são a auditoria

A etapa 3 publica **quatro** arquivos. `lista.tsv` tem **todos os compostos da
lista original** numa tabela só, na mesma ordem lexicográfica — é o que se
entrega. `ranking.tsv` (quem ordena) e `nao_ranqueados.tsv` (quem não ordena, e
por quê) são disjuntos, e são o rastro de auditoria.

Os três saem do **mesmo formatador** e da **mesma estrutura em memória**, então
não podem divergir, e o manifesto registra `na_lista`, que tem de bater com
`ranqueados + nao_ranqueados` — é isso que prova que a lista não perdeu nem
duplicou ninguém.

Em `lista.tsv` a `posicao` é preenchida para todos. Isso não convida a ler
`sem_evidencia` como "pior": quem diz o que a linha autoriza é o `veredito`, e
a faixa 3 já ordena por último na própria chave — não há segunda regra de
ordem. `nao_ranqueados.tsv`, ao contrário, **não tem coluna `posicao`** de
propósito: uma coluna vazia convidaria a ordenar aquela tabela como se fosse
ranking.

#### Os dois canais saem na mesma linha

A pergunta tem duas metades — que composto tem evidência **medida**, e qual é a
**previsão** para quem não tem —, então as duas são calculadas e publicadas
mesmo quando só uma decide a faixa: `pchembl` + `alvo_medido` de um lado,
`p_afirmativo` + `valor_previsto` + `alvo_previsto` + `zona_dominio` do outro.

Isso **não mistura procedência**: as colunas são separadas e nenhum número soma
medido com previsto; a invariante é sobre o *valor*, não sobre a existência da
coluna. E **não muda a ordem**: `valor` e `posicao` vêm do canal medido sempre
que ele existe, e a zona de domínio só é consultada nas faixas previstas.

Cada canal leva o **próprio UniProt e a própria procedência**, porque podem ser
proteínas diferentes — na morfina, medida no OPRM1 (`P35372`, da lista) e
previsão no SERT (`P31645`, vindo da doença). `alvo_uniprot` e
`alvo_procedencia` repetem o canal que decidiu a faixa, para quem lê só uma
coluna.

#### A zona de domínio: onde a previsão vale, medido

A previsão do preditor não vale o mesmo em toda parte. A zona é decidida por
`sim_top5` — a média das 5 maiores Tanimoto ECFP4 (Morgan r=2, **1.024 bits**,
o eixo do domínio, independente dos 4.096 bits do modelo) entre o composto e os
ativos conhecidos daquele alvo em `dados/referencias_alvo.tsv`:

| zona | quando | AUROC medida |
|---|---|---|
| `analogo` | `sim_top5` ≥ 0,25 | **0,6819** |
| `banda` | 0,20 ≤ `sim_top5` < 0,25 | **0,6819** |
| `fora` | `sim_top5` < 0,20 | **0,4987** |
| `extrapolado` | fora do intervalo entre o percentil 1 e o 99 dos ativos do alvo | — |
| `indeterminado` | menos de **500** referências para o alvo (`MIN_REFERENCIAS`) | — |

As duas AUROCs vêm do modelo multitarefa sobre o ChEMBL — são **transferência**,
não medição sobre o conjunto de validação deste projeto, e isso está registrado
em `benchmark_externo/`. `extrapolado` ordena junto de `fora` por decisão
**declarada** (ali a similaridade é enganosa, não baixa) e sai com a AUROC
**vazia**: emprestar-lhe o 0,4987 publicaria declaração como medição. O corte
de 500 referências também é declarado, não calibrado.

#### Por que esta previsão: o lado do ligante

`p_afirmativo = 0,41` não diz nada ao leitor. A previsão é leitura de
similaridade com o que já se conhece do alvo, e cinco colunas mostram essa
leitura:

| coluna | o que diz |
|---|---|
| `sim_top5` | média das 5 maiores Tanimoto ECFP4 aos ativos conhecidos do alvo — o eixo calibrado |
| `similar_mais_proximo` | **qual** conhecido é o mais parecido |
| `similar_sim` | quanto (a máxima, de uma molécula só — `sim_top5` é média) |
| `similar_pchembl` | com que força **aquela** molécula age naquele alvo |
| `previsto_auroc_da_zona` | a AUROC **medida** naquela zona |

As cinco descrevem o alvo da previsão publicada, com a mesma chave da zona, e
saem de **um cálculo só**: dois (um para a zona, outro para a coluna) poderiam
divergir, e a linha diria `analogo` mostrando 0,05 ao lado.

**Nenhuma das cinco entra na ordem.** Primeiro a coluna; só depois de medir é
que o lado do ligante poderia pesar. É a mesma disciplina que o canal negativo
cobra: 0,806 era número de **treino**, e fora do conjunto que o originou o
ganho não apareceu.

`similar_pchembl` exige a coluna `pchembl` em `dados/referencias_alvo.tsv`.
`mods/anotar_pchembl.py` a acrescenta por junção em (alvo, molécula) e **só
isso**: recoletar o arquivo mudaria o conjunto de linhas, e a contagem por alvo
é o que decide `indeterminado` em `MIN_REFERENCIAS` — linha a mais ou a menos
mudaria zonas e, por elas, a ordem do ranking, de carona numa mudança que era
para ser de coluna. O script levanta erro se o conjunto de linhas não sair
idêntico.

```bash
python -m mods.anotar_pchembl dados/referencias_alvo.tsv
```

A paginação por offset do ChEMBL **não é estável sem ordenação**: uma coleta
sem `order_by` deixou 2.631 das 5.790 linhas de CHEMBL233 vazias enquanto o par
existia na API (CHEMBL100574, Ki 6,64, ensaio B), e a célula vazia não
reclamava de nada. Daí `order_by=molecule_chembl_id` na consulta em lote **e**
repescagem par a par do que o lote não trouxer, que é consulta exata.

#### `alvo_pdb`: derivado do UniProt, com cache próprio

A identidade do alvo é o **UniProt**; o PDB é derivado dela, pode ser vazio
(proteína sem estrutura resolvida) ou múltiplo (o OPRM1 humano tem 35 entradas
na release 2026_04), e responde outra pergunta: *há estrutura para ancorar o
composto neste alvo?* Usá-lo como chave partiria o mesmo alvo entre suas
estruturas.

A célula lista até cinco IDs e diz quantos ficaram de fora (`4DKL 8EF5 … (+30)`),
para que "5 estruturas" não passe por total; a lista inteira fica no cache. Ela
descreve o alvo que **decidiu a faixa** — quem quiser as estruturas do outro
canal as procura no cache pelo UniProt daquele canal.

O cache é um **arquivo próprio**, e não o cache de respostas de
`mods/evidencias/cache.py`: aquele invalida por pasta de versão (Open Targets +
ChEMBL + Reactome), e o UniProt não está nessa pasta — uma entrada dele seria
servida para sempre sem nunca envelhecer. Aqui cada linha guarda a release que
a respondeu (`x-uniprot-release`) e a data, então o dado velho se declara. O
viés do envelhecimento é conhecido: a lista de estruturas de uma proteína quase
só **cresce**, logo cache velho subestima, não mente.

Linha presente com `pdb` vazio é **resposta** ("foi perguntado, não tem"); alvo
**ausente** do arquivo é falta ("nunca perguntado"). Sem a distinção, toda
proteína sem estrutura seria reconsultada em cada execução. Falha de rede num
alvo não entra no cache: gravar lista vazia ali afirmaria "não tem estrutura"
sobre um alvo que não foi lido.

```bash
python -m mods.coletar_pdb --entrada tsv/etapa1/evidencias.tsv \
    --cache dados/pdb_por_uniprot.tsv          # consulta só o que falta
python -m mods.ranquear ... --pdb dados/pdb_por_uniprot.tsv
```

O coletor é a **única** peça deste caminho que toca a rede, e existe separado
por isso: a etapa 3 publica a coluna lendo o arquivo e continua sem consultar
serviço nenhum — o que é o que permite a procedência do ranking ser fixa e a
repetição conferir a entrada por MD5 (`pdb_md5` entra no manifesto). O cache
vai ao disco **a cada 25 respostas novas**, por escrita atômica: uma coleta de
centenas de alvos interrompida no meio deixa no disco o que a rede já custou, e
a execução seguinte retoma de onde parou.

#### O escore de associação alvo-doença

O Open Targets publica, por par alvo-doença, um escore de associação — o número
mais próximo da pergunta do usuário: *este alvo está ligado a esta doença?* Ele
sai no ranking com o sintoma a que se refere:

`alvo_medido_escore_associacao` + `alvo_medido_sintoma`,
`alvo_previsto_escore_associacao` + `alvo_previsto_sintoma`.

**Um por canal, e não um só para o alvo que decidiu a faixa.** O escore é
propriedade do alvo, e os dois canais podem ser proteínas diferentes;
publicá-lo só no decisor apagaria justamente o caso mais útil — medida no alvo
da *lista* (que não tem escore de doença, porque não veio do Open Targets) e
previsão num alvo *da doença* (que tem). A coluna sairia vazia exatamente onde
responde à pergunta.

O sintoma sai junto porque `0,42` sem saber de que doença não é legível: a lista
do usuário pode ter vários sintomas, e o escore é de um **par**. Alvo associado
a várias doenças guarda o **maior**, com o sintoma dele — a média diluiria a
associação forte, e somar escores de doenças diferentes somaria grandezas que
não se somam. Sem escore a célula fica vazia, nunca zero: zero afirmaria
"nenhuma associação".

Ele informa, e **ordena como camada** — nunca como peso. Combiná-lo com
`pchembl` num número só exigiria uma constante que o dado não calibra;
desempatar não exige nenhuma. Ele vem **depois** do valor de propósito: antes
dele, evidência fraca num alvo muito associado venceria evidência forte num
alvo menos associado, invertendo a hierarquia de evidência.

Empate de valor **não é raro** — `pchembl` tem duas casas. No painel de GBS,
amoxicilina e ampicilina saíram as duas com `7,07` e meropenem e cefepima as
duas com `7,20`: quatro das 17 linhas ranqueadas decididas por ordem
alfabética de InChIKey. `alvo_escore_associacao` publica o escore do alvo que
decidiu a faixa, porque uma camada que ordena e não aparece na tabela é uma
ordem que o leitor não pode conferir.

Sem escore ordena **depois** de quem tem, por decisão declarada e não medida:
ausência de escore não é escore baixo, mas a ordenação precisa de um lugar.

#### O que a medida afirma, e não só quanto ela vale

`pchembl = 8,9` não é auditável sozinho. Cinco colunas descrevem a medida
publicada:

| coluna | o que diz |
|---|---|
| `medida_relacao` | `=` é força medida; `>` é limite — "não se mediu abaixo daqui" |
| `medida_relatada` | o texto do ensaio como o ChEMBL publica (`Ki = 1.2 nM`) |
| `medida_n_ensaios` | quantas medidas sustentam o número, no mesmo alvo |
| `medida_documento` | o documento do ChEMBL, para a citação |
| `medida_ano` | o ano, separado para poder ser lido como número |

As quatro primeiras descrevem a **mesma linha** que deu o `pchembl` publicado —
colar o texto de um ensaio no número de outro seria citação falsa.
`medida_n_ensaios` é a única agregação, porque a pergunta dele não cabe numa
linha só; ele conta pela identidade da proteína (UniProt, depois ChEMBL, depois
nome+organismo — a mesma ordem dos outros joins da etapa), senão o mesmo gene
com dois rótulos do ChEMBL sairia como dois pares de um ensaio. Conta também a
medida sem `pchembl` comparável, porque ela **foi** um ensaio; o que ela não faz
é ordenar, e `medida_sem_pchembl` continua marcando o caso.

Nada disso entra no valor: um ensaio de 2021 e um de 1992 ordenam igual, e um
peso de recência exigiria uma constante que o dado não calibra. Quem lê decide.

#### `veredito`: o que a linha autoriza

Token discreto, nunca escore — um escore exigiria constantes que o dado não
calibra:

| veredito | quando |
|---|---|
| `medido` | há evidência medida em alvo afirmativo |
| `previsto_confiavel` | só previsão, na zona `analogo`/`banda` (AUROC 0,682) |
| `previsto_sem_dominio` | só previsão, zona `indeterminado` |
| `previsto_incerto` | só previsão, na zona `fora`/`extrapolado` (AUROC 0,499) |
| `sem_evidencia` | faixa 3 |
| `reprovado_no_portao` | o portão reprovou — **sobrepõe** os de cima |

`reprovado_no_portao` manda por mais forte que seja a evidência: o portão só
reprova por SMILES ilegível e alerta forte de bula, e as duas coisas dizem "não
aplique" — o ciprofloxacino com `pchembl` alto continua sendo um composto que
*causa* a condição. A evidência não desaparece da linha; só o veredito muda, e
o motivo preserva o critério que decidiu.

Os três vereditos previstos saem da ordem de confiabilidade **já calibrada** na
zona de domínio, não de uma segunda classificação. São três e não dois porque
`indeterminado` fica *entre* os outros: **não saber não é a mesma coisa que
saber que é azar**, e colapsar os dois puniria o alvo por falta de
bibliografia. `veredito_motivo` diz a razão literal.

---

## As 54 colunas de `lista.tsv` e `ranking.tsv`

As duas tabelas têm **o mesmo cabeçalho**, porque é a mesma linha.

| bloco | colunas | papel |
|---|---|---|
| ordem | `posicao` | a posição na chave lexicográfica |
| ligante | `ligante`, `smiles`, `ligante_inchikey_parental` | identidade; a parental é a chave |
| alvo que decidiu | `alvo_uniprot`, `alvo_pdb`, `alvo`, `alvo_procedencia`, `alvo_escore_associacao`, `alvo_via_origem`, `alvo_semente` | repetição do canal decisor, e **por onde ele entrou** |
| decisão | `faixa`, `valor` | a faixa e o número que ordenou |
| autorização | `veredito`, `veredito_motivo` | o que a linha autoriza |
| canal medido | `alvo_medido`, `alvo_medido_uniprot`, `alvo_medido_procedencia`, `alvo_medido_escore_associacao`, `alvo_medido_sintoma` | o alvo da medida, com seu escore de doença |
| a medida | `pchembl`, `medida_pchembl_origem`, `medida_agregacao`, `medida_triagem_hts`, `medida_relacao`, `medida_relatada`, `medida_n_ensaios`, `medida_documento`, `medida_ano`, `medida_sem_pchembl` | o que a medida afirma |
| a dispersão | `medida_pchembl_min`, `medida_pchembl_q1`, `medida_pchembl_q3`, `medida_pchembl_max`, `medida_n_comparaveis` | o que a agregação esconde |
| canal previsto | `alvo_previsto`, `alvo_previsto_uniprot`, `alvo_previsto_procedencia`, `alvo_previsto_escore_associacao`, `alvo_previsto_sintoma` | o alvo da previsão, que pode ser outro |
| a previsão | `p_afirmativo`, `valor_previsto`, `p_negativo`, `alvo_negativo` | `p` cru, `p × (1 − p_negativo)`, e o antialvo deduzido |
| por que esta previsão | `sim_top5`, `similar_mais_proximo`, `similar_sim`, `similar_pchembl`, `zona_dominio`, `previsto_auroc_da_zona` | a leitura de similaridade e a confiabilidade medida |
| portão | `portao_aprovado`, `portao_motivos` | o julgamento da etapa 2 |
| rastro | `observacao`, `procedencia` | o que a linha não pôde responder, e de onde ela veio |

**Célula vazia é "não perguntei" ou "não há dado", nunca zero.** Zero é uma
afirmação: `escore_associacao = 0` diria "nenhuma associação", e
`medida_n_ensaios = 0` convidaria a somar. Onde a distinção importa em disco —
nos caches —, linha presente com valor vazio é resposta e linha ausente é
falta.

`nao_ranqueados.tsv` tem sete colunas: `ligante`,
`ligante_inchikey_parental`, `motivo`, `faixa`, `portao_aprovado`,
`portao_motivos`, `procedencia`.

---

## O acervo do openFDA

`alerta_bula` é um dos **dois únicos critérios que reprovam** no portão. Pela
rede ele é limitado pela taxa do serviço público: 108.935 ligantes × 3
requisições a 240/min dariam ~23 h, e por isso `--limite-bula` existe com
padrão 500 — o que faz o critério sair `indeterminado` para **99,5% da base**.

Com o acervo baixado, a consulta é local e **não há taxa**:

```bash
# ~1,7 GB em 14 partições, mais ~2 GB de índice. Retoma: interromper é seguro.
python mods/openfda_massa.py --baixar --indexar --saida dados/openfda

# ou, num comando só, antes de rodar o pipeline:
python main.py --baixar-acervo
```

Depois, aponte a configuração para ele — `portao.acervo_bula` em
`json/config.json`, que é o mesmo que `--acervo-bula` na CLI — e o teto de taxa
deixa de valer. Vazio, o pipeline usa a rede com `--limite-bula`.

### Noutra máquina: verifica sempre, baixa se você pedir

Se a configuração aponta um acervo que **não existe**, o orquestrador diz isso
**antes de qualquer etapa**, com o comando que resolve. Não depois de horas,
quando a etapa 2 começa.

O download **não** é automático, e a razão é a mesma do `torch`: são ~3,7 GB e
~20 min, existe alternativa (a rede, com o teto), e para uma base de produto
natural o acervo compra pouco. Baixar GB como efeito colateral de rodar o
pipeline seria decidir por você num ponto em que você tem escolha.
`--baixar-acervo` existe para quando a escolha é sua.

**Como isto funciona sem reescrever o critério.** O acervo responde as *mesmas
URLs* que `mods/portao/bula.py` monta. O módulo da bula não muda uma linha: ele
recebe outro `obter_json`, e toda a lógica medida continua valendo — a janela
de 50 bulas por data decrescente, a consulta dirigida sobre o acervo inteiro, e
o desconto da indicação, que é o que leva o controle de 12 fármacos a **0 de 6
falsos positivos** no grupo que trata.

Três recusas deliberadas:

- partição truncada é **refeita** na retomada, não aceita — aceitá-la daria um
  acervo incompleto apresentado como completo, e `indeterminado` virando "sem
  alerta" para o ligante cuja bula estava naquela partição;
- URL de outro endpoint levanta erro que a **nomeia** — responder vazio faria
  uma consulta nova sair "sem alerta" calada;
- a busca por termo é por **palavra inteira**, como na rede.

`--acervo-bula` com `--sem-rede` é **erro**, não escolha silenciosa: o acervo
responde as consultas, e `--sem-rede` diz para não consultar. A versão do
acervo (a data da carga do openFDA) entra no manifesto e nas chaves da
repetição — duas execuções com acervos de datas diferentes não são a mesma
execução.

### O acervo remove o teto de taxa — não o de cobertura

**Medido com o acervo real** (export de 2026-11-27, 265.130 bulas), sobre os
60 ligantes de `exemplos/ligantes.exemplo.tsv`:

| veredito de `alerta_bula` | ligantes |
|---|---|
| `indeterminado` — **sem bula nenhuma no openFDA** | 58 |
| `passa` — tem bula, nenhum termo | 2 |
| `marca` / `reprova` | 0 |

Só *Schisandrin B* e *Baicalin* têm rotulagem. Os outros 58 são produtos
naturais, e o openFDA é **rotulagem de fármaco dos EUA**: o documento não
existe.

Então o acervo entrega o que prometia — o critério pode rodar sobre os 107.123
ligantes, sem taxa — e **não** faz `alerta_bula` passar a agir sobre uma base
de produto natural, porque ali o limite não é quantas consultas cabem, é
quantos compostos têm bula. `indeterminado` por falta de documento é a resposta
**certa**: ausência de documento não é ausência de risco.

Onde o acervo muda o resultado é na parte da base que **tem** rotulagem — e a
validação contra a API confirma que ali ele responde igual: `ciprofloxacin`
118 de 166 bulas em seção forte, `capsaicin` 211 bulas com a indicação
descontando o alerta, `duloxetine` 126 ocorrências fortes e ainda assim
`passa`, porque é indicada para a condição.

**O que o acervo não resolve:** a negação em texto livre. Uma bula que diga
"não há relatos de neuropatia" ainda casa o termo. É por isso que a etapa 2
expõe o **trecho literal**, com a seção e as duas contagens (a da janela e a do
acervo inteiro), em vez de só um sinalizador.

---

## Levar para outra máquina

```bash
python mods/empacotar.py --saida ../druglikeness-pacote.zip
python mods/empacotar.py --saida ... --enxuto   # só o código, sem os dados
```

**O padrão é tudo.** Se o dado existe nesta máquina, ele vai no pacote: o
código, os testes, os pesos do modelo, a base de ligantes, a evidência medida
do ChEMBL, as suas listas de alvos e sintomas, e o **acervo do openFDA
inteiro** — o índice que a etapa 2 lê e as partições que o originaram. São
alguns GB, e é o preço de a outra máquina **reproduzir** o resultado em vez de
só rodar o pipeline.

Por que o acervo tem de ir: sem ele a outra máquina cai na rede, com outro teto
de taxa e **outra data de carga** do openFDA. O manifesto registraria outra
versão de serviço — ou seja, outra execução. Reproduzir exige a mesma carga.

Duas coisas ficam fora, e nenhuma por tamanho:

- **`tsv/`** — as saídas são o resultado de uma execução *desta* máquina;
  levá-las faria a outra parecer ter rodado o pipeline.
- **`json/cache_rede/`** — o cache é indexado por versão de serviço, e servir
  cache velho do outro lado daria resposta de uma versão que não é a de lá. É
  correção, não economia.

`--enxuto` faz o pacote pequeno, por pedido explícito, e aí o que ficou fora é
registrado em `PACOTE.json` com o comando que o traz.

Em qualquer dos dois, `LEIA-ME-PRIMEIRO.md` diz como instalar, e **a suíte
verde do outro lado é o que prova que o pacote chegou inteiro** — é a primeira
coisa que o arquivo manda rodar.

---

## Windows

O pipeline roda em Windows. Esta seção separa **o que foi verificado** do que
não foi — a distinção importa, porque um "é compatível" sem qualificação não
vale nada.

```
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
python -m pytest -q
```

### O que o caminho do Windows faz de diferente

| ponto | no Windows |
|---|---|
| vivacidade do processo | `OpenProcess` + `GetExitCodeProcess`, **nunca** `os.kill(pid, 0)`, que ali não consulta: chama `TerminateProcess` e mataria a execução que o painel está acompanhando |
| destacar o processo | `CREATE_NEW_PROCESS_GROUP \| DETACHED_PROCESS` (não existe `setsid`) |
| encerrar | `TerminateProcess`, pelo caminho explícito |
| tabela aberta no Excel | `os.replace` levanta `PermissionError`; os destinos são conferidos **todos antes** de trocar qualquer um, então nada é publicado pela metade, e a mensagem nomeia o arquivo e a causa |
| URI do SQLite | `Path.as_uri()` — `C:\x\y.sqlite` não é URI válida |
| nome vindo do openFDA | vem da URL e é higienizado: `drug/label (part 1 of 14)` escaparia da pasta |
| fim de linha | escritor e leitor usam `newline="\n"`; a entrada do usuário é lida com `csv`/`newline=""` e `utf-8-sig`, que come o BOM do Notepad |
| página de código | toda leitura de texto declara `encoding="utf-8"` |
| interpretador | `sys.executable`, nunca o `python` do PATH |

E quatro guardas sobre os nomes de arquivo, porque o pacote descompacta no
Windows: nenhum caminho passa de 200 caracteres (260 menos 60 de reserva para
a raiz de descompactação), nenhum nome tem `< > : " | ? *`, nenhum é nome
reservado (`CON`, `NUL`, `COM1`…), e nenhum colide por caixa.

### O que NÃO foi verificado, e por quê

Os testes de `tests/test_windows.py` exercitam o **caminho** do Windows nesta
máquina Linux, por substituição. Eles pegam erro de lógica e de API e **não
substituem rodar a suíte num Windows de verdade**. Fica sem verificação: o
comportamento real do sistema de arquivos sob travamento, a página de código
do console, e a instalação do RDKit e do PyTorch pelo pip naquele sistema.

Se você rodar a suíte num Windows e algo falhar, a falha é informação sobre
esta lista — não sobre o seu ambiente.

### Uma recomendação concreta

Deixe `--workers 0` (o padrão). Ele vai para o `DataLoader` do ADMET-AI, e no
Windows o início de processo é por `spawn`, que reimporta o módulo — com 0 não
há processo filho nenhum e a questão não existe.

---

## Testes

```bash
python -m pytest -q      # 1.210 testes
```

Nenhum usa rede — a fixture `sem_rede` bloqueia socket de internet e falha o
teste que tentar. E **nenhum depende do checkpoint real nem do
`target_labels.tsv`**, que não estão no repositório: os rótulos são sintéticos
e as probabilidades do controle são uma fixture gravada. Consequência
registrada em `tests/dados/LICENSE`: essa fixture fixa a **aritmética**, não o
modelo.

Alguns testes existem para prender um número ou uma invariante, não um
comportamento novo:

| teste | o que ele prende |
|---|---|
| `test_ranque_auc.py` | 0,750 sem canal negativo, 0,806 com ele, e 0,583 da contagem de promiscuidade — os números que decidiram o desenho |
| `test_esquema.py` | nenhum dos oito cabeçalhos publicados repete nome de coluna |
| `test_repeticao.py` | a mesma entrada dá a mesma saída, e o manifesto registra o MD5 de tudo que muda o resultado |
| `test_regime_de_producao.py` | nenhum parâmetro de teste vive no código de produção |
| `test_sem_fluxo_antigo.py` | nada que roda aqui aponta para a árvore de outro projeto, e nenhum arquivo convida o leitor a procurar um módulo que não existe |
| `test_readme.py` | este arquivo descreve o software que existe: cada tela do painel, cada número medido |
| `test_windows.py` | o caminho do Windows, por substituição |
| `test_licenca.py` | todo pacote listado tem consumidor, e todo dado derivado tem licença ao lado |

## O registro das medições

`benchmark_externo/` guarda o que foi medido fora do pipeline — as comparações
que escolheram (ou rejeitaram) cada eixo de ordenação, cada uma com o script
que a refaz e o TSV que ela produziu. `benchmark_externo/LEIA-ME.md` é o índice.

A regra do diretório: **número publicado é número recomputável**. Toda
afirmação comparativa ali tem o teste pareado por alvo, não só a média
agregada, e os scripts não dependem de `scipy` para que o leitor possa refazer
a conta com a biblioteca padrão.

## Limitações conhecidas

- **O ganho do canal negativo NÃO foi confirmado fora do conjunto que o
  originou.** Medido sobre 222 compostos independentes (156 `trata` / 66
  `causa`): AUC **0,484** com canal e **0,484** sem — nível de azar. O 0,806 do
  controle de 12 era número de **treino**: a regra foi escolhida por maximizar
  a AUC naquele conjunto, entre cinco candidatas.
  - **O diagnóstico, que importa mais que o número:** a mediana de
    `p_afirmativo` naquele conjunto é 0,0012 (`trata`) e 0,0016 (`causa`) —
    produtos naturais não atingem os alvos das drogas de referência
    sintéticas, então não havia sinal para ordenar e 0,48 mede ruído. No regime
    de corte `0,1` daquela medição, só **19 dos 222** recebiam evidência e os
    outros 203 iam para `nao_ranqueados.tsv` como faixa 3.
  - **O que mudou, e o que isso cobra:** com publicação completa e
    `--corte-faixa 0`, os 203 passam a ser ranqueados — por valores de
    magnitude `0,001`, que é ruído. A informação está publicada, que é o que se
    pediu, mas **a ordem entre eles não significa nada**, e quem diz isso na
    própria linha é `zona_dominio` (`fora` → AUROC `0,4987`, azar exato) e
    `previsto_auroc_da_zona`. Quem quiser o comportamento antigo declara
    `--corte-faixa 0.1`.
  - **O que generalizou:** o **QED fica em 0,384, abaixo do azar**, ordenando
    os causadores à frente em dados independentes. É a premissa que motivou
    ranquear por faixa de evidência em vez de por semelhança química.
- **As duas AUROCs da zona de domínio são transferência, não medição neste
  conjunto.** 0,6819 e 0,4987 vêm do modelo multitarefa sobre o ChEMBL. Elas
  qualificam a previsão e não foram reproduzidas sobre a base de validação
  deste projeto.
- **O corte de 500 referências por alvo é declarado, não calibrado.** Abaixo
  dele a zona sai `indeterminado`. Nenhuma medição escolheu esse número.
- **O enriquecimento por grafo não melhora o ranqueamento no corte padrão.**
  AUC 0,6146 usando só os alvos pedidos contra 0,5145 usando os 274 do
  enriquecimento. O grau no grafo é **detector de hub, não de relevância**: o
  topo é Calmodulina-1 (17 sementes) e quatro subunidades de CaMKII (14). Por
  isso `via_origem` e `alvo_semente` são rastro de auditoria e não entram em
  comparação de ranqueamento.
- **O gargalo não é o desenho do escore, é n.** Com 19 a 70 compostos
  ranqueáveis, a divisão em metades já põe 9 e 13 de cada lado.
- **A checagem de bula não entende negação em texto livre.** Uma bula que diz
  "não há relatos de neuropatia" ainda casa o termo. É por isso que a etapa 2
  expõe o **trecho literal** em vez de só um sinalizador: o trecho sinalizado
  precisa de revisão humana.
- **A checagem de bula tem dois tetos, e o acervo só remove um.** Pela rede, o
  teto é de **taxa**: `--limite-bula` (padrão 500) sobre 108.935 ligantes faz
  o critério que mais reprova sair `indeterminado` para 99,5% da base. Com
  `--acervo-bula` esse teto deixa de existir. O que **fica** é o teto de
  **cobertura**: medido com o acervo real, 58 dos 60 ligantes de exemplo não
  têm bula nenhuma no openFDA — são produtos naturais, e o openFDA é rotulagem
  de fármaco dos EUA. Para uma base assim, `alerta_bula` continua
  majoritariamente `indeterminado`, e isso é **correto**: ausência de documento
  não é ausência de risco.
- **O percentil de toxicidade não está validado neste conjunto** — é por isso
  que `toxicidade` só marca, nunca reprova, por padrão.
- **A direção farmacológica do alvo (silenciar vs modular) não entra em nada**,
  e não pode: `pchembl` colapsa EC50, Ki, IC50 e AC50 numa coluna só, e o canal
  previsto é P(ativo), sem direção.
- **A faixa permeável não foi medida.** Hoje a faixa é estrita: medido sempre
  antes de previsto. Deixar uma previsão muito forte subir de faixa exigiria um
  limiar que n = 12 não calibra.
- **Não há rótulo de origem do composto** (natural ou sintético). Duas fontes
  públicas foram testadas e as duas falharam num controle de sintéticos
  declarado, então a coluna não existe — é melhor não tê-la do que tê-la
  errada.
- **O espectro de alvos tem um teto que nenhum corte ajusta:** o espaço do
  modelo. Alvo fora dos 7.676 do PP4CKD **entra na lista**, marcado
  `no_modelo = não`, e recebe evidência **medida** (ChEMBL) — que ranqueia nas
  faixas `1a`/`1b`, acima de qualquer previsão. O que ele não recebe é
  evidência **prevista**: o preditor não o pontua, e zero previsões para ele
  significa "não foi pontuado", não "sem atividade".

  **O teto é medido a cada execução**, na chave `contagens.teto_do_modelo` do
  `manifesto.json` da etapa 1:

  | chave | o que diz |
  |---|---|
  | `alvos_fora_do_modelo` | quantos alvos o modelo não cobre |
  | `alvos_fora_com_evidencia_medida` | desses, quantos ranquearam por medida — **não custaram nada** |
  | `alvos_fora_sem_evidencia_medida` | desses, quantos ficaram sem evidência nenhuma — **é o que retreinar o preditor recuperaria** |
  | `pares_previstos_perdidos` | a mesma perda em pares ligante × alvo |
  | `dobrados_por_familia` | alvos dobrados no representante da classe, que de outro modo desapareceriam da conta |
  | `alvos_ambiguos` | nome que casa com mais de um alvo do modelo: **indecidível sem o ID**, e não prova de que o modelo não cobre o alvo |
  | `alvos_marca_ausente` | alvos cuja situação **não se sabe**: a lista não trazia a coluna `no_modelo` e a execução rodou sem o modelo em mãos (`--rotulos`). Não é zero nem "dentro" — é indeterminado, e aparece como tal |
  | `alvos_marca_divergente` | a lista dizia uma coisa e os rótulos em mãos dizem outra. Quando os rótulos estão presentes **eles decidem** (são *este* modelo), e a divergência fica contada |

  Quem decide dentro/fora é `casar_alvos` — a **mesma** função que decide o que
  o preditor pontua —, então um alvo declarado por `alvo + organismo` sem ID é
  resolvido como o preditor o resolve. E `alvos_fora_com_evidencia_medida` só
  conta medida com `pchembl` finito: uma triagem qHTS ou um limite `>` não
  ranqueia, e contá-la como recuperada esconderia uma perda real.

  Para o teto sair medido, a etapa 1 precisa de `--rotulos`. Sem ele, os alvos
  caem em `alvos_marca_ausente` e o número não é uma medida.

  **O teto é medido sobre a lista que a evidência usou (`--alvos`).** Na
  execução que *faz* o enriquecimento, essa lista é a sua — pré-enriquecimento
  —, então o teto dela não vê o que o enriquecimento acrescentou. Por isso o
  manifesto traz também `contagens.teto_da_lista_enriquecida`, medido sobre a
  lista que aquela execução escreveu, e
  `contagens.reactome_fora_do_modelo_entraram`, que é quantos alvos fora do
  modelo o Reactome trouxe.

  **Medido em 2026-11-27** (Open Targets 26.09, ChEMBL 37, Reactome 98), para
  `neuropathic pain` = `EFO_0005762` com os 10 alvos de
  `exemplos/alvos.dor_neuropatica.txt`:

  | | alvos | no modelo | fora do modelo |
  |---|---|---|---|
  | você declarou | 9 | 9 | 0 |
  | Open Targets acrescentou | 22 | 20 | 2 |
  | Reactome acrescentou | 423 | 243 | **180** |
  | **total** | **454** | **272** | **182** |

  Os **180 alvos do Reactome fora do modelo** são 40% do que o Reactome traz.
  Eles entram marcados, recebem evidência medida e não recebem prevista; a
  perda de pares previstos é 182 × (nº de ligantes).

  Esses números **não se reproduzem** numa execução de outra data, e isso não é
  defeito: Open Targets, ChEMBL e Reactome são atualizados, e os escores de
  associação e as vias mudam com eles. É precisamente por isso que o teto é
  **instrumento** — medido na sua execução — em vez de número citado, e por que
  a versão de cada serviço vai no manifesto.

## Licenças

Código sob MIT (`LICENSE`). Dado derivado do ChEMBL é **share-alike** e tem
licença própria ao lado, em `dados/LICENSE` e `tests/dados/LICENSE`. Ao
publicar resultados, cite as bases de origem: ChEMBL, Open Targets, Reactome,
UniProt, PDB e openFDA.
