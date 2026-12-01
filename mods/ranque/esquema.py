# -*- coding: utf-8 -*-
"""
esquema.py

As colunas das saidas da etapa 3. O `EscritorTSV` de `mods/portao/esquema.py` e
o `ler_tsv` dele servem esta etapa sem alteracao -- o `#` do cabecalho e do
escritor, nao do nome da coluna, por isso nenhum nome aqui comeca com ele.
"""

COLUNAS_RANKING = [
    "posicao", "ligante", "smiles", "ligante_inchikey_parental",
    "alvo_uniprot", "alvo_pdb", "alvo", "alvo_procedencia",
    "alvo_escore_associacao", "alvo_via_origem", "alvo_semente",
    "faixa", "valor",
    "veredito", "veredito_motivo",
    "alvo_medido", "alvo_medido_uniprot", "alvo_medido_procedencia",
    "alvo_medido_escore_associacao", "alvo_medido_sintoma",
    "pchembl", "medida_pchembl_origem", "medida_agregacao",
    "medida_triagem_hts",
    "medida_pchembl_min", "medida_pchembl_q1", "medida_pchembl_q3",
    "medida_pchembl_max", "medida_n_comparaveis",
    "medida_relacao", "medida_relatada", "medida_n_ensaios",
    "medida_documento", "medida_ano",
    "alvo_previsto", "alvo_previsto_uniprot", "alvo_previsto_procedencia",
    "alvo_previsto_escore_associacao", "alvo_previsto_sintoma",
    "p_afirmativo", "valor_previsto", "p_negativo", "alvo_negativo",
    "sim_top5", "similar_mais_proximo", "similar_sim", "similar_pchembl",
    "medida_sem_pchembl", "zona_dominio", "previsto_auroc_da_zona",
    "portao_aprovado",
    "portao_motivos", "observacao", "procedencia",
]
# Cada canal leva o PROPRIO UniProt e a PROPRIA procedencia, porque a medida
# pode estar num alvo e a previsao noutro -- na morfina, medida no OPRM1
# (P35372, da lista) e previsao no SERT (P31645, vindo da doenca). Com um bloco
# de alvo so, o UniProt do alvo previsto nao aparecia em coluna nenhuma: vinha
# apenas dentro do texto de `alvo_previsto`, e uma lista lida por UniProt
# perdia metade da informacao. `alvo_uniprot` e `alvo_procedencia` repetem o
# canal que DECIDIU a faixa, para quem le so o bloco do decisor.
# `p_afirmativo` e `pchembl` saem SEPARADAS, e cada uma recebe so a propria
# procedencia: `pchembl` so medida, `p_afirmativo` so previsao. Uma coluna
# "valor_bruto" unica poria as duas grandezas no mesmo lugar, que e exatamente
# o que a etapa 1 proibe.
#
# As DUAS podem estar preenchidas na mesma linha, e e de proposito: a pergunta
# tem duas metades (o que se mede e o que se preve para quem nao se mede), e o
# produto pede as duas analises lado a lado. Isso nao mistura procedencia --
# colunas separadas com grandezas separadas --, e nao muda a ordem: `valor` e
# `posicao` vem do canal medido sempre que ele existe, e a faixa diz qual
# canal decidiu. Ordenar a tabela por `p_afirmativo` atravessaria as faixas, e
# e por isso que `valor` existe como coluna propria.
#
# `alvo_medido` e `alvo_previsto` saem separados porque podem ser alvos
# DIFERENTES -- a medida pode estar num alvo e a previsao noutro --, e um
# escore sem o alvo responsavel nao e auditavel. `alvo` repete o que decidiu a
# faixa, para quem le so uma coluna.
#
# `alvo_pdb` e DERIVADO do `alvo_uniprot`, nunca identidade: ele pode ser vazio
# (proteina sem estrutura resolvida) ou multiplo (o OPRM1 tem dezenas), e usa-lo
# como chave partiria o mesmo alvo entre suas estruturas. Ele responde outra
# pergunta -- ha estrutura para ancorar o composto? --, sai do cache de
# `mods/evidencias/pdb.py` e descreve o alvo que DECIDIU a faixa, como
# `alvo_uniprot` e `alvo_procedencia`. Celula vazia nao distingue "nao tem
# estrutura" de "nunca foi consultado": quem distingue e o arquivo de cache,
# onde linha presente com `pdb` vazio e resposta e alvo ausente e falta.
#
# `*_escore_associacao` e `*_sintoma` sao o escore de associacao alvo-doenca do
# Open Targets, que a etapa 1 calculava e nenhuma saida da etapa 3 publicava. Um
# por CANAL, e nao um so para o alvo que decidiu a faixa: o escore e
# propriedade do ALVO, e publica-lo so no decisor apagaria o caso mais util --
# medida no alvo da LISTA (sem escore de doenca, porque nao veio do Open
# Targets) e previsao num alvo da doenca (com escore). A coluna sairia vazia
# exatamente onde responde a pergunta do usuario.
#
# O sintoma sai junto porque `0,42` sem saber de que doenca nao e legivel: a
# lista do usuario pode ter varios sintomas, e o escore e de um PAR. Vazio e
# nao zero quando nao ha escore -- zero afirmaria "nenhuma associacao".
#
# Ele informa, e ORDENA como CAMADA -- nunca como peso. A ordem e
# `faixa -> zona -> valor -> escore -> inchikey`, e cada criterio so e
# consultado quando o anterior empata: combina-lo com `pchembl` num numero so
# exigiria a constante que o dado nao calibra, mas desempatar nao exige
# nenhuma. Ele vem DEPOIS do valor de proposito: antes dele, evidencia fraca em
# alvo muito associado venceria evidencia forte em alvo menos associado.
#
# Empate de valor nao e raro -- `pchembl` tem duas casas. No painel de GBS,
# amoxicilina e ampicilina sairam as duas com 7,07 e meropenem e cefepima as
# duas com 7,20: quatro das 17 linhas decididas por ordem alfabetica de
# InChIKey.
#
# `alvo_escore_associacao` e o escore do alvo que DECIDIU a faixa, ao lado de
# `alvo_uniprot` e `alvo_procedencia`, que repetem o mesmo decisor. Ele existe
# porque uma camada que ordena e nao aparece na tabela e uma ordem que o leitor
# nao pode conferir.
#
# O bloco `medida_*` diz o que a medida AFIRMA, e nao so quanto ela vale.
# `pchembl = 8,9` nao e auditavel sozinho: `medida_relacao` separa "age com
# esta forca" (`=`) de "nao se mediu abaixo daqui" (`>`), `medida_relatada` traz
# o texto do ensaio como o ChEMBL o publica, `medida_documento` e `medida_ano`
# dao a citacao, e `medida_n_ensaios` diz se o numero vem de um ensaio ou de
# doze. As quatro primeiras descrevem a MESMA linha que deu o `pchembl`
# publicado; colar o texto de um ensaio no numero de outro seria citacao falsa.
# `medida_n_ensaios` e a unica agregacao, porque a pergunta dele ("quantas
# vezes isto foi medido") nao cabe numa linha so.
#
# `medida_pchembl_origem` diz de onde o `pchembl` publicado veio: `fonte`, ou
# `derivado_de_concentracao_massica` quando ele foi convertido de MIC em ug/mL
# pela massa molar. A conversao e a UNICA excecao declarada a regra de `pchembl`
# nunca ser calculada, e existe porque o ChEMBL nao converte unidade de massa:
# medido no painel de 20 antibioticos contra GBS, 0 de 471 ensaios traziam
# pchembl, a faixa medida nao existia e quatro compostos COM ensaio publicado
# saiam como `sem evidencia`. Um numero derivado ordena igual a um curado, e
# por isso ele nao pode ser indistinguivel dele.
#
# `medida_agregacao` diz qual REGRA produziu o `pchembl` publicado: `mediana`
# para alvo que e sistema vivo (`ORGANISM`, `CELL-LINE`, `TISSUE`) e `max` para
# alvo molecular. `max` se defende em ensaio dirigido a proteina; em MIC nao,
# porque MIC e fenotipo e `max` escolhe o laboratorio mais otimista -- no
# painel de GBS, `max` dava a penicilina G pchembl 7,32 a partir de um unico
# ensaio de 0,016 ug/mL entre 59, contra mediana 0,25 ug/mL (pchembl 6,13).
#
# A agregacao e POR ALVO, e so depois se escolhe entre alvos: a mediana de um
# conjunto que atravessa dois alvos nao e a potencia em nenhum dos dois. Com
# `mediana` de numero PAR de ensaios o valor publicado pode nao ser o de linha
# nenhuma, e o bloco `medida_*` cita o ensaio de pchembl mais PROXIMO dele --
# e e por isso que esta coluna existe, para o leitor saber que o numero e
# agregado e nao a citacao exata.
#
# `alvo_via_origem` e `alvo_semente` dizem POR ONDE o alvo decisor entrou: a
# via do Reactome e a semente de que ele foi alcancado. As duas existiam em
# `alvos_enriquecidos.tsv` e nao atravessavam para o produto, e `alvo_procedencia
# = via` e curto demais para o peso que carrega.
#
# MEDIDO no painel de GBS como doenca: 125 das 126 linhas decidiam por alvo de
# procedencia `via`, e a linha da ceftazidima publicava `pchembl 6,75` no NR1I2
# (PXR) sem dizer que o alvo esta a dois passos de uma semente, por qual via,
# nem de qual semente -- quem lesse o produto tinha de abrir outro arquivo e
# casar a mao. Alvo DECLARADO nao tem via nem semente, e a celula vazia e a
# resposta certa: nao e dado faltando, e dado que nao existe.
#
# `medida_triagem_hts` separa varredura de painel de ensaio dirigido, do ensaio
# que DECIDIU. Estava em `evidencias.tsv` e nao chegava aqui, pela mesma
# omissao.
#
# Nenhuma das tres valida nem invalida resultado -- nenhuma coluna faz isso. O
# que elas fazem e a linha DIZER o que ela e, em vez de parecer evidencia
# dirigida.
#
# `medida_pchembl_min/q1/q3/max` e `medida_n_comparaveis` sao a DISPERSAO dos
# ensaios do alvo que decidiu a faixa: o que a agregacao esconde.
#
# MEDIDO no painel de 126 antibioticos do Orange Book contra Campylobacter
# jejuni: a eritromicina saiu com pchembl 4,36 -- mediana de MIC = 32 ug/mL,
# faixa resistente -- sobre 106 ensaios de min 0,06 / Q1 8 / mediana 32 / Q3 64
# / max 1024 ug/mL, com so 15 dos 106 em <= 0,5. O acervo do ChEMBL para aquele
# alvo e de VIGILANCIA DE RESISTENCIA, nao de isolados selvagens: a mediana
# mede a populacao resistente, nao a atividade do farmaco. Com `max` ela
# publicaria 7,2 e subiria de 5o para 2o lugar.
#
# Nenhuma agregacao e certa sem saber o que o acervo amostrou, e o pipeline nao
# sabe. `medida_pchembl_max` e, de proposito, o numero que a regra `max`
# publicaria: as duas leituras ficam na MESMA linha e a escolha deixa de ser
# invisivel. Em pchembl, onde MAIOR e mais potente -- o inverso da leitura em
# ug/mL.
#
# `medida_n_comparaveis` e o denominador da dispersao, e NAO e
# `medida_n_ensaios`: aquele conta toda linha medida do alvo, inclusive a sem
# pchembl comparavel (ela foi um ensaio). Sem este, os quartis ficam sem
# ancoragem.
#
# `medida_ano` sai separado de `medida_documento` para poder ser lido como
# numero sem partir texto, e nenhum dos dois entra no valor: um ensaio de 2021
# e um de 1992 ordenam igual, e inventar um peso de recencia exigiria uma
# constante que o dado nao calibra.
#
# O bloco do LIGANTE (`sim_top5`, `similar_mais_proximo`, `similar_sim`,
# `similar_pchembl`) responde "por que esta previsao". `p_afirmativo = 0,41`
# sozinho nao diz nada ao leitor: a previsao e leitura de similaridade com o
# que ja se conhece do alvo, e o projeto JA calculava esse eixo para decidir a
# zona (adendo 8) e jogava o numero fora -- nem a similaridade nem o vizinho
# que a produziu chegavam a saida.
#
# `sim_top5` e a media das 5 maiores Tanimoto ECFP4 (o eixo calibrado);
# `similar_sim` e a MAXIMA, de uma molecula so, que e a nomeada em
# `similar_mais_proximo`; `similar_pchembl` e a forca com que AQUELA molecula
# age no alvo. As quatro descrevem o alvo da previsao publicada, com a mesma
# chave da zona, e saem do mesmo calculo.
#
# `previsto_auroc_da_zona` e a AUROC MEDIDA naquela zona (0,6819 em
# `analogo`/`banda`, 0,4987 em `fora`). Vazia em `extrapolado` e
# `indeterminado`, onde nao houve medicao: `extrapolado` ordena junto de `fora`
# por decisao DECLARADA, e emprestar-lhe o 0,4987 publicaria declaracao como
# medicao. Ela sai da mesma zona que a linha publica, nunca de um segundo
# calculo.
#
# Nenhuma das cinco entra na ORDEM: primeiro a coluna, e so depois de medir e
# que o lado do ligante poderia pesar -- o erro do canal negativo (0,806 era
# numero de treino) foi exatamente o inverso disso.
#
# `zona_dominio` sai porque ela MUDA A ORDEM dentro da faixa prevista: sem a
# coluna, duas linhas vizinhas com `p_afirmativo` em ordem invertida
# pareceriam defeito. Ela qualifica a PREVISAO, logo sai sempre que houver
# previsao publicada -- inclusive em linha de faixa medida, onde nao mexe na
# ordem (`faixa.chave` so a consulta nas faixas previstas).

# `lista.tsv` -- o PRODUTO: todos os compostos da lista original numa tabela so,
# na mesma ordem lexicografica do ranking. As mesmas colunas, porque e a mesma
# linha: as duas saidas sao escritas pelo MESMO formatador, a partir da mesma
# estrutura em memoria, para que nao possam divergir.
#
# `ranking.tsv` e `nao_ranqueados.tsv` continuam existindo, disjuntos e com o
# contrato de antes: sao o rastro de auditoria (quem ordena, e quem nao ordena
# com o motivo). `lista.tsv` e a uniao ordenada deles.
#
# Aqui `posicao` e preenchida para TODOS, e nao convida a ler `sem_evidencia`
# como "pior": quem diz o que a linha autoriza e o `veredito`, e a faixa 3 ja
# ordenava por ultimo em `FAIXAS` -- nao houve segunda regra de ordem.
COLUNAS_LISTA = list(COLUNAS_RANKING)

COLUNAS_NAO_RANQUEADOS = [
    "ligante", "ligante_inchikey_parental", "motivo", "faixa",
    "portao_aprovado", "portao_motivos", "procedencia",
]
# Sem `posicao`: quem nao ranqueia nao tem posicao, e uma coluna vazia
# convidaria a ordenar esta tabela como se fosse ranking.

AUSENTE_DO_PORTAO = "ausente"
PORTAO_NAO_CONSULTADO = "nao consultado"
MOTIVO_FAIXA_3 = "sem evidencia em alvo afirmativo"
