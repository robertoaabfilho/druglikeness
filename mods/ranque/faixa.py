# -*- coding: utf-8 -*-
"""
faixa.py

Em que faixa de evidencia um composto cai, e com que valor ele ordena
DENTRO dela.

Desenho: `docs/superpowers/specs/2026-11-26-fase3-ranqueamento-design.md`.

As cinco faixas
---------------
    1a  evidencia MEDIDA em alvo de `origem_alvo = usuario`   -> max pchembl
    1b  evidencia MEDIDA em alvo do enriquecimento            -> max pchembl
    2a  so PREVISTA, em alvo do usuario       -> max p x (1 - p_negativo)
    2b  so PREVISTA, em alvo do enriquecimento -> max p x (1 - p_negativo)
    3   nenhuma evidencia em alvo afirmativo  -> NAO ranqueia (valor None)

Tres decisoes que vivem aqui, com o motivo de cada uma
------------------------------------------------------
* **O canal negativo nao multiplica a faixa 1.** `pchembl` e medido e
  `p_negativo` e previsto; multiplica-los poria medido e previsto no mesmo
  numero, o que a etapa 1 proibe. E o ganho medido (AUC 0,806) foi obtido
  inteiramente sobre valores previstos: e um numero da faixa 2, e aplica-lo a
  `pchembl` estenderia a outra grandeza uma regra medida noutra.
* **A procedencia e sub-faixa, nao peso.** O requisito 2 diz que pedir e
  declarar, logo o alvo do usuario vale mais que o do enriquecimento. Dizer
  isso com um peso exigiria uma constante que n = 12 nao calibra; dizer com
  sub-faixa nao exige nenhuma.
* **`max` e nao soma** para agregar varios alvos. Escolha DECLARADA, nao
  medida: no controle de 12, soma da a MESMA AUC de 0,750 que `max` -- o
  conjunto nao discrimina as duas (fixado em `tests/test_ranque_auc.py`). O
  motivo que vale sem medicao: somar probabilidades de alvos diferentes soma
  grandezas que nao se somam, e um composto que acerta cinco alvos fracos
  ultrapassaria um que acerta o alvo certo com forca. O que a medicao REJEITA
  e a CONTAGEM de promiscuidade: AUC 0,583, e a amitriptilina zerada.

Linha medida sem `pchembl`
--------------------------
Caso presente em 1 das 49 linhas medidas do `evidencias_controle.tsv`. Ela nao
e comparavel, logo nao ordena -- mas rebaixar o composto para a faixa 3 diria
"sem evidencia" sobre um composto que FOI medido. Entao ela nao entra no valor,
o composto cai para a faixa prevista se nao houver outra medida comparavel, e
`medida_sem_pchembl` registra o caso.
"""

import math
import statistics

from mods.evidencias.entrada import ORIGENS_DE_ENRIQUECIMENTO
from mods.evidencias.esquema import TIPO_MEDIDO, TIPO_PREDITO
from mods.ranque import dominio

FAIXAS = ("1a", "1b", "2a", "2b", "3")
ORIGENS_DO_USUARIO = ("usuario",)

# `origem_alvo` e o vocabulario da FONTE que trouxe o alvo; a procedencia e o
# vocabulario de quem le a lista final. O mapa traduz um no outro num lugar so.
#
# `reactome` vira `via`, e NAO `interatoma`: pertencer a mesma via do Reactome
# nao e ser vizinho numa rede de interacao proteina-proteina. Um canal de
# interatoma de verdade (STRING, IntAct) nao existe neste pipeline, e rotular a
# via como interatoma faria o leitor crer que existe.
PROCEDENCIA_DO_ALVO = {
    "usuario": "lista",
    "open_targets": "doenca_sintoma",
    "reactome": "via",
}


# Veredito de aplicacao. Token discreto, e nao escore: um escore exigiria
# constantes que o dado nao calibra -- o mesmo motivo pelo qual a procedencia e
# sub-faixa e nao peso.
#
# Os tres vereditos previstos saem da ordem de confiabilidade JA calibrada em
# `dominio._ORDEM`, nao de uma segunda classificacao de zona. Sao tres e nao
# dois porque `indeterminado` fica ENTRE `analogo/banda` e `fora/extrapolado`:
# nao saber nao e a mesma coisa que saber que e azar, e colapsar os dois
# puniria o alvo por falta de bibliografia.
VEREDITO_MEDIDO = "medido"
VEREDITO_CONFIAVEL = "previsto_confiavel"
VEREDITO_SEM_DOMINIO = "previsto_sem_dominio"
VEREDITO_INCERTO = "previsto_incerto"
VEREDITO_SEM_EVIDENCIA = "sem_evidencia"

_VEREDITO_PREVISTO = {0: VEREDITO_CONFIAVEL,
                      1: VEREDITO_SEM_DOMINIO,
                      2: VEREDITO_INCERTO}

_MOTIVO_PREVISTO = {
    VEREDITO_CONFIAVEL: "previsao na zona {zona}, onde o modelo foi medido com "
                        "habilidade (AUROC 0,682)",
    VEREDITO_SEM_DOMINIO: "previsao sem medida de dominio ({zona}): o alvo nao "
                          "tem referencias suficientes para situar o composto",
    VEREDITO_INCERTO: "previsao na zona {zona}, onde o modelo ficou no azar "
                      "(AUROC 0,499)",
}


def procedencia_do_alvo(origem: str) -> str:
    """Traduz `origem_alvo` para a procedencia publicada.

    Origem que o mapa nao conhece sai COMO ESTA, nunca vazia: "nada desaparece
    em silencio" vale aqui tambem -- uma fonte nova apareceria como coluna
    vazia e seria lida como "sem procedencia"."""
    origem = (origem or "").strip()
    return PROCEDENCIA_DO_ALVO.get(origem, origem)

# Os tokens vem do esquema da etapa 1, nao de literais repetidos aqui: foi
# exatamente a divergencia ("previsto" contra "predito") que matou o caminho
# previsto inteiro, sem que a suite visse, porque as fixtures repetiam o token
# errado.
MEDIDO = TIPO_MEDIDO
PREDITO = TIPO_PREDITO


def _numero(texto):
    """float FINITO de uma celula de TSV, ou None.

    Celula vazia, celula com texto e celula com `nan`/`inf` dao o mesmo
    resultado de proposito: as tres significam "nao da para comparar", e e isso
    que decide a faixa.

    O guarda de finitude nao e zelo: `float("nan")` converte, e uma chave `nan`
    rompe a transitividade do `sorted` -- o arquivo publicado sairia numa ordem
    que nao e a ordem das faixas. O gemeo desta funcao na etapa 1
    (`medido.py:_numero`) ja tinha esse guarda; esta copia o havia perdido."""
    try:
        valor = float((texto or "").strip())
    except (TypeError, ValueError):
        return None
    return valor if math.isfinite(valor) else None


def _melhor(linhas, campo):
    """(valor, linha) do maior `campo` comparavel, ou (None, None).

    Devolve tambem a linha para que o alvo que decidiu o valor possa ser
    nomeado na saida -- um escore sem o alvo responsavel nao e auditavel."""
    melhor_valor = None
    melhor_linha = None
    for linha in linhas:
        valor = _numero(linha.get(campo))
        if valor is None:
            continue
        if melhor_valor is None or valor > melhor_valor:
            melhor_valor, melhor_linha = valor, linha
    return melhor_valor, melhor_linha


# Tipos de alvo que sao SISTEMA VIVO: o ensaio mede fenotipo, nao afinidade a
# uma proteina purificada. Vocabulario do ChEMBL (`target_type`), e sao 2.376
# dos 7.676 alvos do modelo: 1.451 `CELL-LINE`, 838 `ORGANISM`, 87 `TISSUE`.
TIPOS_DE_SISTEMA_VIVO = frozenset({"ORGANISM", "CELL-LINE", "TISSUE"})

# O limiar que QUALIFICA a faixa prevista. Da etapa 3, declarado, e registrado
# no manifesto.
#
# Antes `classificar` nao tinha limiar: o critério para `2a` era a EXISTENCIA
# de uma linha prevista em alvo do usuario, e quem decidia essa existencia era
# o `--corte` da ETAPA 1 -- um filtro pos-predicao cujo proposito e tamanho de
# arquivo. A faixa de um composto dependia de um parametro de outra etapa, e o
# mesmo `evidencias.tsv` regerado com outro corte mudava a faixa de todo mundo
# sem nada reclamar. Publicar e qualificar eram a mesma pergunta por acidente.
#
# O padrao e ZERO: toda previsao publicada qualifica.
#
# Eu havia posto 0,1 aqui -- o corte de publicacao da etapa 1 -- supondo que
# isso reproduzisse o comportamento de antes. NAO reproduz, e a suite mostrou:
# as duas AUC medidas do projeto (0,750 sem canal negativo e 0,806 com) sao
# calculadas por `classificar` sobre a fixture do controle de 12, onde a melhor
# previsao da pregabalina entre os 9 alvos pedidos e 0,0217 e a da gabapentina
# e menor ainda. Com limiar 0,1 as duas caem na faixa 3, ficam sem `valor`, e a
# AUC sai `nan`. As medicoes do projeto foram feitas com TODA previsao
# qualificando, e um limiar acima de zero as invalidaria em silencio.
#
# Zero tambem e o que o uso pede: um p de 0,02 e informacao -- distingue-se de
# 0,0001 --, e descartar a ordem dele e jogar fora o eixo que o preditor
# produziu. Quem quiser um piso o declara.
CORTE_FAIXA = 0.0

AGREGACAO_MEDIANA = "mediana"
AGREGACAO_MAXIMA = "max"


def agregacao_do_alvo(tipo_alvo: str) -> str:
    """Qual regra agrega as medidas deste alvo.

    MEDIANA para sistema vivo, MAXIMO para alvo molecular.

    `max` se defende num ensaio dirigido a proteina: entre dois IC50 do mesmo
    alvo, o do ensaio melhor conduzido tende a ser o mais potente. Nao se
    defende em MIC, que e fenotipo de celula inteira -- depende de inoculo,
    meio, tempo e critério de leitura, e `max` escolhe o laboratorio mais
    otimista. MEDIDO no painel de 20 antibioticos contra `Streptococcus
    agalactiae`: para a penicilina G, `max` publicava pchembl 7,32 (UM ensaio
    de 0,016 ug/mL entre 59) contra mediana 0,25 ug/mL -- pchembl 6,13, o valor
    de livro-texto. Dezesseis vezes de diferenca.

    Nao e constante nem parametro novo: `tipo_alvo` ja e publicado pela etapa
    1. Campo vazio cai no MAXIMO -- ausencia de dado nao e motivo para trocar
    a regra de agregacao em silencio.
    """
    return (AGREGACAO_MEDIANA
            if (tipo_alvo or "").strip().upper() in TIPOS_DE_SISTEMA_VIVO
            else AGREGACAO_MAXIMA)


def _mediana(valores: list[float]) -> float:
    ordenados = sorted(valores)
    meio = len(ordenados) // 2
    if len(ordenados) % 2:
        # Valor de uma LINHA real: devolvido como veio, sem arredondar -- a
        # precisao e a da fonte.
        return ordenados[meio]
    # Media dos dois centrais: numero CALCULADO, e o unico caso em que o
    # publicado nao e valor de linha nenhuma. Duas casas, a precisao do
    # pchembl, para nao publicar 6.300000000000001 numa coluna de TSV.
    return round((ordenados[meio - 1] + ordenados[meio]) / 2.0, 2)


def dispersao(valores: list[float]) -> dict:
    """min, Q1, Q3, max e a contagem dos valores comparaveis de UM alvo.

    O que a agregacao esconde. MEDIDO no painel de 126 antibioticos do Orange
    Book contra Campylobacter jejuni: a eritromicina saiu com `pchembl 4,36`
    -- mediana de `MIC = 32 ug/mL`, faixa resistente -- sobre 106 ensaios cuja
    distribuicao e min 0,06 / Q1 8 / mediana 32 / Q3 64 / max 1024 ug/mL, e so
    15 dos 106 estao em <= 0,5. O acervo do ChEMBL para aquele alvo e de
    VIGILANCIA DE RESISTENCIA, nao de isolados selvagens: a mediana mede a
    populacao resistente, nao a atividade intrinseca do farmaco.

    Nenhuma agregacao e certa sem saber o que o acervo amostrou, e o pipeline
    NAO sabe -- o ChEMBL nao traz essa coluna. O que ele pode fazer e publicar
    a dispersao. `max` aqui e, de proposito, exatamente o numero que a regra
    `max` publicaria: as duas leituras ficam na MESMA linha, e a escolha de
    agregacao deixa de ser invisivel.

    Em pchembl, onde MAIOR e mais potente -- logo `max` e o ensaio mais
    favoravel e `min` o menos, o inverso da leitura em ug/mL.

    Com UM valor os quatro coincidem, e isso nao e caso especial escondido:
    celula vazia sugeriria que a dispersao nao foi calculada.

    Quartis por `statistics.quantiles(..., method="inclusive")`: o conjunto e
    o acervo INTEIRO daquele alvo, nao uma amostra dele.
    """
    if not valores:
        return {}
    ordenados = sorted(valores)
    if len(ordenados) == 1:
        q1 = q3 = ordenados[0]
    else:
        q1, _, q3 = statistics.quantiles(ordenados, n=4, method="inclusive")
    return {"min": ordenados[0], "q1": round(q1, 2), "q3": round(q3, 2),
            "max": ordenados[-1], "n": len(ordenados)}


def agregar_medidas(linhas) -> tuple:
    """(valor, linha representativa, regra, valores do alvo) do melhor ALVO.

    A agregacao e POR ALVO, e so depois se escolhe entre alvos. Um maximo
    global sobre a faixa misturava alvos, e a mediana de um conjunto que
    atravessa dois alvos nao e a potencia em nenhum dos dois.

    A linha devolvida e a que a saida CITA. Com `max` ela e a que deu o
    numero, como antes. Com `mediana` o numero pode nao ser o valor de nenhuma
    linha, e a citada e a de pchembl mais PROXIMO do publicado: colar nela o
    texto de um ensaio distante seria citacao falsa, e `medida_agregacao`
    avisa que o numero e agregado.
    """
    por_alvo: dict[tuple, list[tuple[float, dict]]] = {}
    for linha in linhas:
        valor = _numero(linha.get("pchembl"))
        if valor is None:
            continue
        por_alvo.setdefault(_identidade_do_alvo(linha), []).append((valor, linha))

    melhor = (None, None, AGREGACAO_MAXIMA, [])
    for pares in por_alvo.values():
        regra = agregacao_do_alvo(pares[0][1].get("tipo_alvo"))
        valores = [v for v, _ in pares]
        valor = (_mediana(valores) if regra == AGREGACAO_MEDIANA
                 else max(valores))
        # Empate de distancia resolve pelo maior pchembl, que e deterministico
        # -- a ordem das linhas do arquivo nao pode decidir qual ensaio e
        # citado.
        representativa = min(pares, key=lambda p: (abs(p[0] - valor), -p[0]))[1]
        if melhor[0] is None or valor > melhor[0]:
            melhor = (valor, representativa, regra, valores)
    return melhor


def _ou_vazio(valor):
    """None vira celula vazia. Nunca zero: zero afirmaria medida nula onde nao
    houve medida -- a mesma regra do `p_negativo` indeterminado."""
    return "" if valor is None else valor


def _nome_do_alvo(linha) -> str:
    if linha is None:
        return ""
    id_alvo = (linha.get("alvo_chembl_id") or "").strip()
    nome = (linha.get("alvo") or "").strip()
    return f"{id_alvo} {nome}".strip() if id_alvo else nome


def _identidade_do_alvo(linha) -> tuple:
    """Identidade da PROTEINA numa linha de evidencia, em tres niveis.

    A mesma ordem de `entrada._identidade` e de `dominio.carregar_referencias`:
    UniProt, ID do ChEMBL, nome+organismo. As tres tem de concordar, ou o join
    erra em silencio. Aqui ela serve para CONTAR os ensaios do par publicado:
    sem o nivel 1, o mesmo gene rotulado por dois IDs do ChEMBL contaria como
    dois pares de um ensaio em vez de um par de dois.
    """
    uniprot = (linha.get("alvo_uniprot") or "").strip()
    if uniprot:
        return ("uniprot", uniprot)
    id_alvo = (linha.get("alvo_chembl_id") or "").strip()
    if id_alvo:
        return ("id", id_alvo)
    return ("nome", (linha.get("alvo") or "").strip().casefold(),
            (linha.get("organismo") or "").strip().casefold())


def _chaves_do_alvo(linha) -> tuple:
    """Todas as chaves por que o alvo da linha pode ser procurado, da mais
    especifica para a menos.

    `_identidade_do_alvo` devolve UMA chave, a melhor que a LINHA tem; aqui
    sao todas, porque o mapa do outro lado do join pode estar indexado num
    nivel diferente: `alvos_enriquecidos.tsv` nao tem coluna de UniProt, logo
    um alvo com UniProt na linha de evidencia nunca casaria se a busca
    parasse no nivel 1.
    """
    chaves = []
    uniprot = (linha.get("alvo_uniprot") or "").strip()
    if uniprot:
        chaves.append(("uniprot", uniprot))
    id_alvo = (linha.get("alvo_chembl_id") or "").strip()
    if id_alvo:
        chaves.append(("id", id_alvo))
    nome = (linha.get("alvo") or "").strip().casefold()
    if nome:
        chaves.append(("nome", nome,
                       (linha.get("organismo") or "").strip().casefold()))
    return tuple(chaves)


def _associacao(linha, mapa) -> tuple[str, str]:
    """(escore, sintoma) do par alvo-doenca, ou ("", "").

    Vazio e nao zero: zero afirmaria "nenhuma associacao", e o alvo que o
    usuario declarou nao tem escore nenhum porque nao veio do Open Targets --
    ausencia de dado nao e afirmacao. Mesma razao do `p_negativo`
    indeterminado."""
    if not mapa or linha is None:
        return "", ""
    for chave_alvo in _chaves_do_alvo(linha):
        achado = mapa.get(chave_alvo)
        if achado:
            return (str(achado.get("escore") or ""),
                    str(achado.get("sintoma") or ""))
    return "", ""


# O que a medida publicada DIZ, alem de quanto ela vale. `pchembl` sozinho nao
# e auditavel: falta o que o ensaio relatou, em que relacao (`>` e um limite,
# nao uma forca), de que documento e de que ano. As quatro primeiras descrevem
# a MESMA linha que deu o `pchembl` -- colar o texto de um ensaio no numero de
# outro seria citacao falsa.
_DETALHE_DA_MEDIDA = {"medida_relacao": "relacao",
                      "medida_relatada": "atividade_relatada",
                      "medida_documento": "documento",
                      "medida_ano": "ano",
                      # `pchembl` e, por regra, nao calculada. A unica excecao
                      # declarada e a conversao de MIC em ug/mL por massa molar
                      # (ver `mods/evidencias/medido.py`), e um numero derivado
                      # ordena igual a um curado -- logo o leitor tem de poder
                      # separar os dois sem ler prosa.
                      "medida_pchembl_origem": "pchembl_origem",
                      # Varredura de painel ou ensaio dirigido: decide se o
                      # numero merece a mesma leitura. Estava em
                      # `evidencias.tsv` e nao chegava ao produto.
                      "medida_triagem_hts": "triagem_hts"}

# `medida_agregacao` nao sai de um CAMPO da linha: ela diz qual REGRA produziu
# o numero publicado, e por isso e preenchida pelo agregador, nao pelo mapa.


def classificar(linhas: list[dict], *, p_negativo: float | None,
                zona_por_alvo: dict | None = None,
                associacao_por_alvo: dict | None = None,
                vizinho_por_alvo: dict | None = None,
                rastro_por_alvo: dict | None = None,
                corte_faixa: float = CORTE_FAIXA) -> dict:
    """Faixa e valor de UM composto, a partir das linhas de evidencia dele.

    `p_negativo` e o agregado do canal negativo, ou None quando a execucao nao
    tem canal (sem pesos do PP4CKD, SMILES ilegivel, ou `--sem-canal-negativo`).
    None NAO e zero: zero afirmaria "nenhuma atividade indesejada", e ausencia
    de dado nao e afirmacao. Sem canal, a faixa prevista ordena pelo `p` so.

    `zona_por_alvo` mapeia a identidade do alvo -> zona de confiabilidade do
    `mods.ranque.dominio`, para a previsao ESCOLHIDA. A chave e o
    `alvo_uniprot` quando a linha tem um, e o `alvo_chembl_id` quando nao; o
    nome nunca, porque nome nao e identificador -- dois rotulos podem
    compartilhar `pref_name`. Sem ele, a zona fica
    `indeterminado` e o ranking nao muda: a ausencia de medida de dominio nao
    pode virar punicao. Ver `dominio.py` para o que foi medido.

    `associacao_por_alvo` mapeia chave do alvo -> {"escore", "sintoma"}: o
    escore de associacao alvo-doenca do Open Targets, que a etapa 1 ja
    calculava e nenhuma saida da etapa 3 publicava. Ele INFORMA e nao ordena:
    combina-lo com `pchembl` exigiria uma constante que o dado nao calibra, e
    somar um escore de associacao a uma afinidade medida poria duas grandezas
    no mesmo numero.

    `vizinho_por_alvo` mapeia chave do alvo -> o dicionario de
    `dominio.vizinhos`: o LADO DO LIGANTE da previsao -- `sim_top5`, qual
    conhecido do alvo e o mais parecido, quanto, e com que forca ele age ali.
    E a resposta a "por que esta previsao": `p = 0,41` sozinho nao diz nada ao
    leitor, e o projeto ja calculava a similaridade para decidir a zona e
    jogava o numero fora. Ele INFORMA e nao ordena -- primeiro a coluna, e so
    depois de medir e que ela poderia pesar.

    Os DOIS canais saem sempre
    --------------------------
    A pergunta tem duas metades -- que composto tem evidencia medida, e qual e
    a previsao de quem nao tem --, logo os dois canais sao calculados e
    publicados mesmo quando so um deles decide a faixa. Antes esta funcao
    retornava na primeira faixa medida que achava, e a previsao do composto era
    descartada em silencio.

    Isso NAO mistura procedencia: `pchembl` continua recebendo so medida e
    `p_afirmativo` so previsao, e nenhum numero soma os dois. A invariante da
    etapa 1 e sobre o VALOR, nao sobre a existencia da coluna. E a ordem nao
    muda: `valor` e a faixa vem do canal medido quando ele existe, e `chave`
    so consulta a zona de dominio nas faixas previstas.
    """
    por_faixa = {}
    for faixa, tipo, origens in (("1a", MEDIDO, ORIGENS_DO_USUARIO),
                                 ("1b", MEDIDO, ORIGENS_DE_ENRIQUECIMENTO),
                                 ("2a", PREDITO, ORIGENS_DO_USUARIO),
                                 ("2b", PREDITO, ORIGENS_DE_ENRIQUECIMENTO)):
        por_faixa[faixa] = [
            l for l in linhas
            if (l.get("tipo_evidencia") or "").strip() == tipo
            and (l.get("origem_alvo") or "").strip() in origens]

    medidas = por_faixa["1a"] + por_faixa["1b"]
    sem_pchembl = any(_numero(l.get("pchembl")) is None for l in medidas)

    resultado = {"faixa": "3", "valor": None, "alvo": "", "p_afirmativo": "",
                 "pchembl": "", "medida_sem_pchembl": "sim" if sem_pchembl else "",
                 "zona_dominio": "", "observacao": "",
                 "alvo_medido": "", "alvo_previsto": "", "valor_previsto": "",
                 "alvo_uniprot": "", "alvo_procedencia": "",
                 "alvo_escore_associacao": "",
                 "alvo_via_origem": "", "alvo_semente": "",
                 "alvo_medido_uniprot": "", "alvo_medido_procedencia": "",
                 "alvo_previsto_uniprot": "", "alvo_previsto_procedencia": "",
                 "veredito": VEREDITO_SEM_EVIDENCIA, "veredito_motivo": "",
                 "medida_relacao": "", "medida_relatada": "",
                 "medida_documento": "", "medida_ano": "",
                 "medida_pchembl_origem": "", "medida_agregacao": "",
                 "medida_triagem_hts": "",
                 "medida_pchembl_min": "", "medida_pchembl_q1": "",
                 "medida_pchembl_q3": "", "medida_pchembl_max": "",
                 "medida_n_comparaveis": "",
                 # Vazio e nao 0: a contagem so existe se houver medida, e um
                 # zero numa coluna de contagem convida a somar.
                 "medida_n_ensaios": "",
                 "alvo_medido_escore_associacao": "", "alvo_medido_sintoma": "",
                 "alvo_previsto_escore_associacao": "",
                 "alvo_previsto_sintoma": "",
                 "sim_top5": "", "similar_mais_proximo": "",
                 "similar_sim": "", "similar_pchembl": "",
                 "previsto_auroc_da_zona": ""}

    faixa_medida = pchembl = None
    linha_medida = linha_prevista = None
    for faixa in ("1a", "1b"):
        pchembl, linha, regra, valores = agregar_medidas(por_faixa[faixa])
        if pchembl is not None:
            faixa_medida = faixa
            # Guardada para o rastro: `linha` e reaproveitada pelo bloco da
            # previsao mais abaixo, e o rastro publicado e o do canal DECISOR.
            linha_medida = linha
            d = dispersao(valores)
            resultado.update(
                pchembl=pchembl, medida_agregacao=regra,
                medida_pchembl_min=d["min"], medida_pchembl_q1=d["q1"],
                medida_pchembl_q3=d["q3"], medida_pchembl_max=d["max"],
                medida_n_comparaveis=d["n"],
                alvo_medido=_nome_do_alvo(linha),
                alvo_medido_uniprot=(linha.get("alvo_uniprot") or "").strip(),
                alvo_medido_procedencia=procedencia_do_alvo(
                    linha.get("origem_alvo")))
            resultado.update(
                {coluna: (linha.get(campo) or "").strip()
                 for coluna, campo in _DETALHE_DA_MEDIDA.items()})
            # Conta sobre TODAS as linhas medidas do mesmo alvo, inclusive de
            # sub-faixa diferente e inclusive a sem `pchembl` comparavel: ela
            # foi um ensaio. O que ela nao faz e ordenar.
            identidade = _identidade_do_alvo(linha)
            resultado["medida_n_ensaios"] = sum(
                1 for l in medidas if _identidade_do_alvo(l) == identidade)
            escore, sintoma = _associacao(linha, associacao_por_alvo)
            resultado.update(alvo_medido_escore_associacao=escore,
                             alvo_medido_sintoma=sintoma)
            break

    # PUBLICAR e QUALIFICAR sao perguntas separadas, e a escolha da linha
    # publicada acontece ANTES do limiar:
    #
    # * a sub-faixa e PROCEDENCIA, nao valor, entao `2a` vence `2b` sempre que
    #   qualifica -- mesmo com p menor;
    # * se `2a` nao qualifica e `2b` qualifica, a faixa e `2b`, e as colunas
    #   descrevem a linha do enriquecimento, que e a que de fato ordena;
    # * se nenhuma qualifica, a faixa e 3 e as colunas descrevem a melhor
    #   previsao em alvo SEU, quando existe -- e ela que responde a pergunta
    #   do usuario, mesmo valendo 0,004.
    #
    # Antes isto era um laco com `break` na primeira sub-faixa que tivesse
    # QUALQUER linha, o que bastava porque a existencia da linha era o
    # critério. Com todos os pares publicados, `2a` tem sempre linha, e o
    # `break` tornaria `2b` inalcancavel -- nao por decisao, mas por acidente.
    candidatos = []
    for faixa in ("2a", "2b"):
        p, linha = _melhor(por_faixa[faixa], "valor")
        if p is not None:
            candidatos.append((faixa, p, linha))

    faixa_prevista = valor_previsto = None
    escolhido = next((c for c in candidatos if c[1] >= corte_faixa), None)
    if escolhido is None:
        escolhido = candidatos[0] if candidatos else None
    else:
        faixa_prevista = escolhido[0]
        valor_previsto = (escolhido[1] if p_negativo is None
                          else escolhido[1] * (1.0 - p_negativo))

    if escolhido is not None:
        _faixa_do_candidato, p, linha = escolhido
        linha_prevista = linha
        # A zona NAO entra no valor: ela desempata depois, em `chave`.
        # Multiplicar o `p` por um fator de confiabilidade exigiria uma
        # constante que o dado nao calibra -- o mesmo motivo pelo qual a
        # procedencia e sub-faixa e nao peso.
        # A chave do join e a identidade da proteina: UniProt quando a linha
        # traz um, ID do ChEMBL quando nao. A mesma ordem de
        # `entrada._identidade` e de `dominio.carregar_referencias` -- as tres
        # tem de concordar, ou o join erra em silencio: a zona sai
        # `indeterminado` e nada reclama, porque ausencia de medida de dominio
        # e um estado legitimo.
        chave_alvo = ((linha.get("alvo_uniprot") or "").strip()
                      or (linha.get("alvo_chembl_id") or "").strip())
        resultado.update(
            p_afirmativo=p, valor_previsto=_ou_vazio(valor_previsto),
            alvo_previsto=_nome_do_alvo(linha),
            alvo_previsto_uniprot=(linha.get("alvo_uniprot") or "").strip(),
            alvo_previsto_procedencia=procedencia_do_alvo(
                linha.get("origem_alvo")),
            zona_dominio=(zona_por_alvo or {}).get(
                chave_alvo, dominio.INDETERMINADO))
        escore, sintoma = _associacao(linha, associacao_por_alvo)
        resultado.update(alvo_previsto_escore_associacao=escore,
                         alvo_previsto_sintoma=sintoma)
        # O lado do ligante, no MESMO alvo da previsao escolhida, e com a
        # mesma chave da zona -- as duas vem do mesmo `sim_top5`.
        vizinho = (vizinho_por_alvo or {}).get(chave_alvo) or {}
        resultado.update(
            sim_top5=_ou_vazio(vizinho.get("sim_top5")),
            similar_sim=_ou_vazio(vizinho.get("similar_sim")),
            similar_mais_proximo=vizinho.get("mais_proximo") or "",
            similar_pchembl=_ou_vazio(vizinho.get("pchembl")),
            # UMA fonte: a AUROC sai da zona que esta linha publica. Se
            # pudesse discordar dela, a linha diria azar mostrando
            # habilidade ao lado.
            previsto_auroc_da_zona=_ou_vazio(
                dominio.auroc_da_zona(resultado["zona_dominio"])))

    # A faixa e o valor que ORDENAM: o canal medido manda quando existe.
    # O bloco de colunas do alvo (`alvo_uniprot`, `alvo_procedencia`) descreve
    # o alvo que DECIDIU a faixa; o rastro dos dois canais fica em
    # `alvo_medido` e `alvo_previsto`, que podem ser proteinas diferentes.
    # O rastro do ALVO acompanha o canal que DECIDIU, como `alvo_uniprot` e
    # `alvo_procedencia`: `via_origem` e `alvo_semente` dizem por qual via do
    # Reactome o alvo entrou e de qual semente. Sem eles, `alvo_procedencia =
    # via` e curto demais para o peso que carrega -- MEDIDO no painel de GBS,
    # 125 de 126 linhas decidiam por alvo de via e a tabela nao dizia por onde.
    #
    # Alvo DECLARADO nao tem via nem semente, e a celula vazia e a resposta
    # certa: nao e dado faltando, e dado que nao existe.
    def _rastro(linha) -> dict:
        if linha is None or not rastro_por_alvo:
            return {}
        for chave_alvo in _chaves_do_alvo(linha):
            achado = rastro_por_alvo.get(chave_alvo)
            if achado:
                return achado
        return {}

    if faixa_medida is not None:
        rastro = _rastro(linha_medida)
        resultado.update(
            alvo_via_origem=(rastro.get("via_origem") or ""),
            alvo_semente=(rastro.get("alvo_semente") or ""))
        resultado.update(
            faixa=faixa_medida, valor=pchembl, alvo=resultado["alvo_medido"],
            alvo_uniprot=resultado["alvo_medido_uniprot"],
            alvo_procedencia=resultado["alvo_medido_procedencia"],
            alvo_escore_associacao=resultado["alvo_medido_escore_associacao"],
            veredito=VEREDITO_MEDIDO,
            veredito_motivo=("evidencia medida em "
                             f"{resultado['alvo_medido']}"))
    elif faixa_prevista is not None:
        rastro = _rastro(linha_prevista)
        resultado.update(
            alvo_via_origem=(rastro.get("via_origem") or ""),
            alvo_semente=(rastro.get("alvo_semente") or ""))
        zona = resultado["zona_dominio"]
        veredito = _VEREDITO_PREVISTO[dominio.ordem(zona)]
        resultado.update(
            faixa=faixa_prevista, valor=valor_previsto,
            alvo=resultado["alvo_previsto"],
            alvo_uniprot=resultado["alvo_previsto_uniprot"],
            alvo_procedencia=resultado["alvo_previsto_procedencia"],
            alvo_escore_associacao=resultado[
                "alvo_previsto_escore_associacao"],
            veredito=veredito,
            veredito_motivo=_MOTIVO_PREVISTO[veredito].format(zona=zona))
        if p_negativo is None:
            resultado["observacao"] = "sem canal negativo"
    else:
        resultado["veredito_motivo"] = "sem evidencia em alvo afirmativo"
        if sem_pchembl:
            resultado["observacao"] = "so medida nao comparavel"
    return resultado


def chave(resultado: dict, inchikey: str) -> tuple:
    """Chave ASCENDENTE de ordenacao: `sorted(..., key=...)` sem `reverse`.

    CAMADAS, nesta ordem:

        faixa -> zona de dominio -> valor -> escore de associacao -> inchikey

    Cada criterio so e consultado quando o anterior empata. O `inchikey` fecha
    para que o empate seja estavel: sem ele, duas execucoes sobre a mesma
    entrada podem dar arquivos diferentes, e a repeticao byte a byte deixa de
    valer.

    O ESCORE DE ASSOCIACAO alvo-doenca entra como camada, e nao como peso:
    combina-lo com `pchembl` num numero so exigiria uma constante que o dado
    nao calibra. Ele vem DEPOIS do valor de proposito -- antes dele, uma
    evidencia fraca num alvo muito associado venceria uma evidencia forte num
    alvo menos associado, invertendo a hierarquia de evidencia que e o objetivo
    do pipeline. E discretizar o valor em faixas, para o escore morder mais,
    exigiria uma largura de faixa: a mesma constante que falta.

    Empate de `valor` nao e raro: `pchembl` tem duas casas. No painel de GBS,
    amoxicilina e ampicilina sairam as duas com 7,07 e meropenem e cefepima as
    duas com 7,20 -- quatro das 17 linhas ranqueadas decididas por ordem
    alfabetica de InChIKey. O escore e do alvo que DECIDIU a faixa, e sai
    publicado em `alvo_escore_associacao`: uma camada que ordena e nao aparece
    na tabela e uma ordem que o leitor nao pode conferir.

    Sem escore ordena DEPOIS de quem tem, por decisao DECLARADA e nao medida:
    ausencia de escore nao e escore baixo, mas a ordenacao precisa de um lugar,
    e com o mesmo valor de evidencia o alvo que o Open Targets associou a
    doenca do usuario e o mais informativo dos dois.

    A ordem do dominio vem DEPOIS da faixa e ANTES do valor: dentro da mesma
    faixa prevista, uma previsao na zona onde o modelo foi medido com
    habilidade (AUROC 0,682) ordena acima de uma na zona onde ele ficou no
    azar (0,499), por maior que seja o `p` desta. Fora das faixas previstas a
    ordem e constante, logo nao altera nada: evidencia medida nao depende do
    dominio do modelo.

    Ascendente, e nao descendente com o `inchikey` invertido, porque inverter
    a string caractere a caractere para manter o desempate crescente seria
    codigo sem leitor.
    """
    valor = resultado.get("valor")
    prevista = resultado["faixa"] in ("2a", "2b")
    escore = _numero(resultado.get("alvo_escore_associacao"))
    return (FAIXAS.index(resultado["faixa"]),
            dominio.ordem(resultado.get("zona_dominio")) if prevista else 0,
            float("inf") if valor is None else -float(valor),
            float("inf") if escore is None else -escore,
            inchikey or "")
