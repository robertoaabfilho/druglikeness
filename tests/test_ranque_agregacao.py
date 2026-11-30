# -*- coding: utf-8 -*-
"""Como as varias medidas do MESMO alvo viram um numero so.

Por que este arquivo existe
---------------------------
`max pchembl` era a regra para toda medida, e com ensaio dirigido a proteina
ela se defende: entre dois IC50 do mesmo alvo, o do ensaio melhor conduzido
tende a ser o mais potente, e o maximo e o mais informativo.

Com medida de CELULA INTEIRA ela nao se defende. MIC e fenotipo: depende de
inoculo, meio, tempo e critério de leitura, e `max` escolhe o laboratorio mais
otimista. MEDIDO no painel de 20 antibioticos contra `Streptococcus
agalactiae`: para a penicilina G, `max` publicava pchembl 7,32 -- UM ensaio de
0,016 ug/mL entre 59 --, contra mediana 0,25 ug/mL (pchembl 6,13), que e o
valor de livro-texto. Dezesseis vezes de diferenca. Com a mediana a penicilina
foi de 3o para 12o lugar.

A regra passa a depender do TIPO DO ALVO, que ja esta na tabela (`tipo_alvo`):
sistema vivo (`ORGANISM`, `CELL-LINE`, `TISSUE`) agrega por MEDIANA; alvo
molecular agrega por MAXIMO. Nao e constante nova nem parametro: e um campo
que a etapa 1 ja publica.

A agregacao e POR ALVO, e so depois se escolhe entre alvos. Antes era um
maximo global sobre todas as linhas da faixa, o que misturava alvos: a mediana
de um conjunto que atravessa dois alvos nao e a potencia em nenhum dos dois.
"""
from mods.evidencias.esquema import TIPO_MEDIDO
from mods.ranque.faixa import classificar

ORGANISMO = "ORGANISM"
PROTEINA = "SINGLE PROTEIN"


def _med(pchembl, *, alvo="CHEMBL614622", tipo_alvo=ORGANISMO,
         origem="usuario", **extra):
    linha = {"tipo_evidencia": TIPO_MEDIDO, "origem_alvo": origem,
             "pchembl": "" if pchembl is None else str(pchembl),
             "alvo": "Streptococcus agalactiae", "alvo_chembl_id": alvo,
             "alvo_uniprot": "", "tipo_alvo": tipo_alvo, "valor": "",
             "relacao": "=", "atividade_relatada": f"MIC (p={pchembl})"}
    linha.update(extra)
    return linha


# ===========================================================================
# Sistema vivo: mediana
# ===========================================================================
def test_medida_de_organismo_agrega_pela_mediana():
    """Cinco MIC: 5,0 / 6,0 / 6,1 / 6,2 / 7,6. `max` publicaria 7,6 -- o
    ensaio mais favoravel de cinco. A mediana publica 6,1."""
    r = classificar([_med(v) for v in (5.0, 6.0, 6.1, 6.2, 7.6)],
                    p_negativo=None)
    assert r["faixa"] == "1a"
    assert r["pchembl"] == 6.1
    assert r["medida_agregacao"] == "mediana"
    assert r["medida_n_ensaios"] == 5


def test_a_mediana_de_numero_par_de_ensaios_e_a_media_dos_dois_centrais():
    r = classificar([_med(v) for v in (6.0, 6.2, 6.4, 7.0)], p_negativo=None)
    assert r["pchembl"] == 6.3


def test_linha_de_cultura_de_celula_e_de_tecido_tambem_sao_sistema_vivo():
    """`CELL-LINE` e `TISSUE` medem fenotipo, como `ORGANISM`: 1.451 e 87
    alvos do modelo. Tratar os tres igual e o que impede a regra de valer so
    para bacteria."""
    for tipo in ("CELL-LINE", "TISSUE"):
        r = classificar([_med(v, tipo_alvo=tipo) for v in (5.0, 6.0, 9.0)],
                        p_negativo=None)
        assert r["pchembl"] == 6.0, tipo
        assert r["medida_agregacao"] == "mediana", tipo


def test_um_unico_ensaio_de_organismo_publica_o_proprio_valor():
    """Mediana de um elemento e ele mesmo. O que a coluna diz e qual REGRA
    valeu, nao se houve varios ensaios -- `medida_n_ensaios` diz isso."""
    r = classificar([_med(6.13)], p_negativo=None)
    assert r["pchembl"] == 6.13
    assert r["medida_agregacao"] == "mediana" and r["medida_n_ensaios"] == 1


# ===========================================================================
# Alvo molecular: maximo, como antes
# ===========================================================================
def test_medida_em_proteina_segue_no_maximo():
    r = classificar([_med(v, alvo="CHEMBL233", tipo_alvo=PROTEINA)
                     for v in (7.0, 8.2, 7.5)], p_negativo=None)
    assert r["pchembl"] == 8.2
    assert r["medida_agregacao"] == "max"


def test_tipo_de_alvo_ausente_cai_no_maximo():
    """Vazio nao e `ORGANISM`. Sem o campo, a regra antiga vale -- mudar de
    agregacao por falta de dado trocaria o numero em silencio."""
    r = classificar([_med(v, tipo_alvo="") for v in (7.0, 8.2)],
                    p_negativo=None)
    assert r["pchembl"] == 8.2 and r["medida_agregacao"] == "max"


# ===========================================================================
# A agregacao e POR ALVO
# ===========================================================================
def test_cada_alvo_agrega_separado_e_so_depois_se_escolhe_entre_alvos():
    """Um maximo global sobre a faixa misturaria os dois alvos. A potencia no
    organismo e a mediana DELE (6,0); na proteina e o maximo DELA (7,0); entre
    os dois, ganha a proteina, e e ela que a linha nomeia."""
    linhas = ([_med(v) for v in (5.0, 6.0, 9.5)]
              + [_med(v, alvo="CHEMBL4295618", tipo_alvo=PROTEINA)
                 for v in (6.5, 7.0)])
    r = classificar(linhas, p_negativo=None)
    assert r["pchembl"] == 7.0
    assert r["medida_agregacao"] == "max"
    assert "CHEMBL4295618" in r["alvo_medido"]


def test_o_organismo_ganha_quando_a_mediana_dele_e_maior():
    linhas = ([_med(v) for v in (7.4, 7.5, 7.6)]
              + [_med(v, alvo="CHEMBL4295618", tipo_alvo=PROTEINA)
                 for v in (6.0, 6.5)])
    r = classificar(linhas, p_negativo=None)
    assert r["pchembl"] == 7.5 and r["medida_agregacao"] == "mediana"
    assert "CHEMBL614622" in r["alvo_medido"]


# ===========================================================================
# O ensaio que a linha CITA
# ===========================================================================
def test_a_mediana_cita_o_ensaio_representativo_e_nao_um_qualquer():
    """Com `max`, o bloco `medida_*` descrevia a linha que DEU o numero. A
    mediana pode nao ser o valor de nenhuma linha, e colar nela o texto de um
    ensaio distante seria citacao falsa. A linha citada e a de pchembl mais
    PROXIMO do publicado, e `medida_agregacao` avisa que o numero e agregado."""
    linhas = [_med(5.0, atividade_relatada="MIC = 10 ug.mL-1"),
              _med(6.1, atividade_relatada="MIC = 0.25 ug.mL-1"),
              _med(7.6, atividade_relatada="MIC = 0.016 ug.mL-1")]
    r = classificar(linhas, p_negativo=None)
    assert r["pchembl"] == 6.1
    assert r["medida_relatada"] == "MIC = 0.25 ug.mL-1"


def test_sem_medida_a_coluna_de_agregacao_fica_vazia():
    """Vazio e nao `max`: dizer `max` afirmaria que houve agregacao."""
    assert classificar([], p_negativo=None)["medida_agregacao"] == ""
    prevista = {"tipo_evidencia": "predito", "origem_alvo": "usuario",
                "valor": "0.4", "alvo_chembl_id": "CHEMBL614622",
                "alvo": "GBS", "alvo_uniprot": "", "pchembl": ""}
    assert classificar([prevista], p_negativo=None)["medida_agregacao"] == ""


# ===========================================================================
# A dispersao: o que a agregacao esconde
# ===========================================================================
# MEDIDO no painel de 126 antibioticos do Orange Book contra Campylobacter
# jejuni: a eritromicina saiu em 5o lugar com `pchembl 4,36` -- mediana de
# `MIC = 32 ug/mL`, faixa resistente -- sobre 106 ensaios comparaveis cuja
# distribuicao e
#
#     min 0,06   Q1 8   mediana 32   Q3 64   max 1024 ug/mL
#     <= 0,5 ug/mL: 15 de 106
#
# O acervo do ChEMBL para esse alvo e de VIGILANCIA DE RESISTENCIA, nao de
# isolados selvagens: a mediana mede a populacao resistente, nao a atividade
# intrinseca do farmaco. Com `max` a eritromicina publicaria pchembl 7,2 (o
# ensaio de 0,06) e iria a 2o lugar.
#
# Nenhuma das duas agregacoes e certa sem saber o que o acervo amostrou, e o
# pipeline NAO sabe -- o ChEMBL nao traz essa coluna. O que ele pode fazer e
# publicar a dispersao, e e isso que estas colunas sao. `medida_pchembl_max` e,
# de proposito, exatamente o numero que a regra `max` publicaria: as duas
# leituras ficam na MESMA linha, e a escolha deixa de ser invisivel.
def test_a_dispersao_do_alvo_que_decidiu_e_publicada():
    r = classificar([_med(v) for v in (4.0, 5.0, 6.0, 7.0, 8.0)],
                    p_negativo=None)
    assert r["pchembl"] == 6.0                   # mediana
    assert r["medida_pchembl_min"] == 4.0
    assert r["medida_pchembl_max"] == 8.0
    assert r["medida_pchembl_q1"] == 5.0
    assert r["medida_pchembl_q3"] == 7.0
    assert r["medida_n_comparaveis"] == 5


def test_o_maximo_publicado_e_o_que_a_regra_antiga_daria():
    """A leitura que a coluna existe para permitir: ver, na mesma linha, o
    numero que a mediana escolheu e o que `max` teria escolhido."""
    r = classificar([_med(v) for v in (4.36, 7.22)], p_negativo=None)
    assert r["medida_agregacao"] == "mediana"
    assert r["medida_pchembl_max"] == 7.22


def test_um_ensaio_so_nao_tem_dispersao_e_os_quatro_valores_coincidem():
    """Nao e caso especial escondido: com um ensaio, min = Q1 = Q3 = max = o
    valor. Celula vazia sugeriria que a dispersao nao foi calculada."""
    r = classificar([_med(6.13)], p_negativo=None)
    for coluna in ("medida_pchembl_min", "medida_pchembl_q1",
                   "medida_pchembl_q3", "medida_pchembl_max"):
        assert r[coluna] == 6.13, coluna
    assert r["medida_n_comparaveis"] == 1


def test_a_dispersao_sai_tambem_quando_a_agregacao_e_maxima():
    """Alvo molecular agrega por `max`, e a dispersao informa igual: um IC50
    de 8,2 sobre um conjunto que vai de 5,0 a 8,2 nao e a mesma afirmacao que
    um 8,2 isolado."""
    r = classificar([_med(v, tipo_alvo=PROTEINA, alvo="CHEMBL233")
                     for v in (5.0, 7.0, 8.2)], p_negativo=None)
    assert r["pchembl"] == 8.2 and r["medida_agregacao"] == "max"
    assert r["medida_pchembl_min"] == 5.0
    assert r["medida_pchembl_max"] == 8.2
    assert r["medida_n_comparaveis"] == 3


def test_a_dispersao_e_do_alvo_DECISOR_e_nao_de_todos():
    """Misturar alvos daria uma faixa que nao descreve a potencia em nenhum
    deles -- o mesmo motivo pelo qual a agregacao passou a ser por alvo."""
    linhas = ([_med(v, alvo="CHEMBL614622") for v in (5.0, 5.1, 5.2)]
              + [_med(v, alvo="CHEMBL233", tipo_alvo=PROTEINA)
                 for v in (8.0, 9.0)])
    r = classificar(linhas, p_negativo=None)
    assert "CHEMBL233" in r["alvo_medido"]
    assert r["medida_pchembl_min"] == 8.0 and r["medida_pchembl_max"] == 9.0
    assert r["medida_n_comparaveis"] == 2


def test_o_numero_de_comparaveis_nao_e_o_numero_de_ensaios():
    """`medida_n_ensaios` conta TODA linha medida do alvo, inclusive a sem
    pchembl comparavel -- ela foi um ensaio. A dispersao so pode ser calculada
    sobre as comparaveis, e sem este denominador os quartis ficam sem
    ancoragem."""
    linhas = [_med(5.0), _med(6.0), _med(None)]
    r = classificar(linhas, p_negativo=None)
    assert r["medida_n_ensaios"] == 3
    assert r["medida_n_comparaveis"] == 2


def test_sem_medida_as_colunas_de_dispersao_ficam_vazias():
    r = classificar([], p_negativo=None)
    for coluna in ("medida_pchembl_min", "medida_pchembl_q1",
                   "medida_pchembl_q3", "medida_pchembl_max",
                   "medida_n_comparaveis"):
        assert r[coluna] == "", coluna
