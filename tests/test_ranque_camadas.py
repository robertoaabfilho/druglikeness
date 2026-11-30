# -*- coding: utf-8 -*-
"""O escore de associacao alvo-doenca como CAMADA de ordenacao.

Por que este arquivo existe
---------------------------
O escore de associacao do Open Targets era publicado e nao ordenava nada. O
motivo registrado era bom: combina-lo com `pchembl` num numero so exigiria um
peso, e nenhum dado deste projeto calibra esse peso.

Camada nao e peso. A ordem passa a ser

    faixa -> zona de dominio -> valor -> escore de associacao -> inchikey

e cada criterio so e consultado quando o anterior empata. O escore nunca
contradiz a forca da evidencia: ele decide entre compostos que a evidencia NAO
distingue.

Onde isso morde, e nao e raro: `pchembl` tem duas casas, e empate de valor e
comum no canal medido. No painel de GBS, amoxicilina e ampicilina sairam as
duas com 7,07 e meropenem e cefepima as duas com 7,20 -- quatro das 17 linhas
ranqueadas decididas por ordem alfabetica de InChIKey. Depois da mediana, o
empate que sobrou foi `6,78` em duas linhas.

A camada vem DEPOIS do valor, e isso e deliberado. Antes dele, uma evidencia
fraca num alvo muito associado venceria uma evidencia forte num alvo menos
associado -- inverteria a hierarquia de evidencia, que e o objetivo declarado
do pipeline. E discretizar o valor em faixas para o escore morder mais exigiria
uma largura de faixa: a constante que nao se tem.

`alvo_escore_associacao` e publicado porque uma camada que ordena e nao aparece
na tabela e uma ordem que o leitor nao pode conferir.
"""
from mods.evidencias.esquema import TIPO_MEDIDO, TIPO_PREDITO
from mods.ranque.faixa import chave, classificar

A = "CHEMBL228"
B = "CHEMBL222"


def _med(pchembl, *, alvo=A, origem="usuario"):
    return {"tipo_evidencia": TIPO_MEDIDO, "origem_alvo": origem,
            "pchembl": str(pchembl), "alvo": f"alvo {alvo}", "valor": "",
            "alvo_chembl_id": alvo, "alvo_uniprot": "",
            "tipo_alvo": "SINGLE PROTEIN", "relacao": "="}


def _prev(valor, *, alvo=A, origem="usuario"):
    return {"tipo_evidencia": TIPO_PREDITO, "origem_alvo": origem,
            "valor": str(valor), "alvo": f"alvo {alvo}", "pchembl": "",
            "alvo_chembl_id": alvo, "alvo_uniprot": "",
            "tipo_alvo": "SINGLE PROTEIN"}


# A chave do mapa e a mesma de `_chaves_do_alvo`: ("id", <ChEMBL>).
ASSOCIACAO = {("id", A): {"escore": "0.42", "sintoma": "dor neuropatica"},
              ("id", B): {"escore": "0.91", "sintoma": "dor neuropatica"}}


def _classificar(linhas, **kw):
    return classificar(linhas, p_negativo=None,
                       associacao_por_alvo=ASSOCIACAO, **kw)


# ===========================================================================
# A coluna
# ===========================================================================
def test_o_escore_do_alvo_que_decidiu_a_faixa_e_publicado():
    """`alvo_uniprot` e `alvo_procedencia` ja repetem o canal decisor; o escore
    passa a repetir junto, porque e ele que ordena."""
    r = _classificar([_med(8.0)])
    assert r["alvo_escore_associacao"] == "0.42"
    assert r["alvo_medido_escore_associacao"] == "0.42"


def test_o_escore_publicado_e_o_do_canal_que_DECIDIU():
    """Medida num alvo sem escore e previsao noutro COM escore: quem decide a
    faixa e a medida, logo o escore do decisor e vazio -- e nao o da previsao,
    que ordenaria por um alvo que nao decidiu nada."""
    r = classificar([_med(8.0, alvo="CHEMBL999"), _prev(0.9, alvo=B)],
                    p_negativo=None, associacao_por_alvo=ASSOCIACAO)
    assert r["faixa"] == "1a"
    assert r["alvo_escore_associacao"] == ""
    assert r["alvo_previsto_escore_associacao"] == "0.91"


def test_sem_escore_a_coluna_fica_vazia_e_nao_zero():
    """Zero afirmaria 'nenhuma associacao'; vazio diz 'nao veio do Open
    Targets'. A mesma regra do resto da tabela."""
    assert _classificar([_med(8.0, alvo="CHEMBL999")])[
        "alvo_escore_associacao"] == ""


# ===========================================================================
# A camada
# ===========================================================================
def test_empate_de_valor_e_desfeito_pelo_escore_de_associacao():
    """O caso real: duas medidas de 7,07. Antes decidia o InChIKey."""
    maior = _classificar([_med(7.07, alvo=B)])      # escore 0,91
    menor = _classificar([_med(7.07, alvo=A)])      # escore 0,42
    # `ZZZ` vem depois de `AAA` por InChIKey: se o escore nao entrasse, o
    # composto de escore maior perderia por causa do nome.
    assert chave(maior, "ZZZ") < chave(menor, "AAA")


def test_o_escore_nao_vence_a_forca_da_evidencia():
    """A camada e DEPOIS do valor. Evidencia mais forte em alvo menos
    associado continua a frente -- senao o escore inverteria a hierarquia de
    evidencia, que e o objetivo do pipeline."""
    forte_pouco_associado = _classificar([_med(8.5, alvo=A)])
    fraco_muito_associado = _classificar([_med(7.0, alvo=B)])
    assert chave(forte_pouco_associado, "ZZZ") < chave(fraco_muito_associado,
                                                       "AAA")


def test_o_escore_nao_atravessa_faixa():
    """Previsao em alvo de escore 0,91 nao passa a frente de medida em alvo de
    escore 0,42: a faixa e a primeira camada, e procedencia de evidencia nao
    se negocia."""
    medida = _classificar([_med(5.0, alvo=A)])
    previsao = _classificar([_prev(0.99, alvo=B)])
    assert chave(medida, "ZZZ") < chave(previsao, "AAA")


def test_sem_escore_ordena_depois_de_quem_tem():
    """Ausencia de escore nao e escore baixo -- mas a ordenacao precisa de um
    lugar, e o escolhido e DEPOIS de quem tem. Declarado, nao medido: com o
    mesmo valor de evidencia, o alvo que o Open Targets associou a doenca do
    usuario e o mais informativo dos dois."""
    com = _classificar([_med(7.07, alvo=A)])
    sem = _classificar([_med(7.07, alvo="CHEMBL999")])
    assert chave(com, "ZZZ") < chave(sem, "AAA")


def test_a_camada_nao_muda_nada_quando_o_valor_difere():
    """Garantia de que a mudanca e conservadora: fora do empate, a ordem e a
    mesma de antes."""
    a = _classificar([_med(8.0, alvo=A)])
    b = _classificar([_med(7.0, alvo=B)])
    # Os tres primeiros criterios ja separam: a camada do escore nem e lida.
    assert chave(a, "ZZZ")[:3] < chave(b, "AAA")[:3]


def test_faixa_3_nao_tem_escore_e_a_camada_nao_a_desestabiliza():
    r = _classificar([])
    assert r["alvo_escore_associacao"] == ""
    assert chave(r, "AAA") < chave(r, "BBB")
