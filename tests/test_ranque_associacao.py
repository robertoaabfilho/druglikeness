# -*- coding: utf-8 -*-
"""O escore de associacao alvo-doenca chega a linha publicada.

Por que isto existe
-------------------
A pergunta do produto e a aplicacao de um composto a uma DOENCA ou SINTOMA. O
Open Targets publica, por par alvo-doenca, o escore de associacao, e a etapa 1
ja o escrevia em `alvos_enriquecidos.tsv` -- onde ele morria: a etapa 3 lia
aquele arquivo so para saber QUAIS alvos sao afirmativos, e o numero mais
proximo da pergunta do usuario nao aparecia em saida nenhuma.

Um canal cada, e nao um so
--------------------------
O escore e propriedade do ALVO, e os dois canais podem ser proteinas
diferentes. Publica-lo so para o alvo que decidiu a faixa apagaria justamente o
caso mais util: composto com medida no alvo da LISTA (que nao tem escore de
doenca nenhum, porque nao veio do Open Targets) e previsao num alvo da doenca
(que tem). A coluna sairia vazia exatamente onde ela responde a pergunta.

O sintoma sai junto porque `0,42` sem saber de que doenca nao e legivel: a
lista do usuario pode ter varios sintomas, e o escore e de um par.
"""
from mods.evidencias.esquema import TIPO_MEDIDO, TIPO_PREDITO
from mods.ranque.faixa import classificar

_OPRM1 = "CHEMBL233"
_SERT = "CHEMBL228"


def _med(pchembl=8.2, alvo=_OPRM1, origem="usuario", **extra):
    linha = {"tipo_evidencia": TIPO_MEDIDO, "origem_alvo": origem,
             "pchembl": str(pchembl), "alvo": "receptor opioide mu",
             "alvo_chembl_id": alvo, "alvo_uniprot": "", "organismo": "",
             "valor": ""}
    linha.update(extra)
    return linha


def _prev(valor=0.7, alvo=_SERT, origem="open_targets", **extra):
    linha = {"tipo_evidencia": TIPO_PREDITO, "origem_alvo": origem,
             "valor": str(valor), "alvo": "transportador de serotonina",
             "alvo_chembl_id": alvo, "alvo_uniprot": "", "organismo": "",
             "valor_bruto": ""}
    linha["pchembl"] = ""
    linha.update(extra)
    return linha


_ASSOC = {("id", _SERT): {"escore": "0.42", "sintoma": "dor neuropatica"},
          ("id", _OPRM1): {"escore": "0.77", "sintoma": "dor cronica"}}


def test_o_escore_sai_no_canal_previsto():
    r = classificar([_prev()], p_negativo=None, associacao_por_alvo=_ASSOC)
    assert r["alvo_previsto_escore_associacao"] == "0.42"
    assert r["alvo_previsto_sintoma"] == "dor neuropatica"


def test_o_escore_sai_no_canal_medido():
    r = classificar([_med()], p_negativo=None, associacao_por_alvo=_ASSOC)
    assert r["alvo_medido_escore_associacao"] == "0.77"
    assert r["alvo_medido_sintoma"] == "dor cronica"


def test_os_dois_canais_levam_o_escore_do_PROPRIO_alvo():
    """O caso que motiva as quatro colunas: medida num alvo, previsao noutro."""
    r = classificar([_med(), _prev()], p_negativo=None,
                    associacao_por_alvo=_ASSOC)
    assert r["faixa"] == "1a"
    assert r["alvo_medido_escore_associacao"] == "0.77"
    assert r["alvo_previsto_escore_associacao"] == "0.42"


def test_alvo_fora_do_mapa_sai_vazio():
    """Alvo da lista do usuario nao tem associacao com doenca nenhuma: vazio.

    Vazio e nao zero -- zero afirmaria "nenhuma associacao medida", e ausencia
    de dado nao e afirmacao. E a mesma razao do `p_negativo` indeterminado."""
    r = classificar([_med(alvo="CHEMBL_DESCONHECIDO")], p_negativo=None,
                    associacao_por_alvo=_ASSOC)
    assert r["alvo_medido_escore_associacao"] == ""
    assert r["alvo_medido_sintoma"] == ""


def test_sem_mapa_nenhum_as_colunas_existem_vazias():
    """Execucao sem `--alvos`: a coluna nao pode deixar de existir, ou o
    cabecalho da saida mudaria conforme o argumento."""
    r = classificar([_med(), _prev()], p_negativo=None)
    assert r["alvo_medido_escore_associacao"] == ""
    assert r["alvo_previsto_escore_associacao"] == ""


def test_a_chave_prefere_uniprot_e_cai_para_o_id():
    """Mesma ordem de identidade dos outros joins da etapa."""
    assoc = {("uniprot", "P31645"): {"escore": "0.9", "sintoma": "depressao"},
             ("id", _SERT): {"escore": "0.42", "sintoma": "dor neuropatica"}}
    por_uniprot = classificar([_prev(alvo_uniprot="P31645")], p_negativo=None,
                              associacao_por_alvo=assoc)
    por_id = classificar([_prev()], p_negativo=None,
                         associacao_por_alvo=assoc)
    assert por_uniprot["alvo_previsto_escore_associacao"] == "0.9"
    assert por_id["alvo_previsto_escore_associacao"] == "0.42"


def test_a_chave_cai_para_nome_mais_organismo():
    assoc = {("nome", "transportador de serotonina", "homo sapiens"):
             {"escore": "0.31", "sintoma": "ansiedade"}}
    r = classificar([_prev(alvo_chembl_id="", organismo="Homo sapiens")],
                    p_negativo=None, associacao_por_alvo=assoc)
    assert r["alvo_previsto_escore_associacao"] == "0.31"


def test_o_escore_nao_muda_faixa_valor_nem_veredito():
    """Ele informa; nao ordena. Ordenar por ele exigiria uma constante de
    combinacao com `pchembl` que o dado nao calibra."""
    com = classificar([_med(), _prev()], p_negativo=None,
                      associacao_por_alvo=_ASSOC)
    sem = classificar([_med(), _prev()], p_negativo=None)
    for campo in ("faixa", "valor", "pchembl", "p_afirmativo", "veredito",
                  "zona_dominio"):
        assert com[campo] == sem[campo], campo


def test_faixa_3_sai_com_as_colunas_vazias():
    r = classificar([], p_negativo=None, associacao_por_alvo=_ASSOC)
    assert r["alvo_medido_escore_associacao"] == ""
    assert r["alvo_previsto_sintoma"] == ""
