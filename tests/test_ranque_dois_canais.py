# -*- coding: utf-8 -*-
"""Os dois canais saem SEMPRE: o medido e o previsto, em colunas separadas.

Por que isto existe
-------------------
A pergunta que o pipeline responde tem duas metades: que compostos tem
evidencia MEDIDA de agir sobre os alvos, e -- para os que nao tem -- qual e a
PREVISAO de atividade deles. Entregar as duas exige publicar as duas.

Ate aqui `classificar` retornava na primeira faixa medida que encontrasse, e o
canal previsto do mesmo composto nunca era calculado: `p_afirmativo` saia vazio
em toda linha de faixa 1. Logo um composto com medida tinha a previsao
descartada em silencio, e a tabela nao podia mostrar as duas analises lado a
lado.

O que isto NAO e
----------------
Nao e misturar procedencia. As colunas continuam separadas e so o canal medido
ordena a faixa 1 -- `pchembl` e medido, `p_afirmativo` e previsto, e nenhum
numero soma os dois. A invariante que a etapa 1 impoe e sobre o VALOR, nao
sobre a existencia da coluna.

Nao e deixar a zona de dominio mexer na evidencia medida. A zona qualifica a
previsao; a ordem da faixa 1 nao a consulta, e isso continua fixado aqui pelo
caso que a guarda tem de pegar.
"""
from mods.evidencias.esquema import TIPO_MEDIDO, TIPO_PREDITO
from mods.ranque import dominio
from mods.ranque.faixa import chave, classificar

_ALVO_MED = "CHEMBL233"      # receptor opioide mu
_ALVO_PREV = "CHEMBL228"     # SERT


def _med(pchembl, alvo=_ALVO_MED, origem="usuario", **extra):
    linha = {"tipo_evidencia": TIPO_MEDIDO, "origem_alvo": origem,
             "pchembl": str(pchembl), "alvo": "receptor opioide mu",
             "alvo_chembl_id": alvo, "alvo_uniprot": "", "valor": ""}
    linha.update(extra)
    return linha


def _prev(valor, alvo=_ALVO_PREV, origem="usuario", **extra):
    linha = {"tipo_evidencia": TIPO_PREDITO, "origem_alvo": origem,
             "valor": str(valor), "alvo": "transportador de serotonina",
             "alvo_chembl_id": alvo, "alvo_uniprot": "", "pchembl": ""}
    linha.update(extra)
    return linha


# --------------------------------------------- o canal previsto sobrevive
def test_composto_com_medida_tambem_publica_a_previsao():
    """O caso que a guarda pega: medida presente nao apaga a previsao.

    Antes desta mudanca `p_afirmativo` saia "" aqui, e a previsao do composto
    era perdida sem registro.
    """
    r = classificar([_med(8.2), _prev(0.73)], p_negativo=None)
    assert r["faixa"] == "1a"
    assert r["valor"] == 8.2          # quem ordena continua sendo o medido
    assert r["pchembl"] == 8.2
    assert r["p_afirmativo"] == 0.73   # e a previsao aparece


def test_a_previsao_publicada_leva_o_canal_negativo():
    """`p x (1 - p_negativo)` e o valor previsto; ele nao muda por haver
    medida no mesmo composto."""
    so_prev = classificar([_prev(0.8)], p_negativo=0.5)
    com_med = classificar([_med(7.0), _prev(0.8)], p_negativo=0.5)
    assert so_prev["valor"] == 0.4
    assert com_med["valor_previsto"] == so_prev["valor"]


def test_os_dois_alvos_sao_nomeados_separadamente():
    """O alvo que deu a medida e o que deu a previsao podem ser outros, e um
    escore sem o alvo responsavel nao e auditavel."""
    r = classificar([_med(8.2), _prev(0.73)], p_negativo=None)
    assert _ALVO_MED in r["alvo_medido"]
    assert _ALVO_PREV in r["alvo_previsto"]
    assert r["alvo"] == r["alvo_medido"]   # o que decidiu a faixa


def test_sem_previsao_a_coluna_prevista_fica_vazia():
    """Ausencia de previsao nao pode virar zero: zero afirmaria "inativo"."""
    r = classificar([_med(8.2)], p_negativo=None)
    assert r["p_afirmativo"] == "" and r["alvo_previsto"] == ""
    assert r["valor_previsto"] == ""


def test_sem_medida_a_coluna_medida_fica_vazia():
    r = classificar([_prev(0.73)], p_negativo=None)
    assert r["faixa"] == "2a"
    assert r["pchembl"] == "" and r["alvo_medido"] == ""


# --------------------------------------------- a ordem nao muda
def test_a_previsao_nao_entra_na_ordem_da_faixa_medida():
    """A guarda central: publicar o canal previsto nao pode mexer na ordem.

    Dois compostos com a MESMA medida e previsoes opostas tem de dar a mesma
    chave -- se a previsao vazasse para a ordem, a faixa 1 passaria a depender
    do modelo.
    """
    forte = chave(classificar([_med(8.0), _prev(0.99)], p_negativo=None), "A")
    fraca = chave(classificar([_med(8.0), _prev(0.01)], p_negativo=None), "A")
    assert forte == fraca


def test_a_zona_do_dominio_nao_mexe_na_faixa_medida():
    """Mesma guarda do adendo 8, agora com previsao presente: a zona qualifica
    a previsao, e a evidencia medida nao a consulta."""
    fora = chave(classificar([_med(8.0), _prev(0.5)], p_negativo=None,
                             zona_por_alvo={_ALVO_PREV: dominio.FORA}), "A")
    perto = chave(classificar([_med(8.0), _prev(0.5)], p_negativo=None,
                              zona_por_alvo={_ALVO_PREV: dominio.ANALOGO}),
                  "A")
    assert fora == perto


def test_a_zona_sai_publicada_quando_ha_previsao_em_faixa_medida():
    """A zona qualifica a previsao que agora e publicada, logo ela tem de sair
    junto -- senao a coluna `p_afirmativo` apareceria sem a medida de
    confiabilidade que diz se ela vale."""
    r = classificar([_med(8.0), _prev(0.5)], p_negativo=None,
                    zona_por_alvo={_ALVO_PREV: dominio.ANALOGO})
    assert r["faixa"] == "1a" and r["zona_dominio"] == dominio.ANALOGO
