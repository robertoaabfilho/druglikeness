# -*- coding: utf-8 -*-
"""O limiar que qualifica a faixa prevista e da ETAPA 3, nao da etapa 1.

Por que este arquivo existe
---------------------------
`classificar` nao tinha limiar nenhum: o critério para `2a` era a EXISTENCIA
de uma linha prevista em alvo do usuario (`if p is None: continue`). Quem
decidia essa existencia era o `--corte` da ETAPA 1, um filtro pos-predicao
cujo proposito e tamanho de arquivo.

Tres consequencias, todas defeito:

* a faixa de um composto dependia de um parametro de OUTRA etapa, e o mesmo
  `evidencias.tsv` regerado com outro corte mudava a faixa de todo mundo sem
  nada reclamar;
* publicar a previsao de todo par (o que o usuario pediu, para prospeccao)
  fazia todo composto cair em `2a` e tornava `2b` inalcancavel -- nao por
  decisao, mas porque a existencia da linha era o critério;
* a coluna `p_afirmativo` saia VAZIA para quem tinha previsao abaixo do corte.
  Medido no painel de GBS: a vancomicina saiu sem `p_afirmativo`, e nao se
  sabia se o modelo deu 0,09 ou 0,0001 para ela -- a diferenca entre essas
  duas e toda a informacao, num trabalho de reposicionamento.

Agora a etapa 3 tem `corte_faixa`, DECLARADO e registrado no manifesto, com
padrao ZERO: toda previsao publicada qualifica. E as colunas da previsao sao
preenchidas SEMPRE, qualifiquem faixa ou nao -- publicar e qualificar deixam de
ser a mesma pergunta.

Zero e nao 0,1. Eu havia posto 0,1, o corte de publicacao da etapa 1, supondo
que reproduzisse o comportamento anterior; nao reproduz. As duas AUC medidas do
projeto (0,750 e 0,806) saem de `classificar` sobre o controle de 12, onde a
melhor previsao da pregabalina entre os 9 alvos pedidos e 0,0217 -- com limiar
0,1 ela cai na faixa 3, fica sem `valor` e a AUC sai `nan`. As medicoes foram
feitas com toda previsao qualificando.
"""
from mods.evidencias.esquema import TIPO_MEDIDO, TIPO_PREDITO
from mods.ranque.faixa import CORTE_FAIXA, classificar


def _prev(valor, *, origem="usuario", alvo="CHEMBL614622"):
    return {"tipo_evidencia": TIPO_PREDITO, "origem_alvo": origem,
            "valor": str(valor), "p_afirmativo": str(valor),
            "alvo": "alvo de teste", "alvo_chembl_id": alvo,
            "alvo_uniprot": "", "pchembl": "", "tipo_alvo": "SINGLE PROTEIN"}


def _med(pchembl, *, origem="usuario", alvo="CHEMBL233"):
    return {"tipo_evidencia": TIPO_MEDIDO, "origem_alvo": origem,
            "pchembl": str(pchembl), "alvo": "receptor", "valor": "",
            "alvo_chembl_id": alvo, "alvo_uniprot": "",
            "tipo_alvo": "SINGLE PROTEIN", "relacao": "="}


def test_o_padrao_do_corte_de_faixa_e_zero():
    """Toda previsao publicada qualifica. Um limiar acima de zero invalidaria
    as duas AUC medidas do projeto, que saem de `classificar` sobre um controle
    onde a melhor previsao da pregabalina e 0,0217."""
    assert CORTE_FAIXA == 0.0


def test_previsao_minuscula_qualifica_no_padrao():
    """0,02 e informacao: distingue-se de 0,0001. Descartar a ordem dele e
    jogar fora o eixo que o preditor produziu."""
    r = classificar([_prev(0.02)], p_negativo=None)
    assert r["faixa"] == "2a"
    assert r["valor"] == 0.02


def test_com_piso_declarado_a_previsao_fraca_nao_qualifica_mas_E_PUBLICADA():
    """A reclamacao que originou isto: `p_afirmativo` vazio nao distingue
    0,09 de 0,0001. Mesmo desqualificada, a coluna sai preenchida com o alvo
    que a produziu."""
    r = classificar([_prev(0.02)], p_negativo=None, corte_faixa=0.1)
    assert r["faixa"] == "3" and r["valor"] is None
    assert r["p_afirmativo"] == 0.02
    assert "CHEMBL614622" in r["alvo_previsto"]


def test_previsao_no_piso_exato_qualifica():
    assert classificar([_prev(0.1)], p_negativo=None,
                       corte_faixa=0.1)["faixa"] == "2a"


def test_a_faixa_2b_continua_alcancavel_com_todos_os_pares_publicados():
    """O caso que eu havia dito ser consequencia necessaria de publicar tudo.
    Nao e: com previsao em AMBOS os alvos publicada, se a do alvo do usuario
    nao passa do limiar e a do enriquecimento passa, a faixa e `2b` -- e o
    composto e ordenado pelo alvo que de fato tem previsao."""
    r = classificar([_prev(0.03), _prev(0.7, origem="open_targets",
                                        alvo="CHEMBL1824")],
                    p_negativo=None, corte_faixa=0.1)
    assert r["faixa"] == "2b"
    assert "CHEMBL1824" in r["alvo_previsto"]


def test_alvo_do_usuario_acima_do_corte_ganha_do_enriquecimento_maior():
    """A sub-faixa e procedencia, nao valor: `2a` vence `2b` mesmo com p
    menor. E a regra de antes, e ela nao muda."""
    r = classificar([_prev(0.2), _prev(0.9, origem="open_targets",
                                       alvo="CHEMBL1824")],
                    p_negativo=None)
    assert r["faixa"] == "2a" and r["p_afirmativo"] == 0.2


def test_a_previsao_sai_na_linha_de_faixa_medida():
    """Faixa 1a ordena pelo pchembl; a previsao informa e nao ordena -- mas
    tem de estar lá. Era o caso da vancomicina."""
    r = classificar([_med(7.06), _prev(0.004)], p_negativo=None,
                    corte_faixa=0.1)
    assert r["faixa"] == "1a" and r["pchembl"] == 7.06
    assert r["p_afirmativo"] == 0.004


def test_o_corte_de_faixa_e_ajustavel():
    """Declarado, logo visivel e mudavel -- e nao escondido no corte de outra
    etapa. Com 0, toda previsao publicada qualifica."""
    assert classificar([_prev(0.004)], p_negativo=None,
                       corte_faixa=0.0)["faixa"] == "2a"
    assert classificar([_prev(0.5)], p_negativo=None,
                       corte_faixa=0.6)["faixa"] == "3"


def test_valor_previsto_so_existe_quando_a_faixa_e_prevista():
    """`valor_previsto` e `p × (1 − p_negativo)`: o numero que ORDENARIA. Com
    a previsao desqualificada ele nao existe, senao convidaria a ordenar por
    ele atravessando as faixas."""
    r = classificar([_prev(0.02)], p_negativo=0.5, corte_faixa=0.1)
    assert r["p_afirmativo"] == 0.02
    assert r["valor_previsto"] == ""
