# -*- coding: utf-8 -*-
"""O que a medida DIZ, e nao so o quanto ela vale.

Por que isto existe
-------------------
`pchembl = 8.2` nao e auditavel sozinho. Falta o que o ensaio relatou
(`IC50 = 6 nM`), em que RELACAO (`=` nao e a mesma afirmacao que `>`: um
limite inferior nao diz que o composto age com aquela forca, diz que nao se
mediu abaixo dali), QUANTOS ensaios sustentam o numero, e de QUE documento e
ANO ele vem -- um `=` unico de 1992 e um `=` de doze ensaios de 2021 ordenam
igual e nao valem o mesmo.

As quatro colunas descrevem a MESMA linha que deu o `pchembl` publicado, nao
uma agregacao sobre todas as medidas: um `atividade_relatada` de um ensaio
colado num `pchembl` de outro seria uma citacao falsa.

`medida_n_ensaios` e a excecao, e de proposito: ele conta as linhas medidas no
MESMO alvo que decidiu a faixa -- e a unica das quatro cuja pergunta
("quantas vezes isto foi medido") nao cabe numa linha so. Conta tambem a linha
sem `pchembl` comparavel, porque ela FOI um ensaio; o que ela nao faz e
ordenar.
"""
from mods.evidencias.esquema import TIPO_MEDIDO, TIPO_PREDITO
from mods.ranque.faixa import classificar

_ALVO = "CHEMBL233"
_OUTRO = "CHEMBL237"


def _med(pchembl, alvo=_ALVO, origem="usuario", **extra):
    linha = {"tipo_evidencia": TIPO_MEDIDO, "origem_alvo": origem,
             "pchembl": "" if pchembl is None else str(pchembl),
             "alvo": "receptor opioide mu", "alvo_chembl_id": alvo,
             "alvo_uniprot": "", "valor": ""}
    linha.update(extra)
    return linha


def _prev(valor, origem="usuario"):
    return {"tipo_evidencia": TIPO_PREDITO, "origem_alvo": origem,
            "valor": str(valor), "alvo": "SERT", "alvo_chembl_id": "CHEMBL228",
            "alvo_uniprot": "", "pchembl": ""}


# ------------------------------------------- as quatro colunas da medida
def test_a_medida_publicada_leva_relacao_relatada_documento_e_ano():
    r = classificar([_med(8.2, relacao="=", atividade_relatada="IC50 = 6 nM",
                          documento="CHEMBL1127892", ano="2011")],
                    p_negativo=None)
    assert r["medida_relacao"] == "="
    assert r["medida_relatada"] == "IC50 = 6 nM"
    assert r["medida_documento"] == "CHEMBL1127892"
    assert r["medida_ano"] == "2011"


def test_as_colunas_descrevem_a_linha_que_deu_o_pchembl():
    """Duas medidas no mesmo alvo: o detalhe sai da que ordenou, nao da outra.

    Sem isto a tabela citaria o ensaio de um documento como fonte do numero de
    outro."""
    r = classificar([_med(6.0, relacao=">", atividade_relatada="IC50 > 1 uM",
                          documento="DOC_FRACO", ano="1992"),
                     _med(8.2, relacao="=", atividade_relatada="Ki = 6 nM",
                          documento="DOC_FORTE", ano="2011")],
                    p_negativo=None)
    assert r["pchembl"] == 8.2
    assert r["medida_relacao"] == "="
    assert r["medida_relatada"] == "Ki = 6 nM"
    assert r["medida_documento"] == "DOC_FORTE"
    assert r["medida_ano"] == "2011"


def test_relacao_de_limite_sai_como_esta():
    """`>` nao e normalizado para `=`: a relacao e o que separa "age com esta
    forca" de "nao se mediu abaixo daqui"."""
    r = classificar([_med(5.0, relacao=">", atividade_relatada="IC50 > 10 uM")],
                    p_negativo=None)
    assert r["medida_relacao"] == ">"


# ------------------------------------------------------ n de ensaios
def test_n_ensaios_conta_as_medidas_do_alvo_que_decidiu():
    r = classificar([_med(8.2), _med(7.9), _med(8.0)], p_negativo=None)
    assert r["medida_n_ensaios"] == 3


def test_n_ensaios_nao_conta_medida_de_outro_alvo():
    """Tres ensaios num alvo e um noutro nao sao quatro ensaios sobre o par
    publicado."""
    r = classificar([_med(8.2), _med(7.9), _med(5.0, alvo=_OUTRO)],
                    p_negativo=None)
    assert r["medida_n_ensaios"] == 2


def test_n_ensaios_conta_a_medida_sem_pchembl_do_mesmo_alvo():
    """Ela nao ordena, mas foi um ensaio -- e `medida_sem_pchembl` continua
    marcando que ha medida nao comparavel."""
    r = classificar([_med(8.2), _med(None, atividade_relatada="inativo")],
                    p_negativo=None)
    assert r["medida_n_ensaios"] == 2
    assert r["medida_sem_pchembl"] == "sim"


def test_n_ensaios_junta_pelo_uniprot_quando_ha_um():
    """Mesma proteina, dois rotulos do ChEMBL: um ensaio cada, dois no par.

    A chave e a mesma dos outros joins da etapa (UniProt primeiro, ChEMBL
    depois), ou a contagem erraria em silencio."""
    r = classificar([_med(8.2, alvo="CHEMBL233", alvo_uniprot="P35372"),
                     _med(7.5, alvo="CHEMBL4296058", alvo_uniprot="P35372")],
                    p_negativo=None)
    assert r["medida_n_ensaios"] == 2


# ------------------------------------------------------ ausencia
def test_sem_canal_medido_as_quatro_colunas_ficam_vazias():
    """Nao zero: `medida_n_ensaios = 0` e vazio dizem a mesma coisa aqui, e o
    vazio nao convida a somar."""
    r = classificar([_prev(0.7)], p_negativo=None)
    assert r["medida_relacao"] == ""
    assert r["medida_relatada"] == ""
    assert r["medida_documento"] == ""
    assert r["medida_ano"] == ""
    assert r["medida_n_ensaios"] == ""


def test_faixa_3_tambem():
    r = classificar([], p_negativo=None)
    assert r["medida_relacao"] == ""
    assert r["medida_n_ensaios"] == ""


# ------------------------------- o detalhe nao mexe na ordem nem na faixa
def test_o_detalhe_nao_muda_faixa_valor_nem_veredito():
    com = classificar([_med(8.2, relacao="=", atividade_relatada="Ki = 6 nM",
                            documento="D", ano="2011")], p_negativo=None)
    sem = classificar([_med(8.2)], p_negativo=None)
    for campo in ("faixa", "valor", "pchembl", "veredito", "alvo_medido"):
        assert com[campo] == sem[campo], campo


# ===========================================================================
# De onde veio o pchembl que ordenou
# ===========================================================================
def test_a_origem_do_pchembl_viaja_com_a_linha_que_o_deu():
    """Um pchembl DERIVADO de MIC em ug/mL ordena igual a um pchembl curado
    pela fonte, e o leitor tem de poder distinguir os dois sem ler prosa --
    sobretudo porque a derivacao e uma excecao declarada a regra de `pchembl`
    nunca ser calculada. A coluna descreve a MESMA linha que deu o numero
    publicado, como as outras quatro do bloco `medida_*`."""
    r = classificar([_med(6.13, pchembl_origem="derivado_de_concentracao_massica",
                          relacao="=", atividade_relatada="MIC = 0.25 ug.mL-1")],
                    p_negativo=None)
    assert r["faixa"] == "1a" and r["pchembl"] == 6.13
    assert r["medida_pchembl_origem"] == "derivado_de_concentracao_massica"


def test_pchembl_da_fonte_diz_fonte():
    r = classificar([_med(8.2, pchembl_origem="fonte")], p_negativo=None)
    assert r["medida_pchembl_origem"] == "fonte"


def test_linha_sem_medida_deixa_a_origem_vazia():
    """Faixa prevista nao tem pchembl, logo nao tem origem de pchembl. Vazio e
    nao `fonte`: dizer `fonte` afirmaria que houve um numero."""
    r = classificar([_prev(0.4)], p_negativo=None)
    assert r["medida_pchembl_origem"] == ""
    assert classificar([], p_negativo=None)["medida_pchembl_origem"] == ""
