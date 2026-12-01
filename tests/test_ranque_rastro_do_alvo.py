# -*- coding: utf-8 -*-
"""De onde veio o alvo que decidiu a faixa, e que ensaio decidiu.

Por que este arquivo existe
---------------------------
`lista.tsv` dizia `alvo_procedencia = via` e nada mais. `via_origem`,
`alvo_semente` e `triagem_hts` existem -- as duas primeiras em
`alvos_enriquecidos.tsv`, a terceira em `evidencias.tsv` -- e NAO atravessavam
para o produto. Quem lia o produto tinha de abrir outro arquivo e casar a mao.

MEDIDO no painel de GBS como doenca: 125 das 126 linhas decidem por alvo de
procedencia `via`, e a linha da ceftazidima publica `pchembl 6,75` no NR1I2
(PXR) sem dizer que o alvo esta a dois passos de uma semente, por qual via, nem
de qual semente. O rastro que o README promete existia em arquivo separado.

Isto nao valida nem invalida resultado nenhum -- nenhuma coluna faz isso. O que
ele faz e a linha DIZER o que ela e, em vez de parecer evidencia dirigida.
"""
from mods.evidencias.esquema import TIPO_MEDIDO
from mods.ranque.faixa import classificar

ALVO = "CHEMBL3401"


def _med(pchembl, *, alvo=ALVO, origem="reactome", **extra):
    linha = {"tipo_evidencia": TIPO_MEDIDO, "origem_alvo": origem,
             "pchembl": str(pchembl), "alvo": "NR1I2", "valor": "",
             "alvo_chembl_id": alvo, "alvo_uniprot": "", "relacao": "=",
             "tipo_alvo": "SINGLE PROTEIN", "triagem_hts": "nao"}
    linha.update(extra)
    return linha


RASTRO = {("id", ALVO): {"via_origem": "R-HSA-383280;R-HSA-4090294",
                         "alvo_semente": "CHEMBL2034"}}


# ===========================================================================
# O rastro do ALVO
# ===========================================================================
def test_a_via_e_a_semente_do_alvo_decisor_saem_no_produto():
    r = classificar([_med(6.75)], p_negativo=None, rastro_por_alvo=RASTRO)
    assert r["alvo_via_origem"] == "R-HSA-383280;R-HSA-4090294"
    assert r["alvo_semente"] == "CHEMBL2034"


def test_alvo_sem_rastro_deixa_as_colunas_vazias():
    """Alvo DECLARADO pelo usuario nao veio de via nenhuma, e nao tem semente.
    Vazio e a resposta certa -- nao e dado faltando, e dado que nao existe."""
    r = classificar([_med(8.0, alvo="CHEMBL233", origem="usuario")],
                    p_negativo=None, rastro_por_alvo=RASTRO)
    assert r["alvo_via_origem"] == "" and r["alvo_semente"] == ""


def test_sem_o_mapa_as_colunas_existem_vazias():
    """Execucao sem `--alvos` nao tem de onde tirar o rastro. A coluna existe
    e fica vazia, como `alvo_pdb` faz quando nao ha cache."""
    r = classificar([_med(6.75)], p_negativo=None)
    assert r["alvo_via_origem"] == "" and r["alvo_semente"] == ""


def test_o_rastro_e_do_alvo_que_DECIDIU_e_nao_de_outro():
    """Medida num alvo de via e previsao noutro: quem decide a faixa e a
    medida, logo o rastro publicado e o do alvo dela."""
    prevista = {"tipo_evidencia": "predito", "origem_alvo": "open_targets",
                "valor": "0.9", "alvo": "outro", "alvo_chembl_id": "CHEMBL999",
                "alvo_uniprot": "", "pchembl": "", "tipo_alvo": "SINGLE PROTEIN"}
    rastro = dict(RASTRO)
    rastro[("id", "CHEMBL999")] = {"via_origem": "R-OUTRA",
                                   "alvo_semente": "CHEMBL888"}
    r = classificar([_med(6.75), prevista], p_negativo=None,
                    rastro_por_alvo=rastro)
    assert r["faixa"] == "1b"
    assert r["alvo_via_origem"] == "R-HSA-383280;R-HSA-4090294"
    assert r["alvo_semente"] == "CHEMBL2034"


# ===========================================================================
# O rastro do ENSAIO
# ===========================================================================
def test_a_triagem_do_ensaio_decisor_sai_no_produto():
    """`triagem_hts` separa varredura de painel de ensaio dirigido, e decide se
    o numero merece a mesma leitura. Ela estava em `evidencias.tsv` e nao no
    produto."""
    r = classificar([_med(6.75, triagem_hts="sim")], p_negativo=None)
    assert r["medida_triagem_hts"] == "sim"
    r = classificar([_med(6.75, triagem_hts="nao")], p_negativo=None)
    assert r["medida_triagem_hts"] == "nao"


def test_sem_medida_o_rastro_do_ensaio_fica_vazio():
    r = classificar([], p_negativo=None)
    assert r["medida_triagem_hts"] == ""
    assert r["alvo_via_origem"] == "" and r["alvo_semente"] == ""


def test_as_tres_colunas_estao_no_esquema_do_produto():
    from mods.ranque.esquema import COLUNAS_LISTA, COLUNAS_RANKING
    for coluna in ("alvo_via_origem", "alvo_semente", "medida_triagem_hts"):
        assert coluna in COLUNAS_RANKING, coluna
        assert coluna in COLUNAS_LISTA, coluna


# ===========================================================================
# O mapa, lido de `alvos_enriquecidos.tsv`
# ===========================================================================
def test_o_mapa_do_rastro_le_a_lista_de_alvos(tmp_path):
    from mods.ranquear import _rastro_por_alvo

    caminho = tmp_path / "alvos.tsv"
    caminho.write_text(
        "#alvo_chembl_id\talvo\torganismo\torigem\tvia_origem\talvo_semente\n"
        "CHEMBL3401\tNR1I2\tHomo sapiens\treactome\tR-HSA-383280\tCHEMBL2034\n"
        "CHEMBL233\tMOR\tHomo sapiens\tusuario\t\t\n",
        encoding="utf-8")
    mapa = _rastro_por_alvo(str(caminho))
    assert mapa[("id", "CHEMBL3401")] == {
        "via_origem": "R-HSA-383280", "alvo_semente": "CHEMBL2034"}
    # Alvo sem via nem semente nao entra: entrada vazia no mapa faria o
    # `_rastro` devolver dict vazio de qualquer forma, e uma chave a menos e
    # uma leitura a menos.
    assert ("id", "CHEMBL233") not in mapa


def test_o_mapa_indexa_por_nome_e_organismo_tambem(tmp_path):
    """A linha de evidencia pode trazer identidade mais especifica do que este
    arquivo tem, e o contrario tambem: a busca e da mais especifica para a
    menos, como em `_associacao_por_alvo`."""
    from mods.ranquear import _rastro_por_alvo

    caminho = tmp_path / "alvos.tsv"
    caminho.write_text(
        "#alvo_chembl_id\talvo\torganismo\torigem\tvia_origem\talvo_semente\n"
        "\tNR1I2\tHomo sapiens\treactome\tR-HSA-1\tCHEMBL9\n",
        encoding="utf-8")
    mapa = _rastro_por_alvo(str(caminho))
    assert ("nome", "nr1i2", "homo sapiens") in mapa


def test_sem_caminho_o_mapa_e_vazio():
    from mods.ranquear import _rastro_por_alvo
    assert _rastro_por_alvo(None) == {}
