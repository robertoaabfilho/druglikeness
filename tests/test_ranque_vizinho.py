# -*- coding: utf-8 -*-
"""O lado do LIGANTE da previsao: a que conhecido ele se parece, e quanto.

Por que isto existe
-------------------
`p_afirmativo = 0,41` nao diz ao leitor por que. A previsao do modelo e
leitura de similaridade com o que ja se conhece do alvo, e o projeto JA media
o eixo que decide se ela tem habilidade (`sim_top5`, adendo 8) -- e jogava o
valor fora: `zonas_do_composto` calculava a similaridade, guardava so a zona, e
nem o numero nem o vizinho que o produziu chegavam a saida.

As quatro colunas respondem "por que esta previsao":
    sim_top5                 a media das 5 maiores Tanimoto ECFP4 ao alvo
    similar_mais_proximo     QUAL conhecido e o mais parecido
    similar_sim              quanto (a maxima, nao a media)
    previsto_auroc_da_zona   que AUROC foi MEDIDA naquela zona

A AUROC sai so onde foi medida
------------------------------
0,6819 em `analogo`/`banda` e 0,4987 em `fora` sao medidas do adendo 8.
`extrapolado` NAO tem AUROC propria: ele ordena junto de `fora` por decisao
declarada (a similaridade ali e enganosa, nao baixa), e emprestar-lhe o 0,4987
publicaria como medicao o que e declaracao. `indeterminado` tambem nao tem.
"""
import pytest

from mods.ranque import dominio


def _fp(smiles):
    return dominio.fingerprint(smiles)


_ETANOL = "CCO"
_PROPANOL = "CCCO"
_MORFINA = "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5"


# ------------------------------------------------ leitura com a molecula
def test_carrega_a_molecula_e_o_pchembl_da_referencia(tmp_path):
    p = tmp_path / "ref.tsv"
    p.write_text("#alvo_chembl_id\tuniprot\tmolecula_chembl_id\tsmiles\tpchembl\n"
                 "CHEMBL233\tP35372\tCHEMBL70\tCCO\t8.9\n", encoding="utf-8")
    detalhe = dominio.carregar_referencias_detalhadas(p)
    assert detalhe["P35372"][0].molecula == "CHEMBL70"
    assert detalhe["P35372"][0].smiles == "CCO"
    assert detalhe["P35372"][0].pchembl == pytest.approx(8.9)


def test_arquivo_sem_pchembl_le_sem_pchembl(tmp_path):
    """O arquivo publicado hoje nao tem a coluna; perder a leitura dele seria
    trocar uma coluna nova por uma regressao. `None` e nao zero."""
    p = tmp_path / "ref.tsv"
    p.write_text("#alvo_chembl_id\tmolecula_chembl_id\tsmiles\n"
                 "CHEMBL233\tCHEMBL70\tCCO\n", encoding="utf-8")
    detalhe = dominio.carregar_referencias_detalhadas(p)
    assert detalhe["CHEMBL233"][0].pchembl is None


def test_a_chave_e_a_mesma_do_carregador_simples(tmp_path):
    """As duas leituras saem do MESMO codigo de identidade: se divergirem, a
    zona e o vizinho falariam de alvos diferentes na mesma linha."""
    p = tmp_path / "ref.tsv"
    p.write_text("#alvo_chembl_id\tuniprot\tmolecula_chembl_id\tsmiles\n"
                 "CHEMBL233\tP35372\tCHEMBL70\tCCO\n"
                 "CHEMBL2095180\t\tCHEMBL71\tCCC\n", encoding="utf-8")
    assert (set(dominio.carregar_referencias_detalhadas(p))
            == set(dominio.carregar_referencias(p))
            == {"P35372", "CHEMBL2095180"})


# ------------------------------------------------------------ vizinhos
def test_vizinhos_nomeia_o_mais_proximo_e_a_similaridade_dele(tmp_path):
    ref = dominio.preparar_referencias(
        {"A": [dominio.Referencia("CHEMBL_ETANOL", _ETANOL, 8.9),
               dominio.Referencia("CHEMBL_MORFINA", _MORFINA, 7.1)]})
    v = dominio.vizinhos(_fp(_PROPANOL), ref["A"])
    assert v["mais_proximo"] == "CHEMBL_ETANOL"
    assert v["similar_sim"] > 0.2
    assert v["pchembl"] == pytest.approx(8.9)   # o pchembl DAQUELE vizinho


def test_vizinhos_devolve_o_sim_top5_do_mesmo_calculo(tmp_path):
    """Um calculo so: dois (um para a zona, outro para a coluna) poderiam
    divergir, e a zona diria "analogo" com a coluna mostrando 0,05."""
    ref = dominio.preparar_referencias({"A": [_ETANOL, _PROPANOL, _MORFINA]})
    v = dominio.vizinhos(_fp(_PROPANOL), ref["A"])
    assert v["sim_top5"] == pytest.approx(
        dominio.sim_top5(_fp(_PROPANOL), ref["A"]["fps"]))


def test_vizinhos_sem_referencia_nem_fingerprint(tmp_path):
    ref = dominio.preparar_referencias({"A": []})
    v = dominio.vizinhos(_fp(_PROPANOL), ref["A"])
    assert v["sim_top5"] is None and v["mais_proximo"] == ""
    vazio = dominio.vizinhos(None, dominio.preparar_referencias(
        {"A": [_ETANOL]})["A"])
    assert vazio["sim_top5"] is None


def test_referencia_sem_pchembl_deixa_a_coluna_vazia(tmp_path):
    ref = dominio.preparar_referencias({"A": [_ETANOL]})
    v = dominio.vizinhos(_fp(_PROPANOL), ref["A"])
    assert v["mais_proximo"] == ""     # sem id no arquivo, nada a nomear
    assert v["pchembl"] is None


# ------------------------------------------------------- AUROC da zona
@pytest.mark.parametrize("zona, esperado", [
    (dominio.ANALOGO, 0.6819),
    (dominio.BANDA, 0.6819),
    (dominio.FORA, 0.4987),
])
def test_auroc_sai_onde_foi_medida(zona, esperado):
    assert dominio.auroc_da_zona(zona) == pytest.approx(esperado)


@pytest.mark.parametrize("zona", [dominio.EXTRAPOLADO, dominio.INDETERMINADO,
                                  "", None, "inventada"])
def test_auroc_nao_sai_onde_nao_foi_medida(zona):
    """`extrapolado` ordena junto de `fora` por DECISAO declarada; emprestar
    o 0,4987 a ele publicaria declaracao como medicao."""
    assert dominio.auroc_da_zona(zona) is None


# ------------------------------- a analise do composto num unico passe
def test_analise_do_composto_da_zona_e_vizinho_juntos():
    ref = dominio.preparar_referencias(
        {"A": [dominio.Referencia("CHEMBL_ETANOL", _ETANOL, 8.9)]})
    analise = dominio.analise_do_composto(
        _fp(_PROPANOL), dominio.tamanho_de(_PROPANOL), ref)
    assert analise["A"]["zona"] == dominio.INDETERMINADO   # 1 referencia so
    assert analise["A"]["mais_proximo"] == "CHEMBL_ETANOL"


def test_zonas_do_composto_continua_dando_so_a_zona():
    """O chamador antigo nao muda: a zona segue sendo string, e e ela que
    ordena."""
    ref = dominio.preparar_referencias({"A": [_ETANOL]})
    assert dominio.zonas_do_composto(
        _fp(_PROPANOL), dominio.tamanho_de(_PROPANOL),
        ref) == {"A": dominio.INDETERMINADO}


# ================= o que a LINHA publica sobre o lado do ligante =========
from mods.evidencias.esquema import TIPO_MEDIDO, TIPO_PREDITO   # noqa: E402
from mods.ranque.faixa import classificar                        # noqa: E402

_SERT = "CHEMBL228"


def _prev(valor=0.41, alvo=_SERT, origem="open_targets", **extra):
    linha = {"tipo_evidencia": TIPO_PREDITO, "origem_alvo": origem,
             "valor": str(valor), "alvo": "SERT", "alvo_chembl_id": alvo,
             "alvo_uniprot": "", "pchembl": ""}
    linha.update(extra)
    return linha


_VIZINHO = {_SERT: {"sim_top5": 0.4312, "similar_sim": 0.5877,
                    "mais_proximo": "CHEMBL549", "pchembl": 8.4}}


def test_a_linha_publica_o_lado_do_ligante_da_previsao():
    r = classificar([_prev()], p_negativo=None,
                    zona_por_alvo={_SERT: dominio.ANALOGO},
                    vizinho_por_alvo=_VIZINHO)
    assert r["sim_top5"] == pytest.approx(0.4312)
    assert r["similar_mais_proximo"] == "CHEMBL549"
    assert r["similar_sim"] == pytest.approx(0.5877)
    assert r["similar_pchembl"] == pytest.approx(8.4)
    assert r["previsto_auroc_da_zona"] == pytest.approx(0.6819)


def test_a_auroc_vem_da_zona_que_a_linha_publica():
    """Uma fonte so: se a coluna da AUROC pudesse discordar de `zona_dominio`,
    a linha diria azar mostrando habilidade ao lado."""
    r = classificar([_prev()], p_negativo=None,
                    zona_por_alvo={_SERT: dominio.FORA},
                    vizinho_por_alvo=_VIZINHO)
    assert r["zona_dominio"] == dominio.FORA
    assert r["previsto_auroc_da_zona"] == pytest.approx(0.4987)


def test_zona_sem_auroc_medida_deixa_a_coluna_vazia():
    r = classificar([_prev()], p_negativo=None,
                    zona_por_alvo={_SERT: dominio.EXTRAPOLADO},
                    vizinho_por_alvo=_VIZINHO)
    assert r["zona_dominio"] == dominio.EXTRAPOLADO
    assert r["previsto_auroc_da_zona"] == ""


def test_sem_mapa_de_vizinho_as_colunas_existem_vazias():
    """Execucao sem `--referencias-de-alvo`: o cabecalho nao muda."""
    r = classificar([_prev()], p_negativo=None)
    assert r["sim_top5"] == ""
    assert r["similar_mais_proximo"] == ""
    assert r["similar_pchembl"] == ""
    assert r["previsto_auroc_da_zona"] == ""


def test_referencia_sem_pchembl_publica_o_vizinho_sem_a_forca():
    """O arquivo de referencias de hoje nao tem pchembl: o vizinho ainda e
    nomeavel, e a celula da forca fica vazia -- nunca zero."""
    r = classificar([_prev()], p_negativo=None,
                    zona_por_alvo={_SERT: dominio.ANALOGO},
                    vizinho_por_alvo={_SERT: {"sim_top5": 0.3,
                                              "similar_sim": 0.31,
                                              "mais_proximo": "CHEMBL549",
                                              "pchembl": None}})
    assert r["similar_mais_proximo"] == "CHEMBL549"
    assert r["similar_pchembl"] == ""


def test_composto_de_faixa_medida_tambem_publica_o_lado_do_ligante():
    """Os dois canais saem sempre; o lado do ligante descreve a PREVISAO, que
    continua publicada na linha medida."""
    med = {"tipo_evidencia": TIPO_MEDIDO, "origem_alvo": "usuario",
           "pchembl": "8.9", "alvo": "OPRM1", "alvo_chembl_id": "CHEMBL233",
           "alvo_uniprot": "", "valor": ""}
    r = classificar([med, _prev()], p_negativo=None,
                    zona_por_alvo={_SERT: dominio.ANALOGO},
                    vizinho_por_alvo=_VIZINHO)
    assert r["faixa"] == "1a"
    assert r["similar_mais_proximo"] == "CHEMBL549"
    assert r["previsto_auroc_da_zona"] == pytest.approx(0.6819)


def test_o_lado_do_ligante_nao_muda_a_ordem():
    """Primeiro a coluna; so depois de medir e que ela poderia pesar."""
    com = classificar([_prev()], p_negativo=None,
                      zona_por_alvo={_SERT: dominio.ANALOGO},
                      vizinho_por_alvo=_VIZINHO)
    sem = classificar([_prev()], p_negativo=None,
                      zona_por_alvo={_SERT: dominio.ANALOGO})
    for campo in ("faixa", "valor", "p_afirmativo", "valor_previsto",
                  "veredito", "zona_dominio"):
        assert com[campo] == sem[campo], campo


def test_faixa_3_sai_com_as_colunas_vazias():
    r = classificar([], p_negativo=None, vizinho_por_alvo=_VIZINHO)
    assert r["sim_top5"] == "" and r["previsto_auroc_da_zona"] == ""
