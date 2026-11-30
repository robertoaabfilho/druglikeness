# -*- coding: utf-8 -*-
"""InChIKey -> natural / nao natural, com cache em disco.

Por que isto existe
-------------------
A lista de ligantes e do USUARIO e pode ser toda natural, toda sintetica ou
mista. Nada no pipeline sabia disso, e o projeto ja errou duas vezes por
supor a biblioteca inteira natural (o enquadramento de uM). A coluna responde
a pergunta de fato, por composto, e nao por suposicao sobre o acervo.

Por que a flag CURADA do ChEMBL, e nao ocorrencia em taxon
----------------------------------------------------------
Medido no LOTUS/Wikidata em 2026-11-29: o gefitinibe (sintetico puro) aparece
com `found in taxon` = Streptomyces, e a aspirina com um taxon (liquorice).
"Tem taxon" rotularia sintetico como natural, e um corte no numero de taxons
(1 e 2 errados, 72 e 90 certos) seria constante que o dado nao calibra.

O vocabulario nao finge
-----------------------
`natural` e `nao_natural` sao afirmacoes do ChEMBL; `indeterminado_no_chembl`
e molecula presente com flag nao decidida; `fora_do_chembl` e InChIKey que o
ChEMBL nao tem -- ausencia de resposta, nao resposta negativa. Celula VAZIA e
"nunca consultado". Sem essa separacao, "nao_natural" absorveria tres estados
diferentes, e o mais comum deles (fora do ChEMBL) e justamente o do acervo
natural que o usuario traria.

Nada aqui usa rede: o buscador e injetado.
"""
import pytest

from mods.evidencias import natureza


def _resposta(moleculas):
    def obter(url):
        assert "ebi.ac.uk/chembl" in url
        return {"molecules": list(moleculas)}
    return obter


def _molecula(id_chembl, flag):
    return {"molecule_chembl_id": id_chembl, "natural_product": flag}


# ------------------------------------------------------------- a consulta
def test_flag_1_e_natural():
    rotulo, id_chembl = natureza.natureza_de_inchikey(
        "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
        obter=_resposta([_molecula("CHEMBL113", 1)]))
    assert rotulo == natureza.NATURAL
    assert id_chembl == "CHEMBL113"


def test_flag_0_e_nao_natural():
    rotulo, id_chembl = natureza.natureza_de_inchikey(
        "XGALLCVXEZPNRQ-UHFFFAOYSA-N",
        obter=_resposta([_molecula("CHEMBL939", 0)]))
    assert rotulo == natureza.NAO_NATURAL
    assert id_chembl == "CHEMBL939"


def test_inchikey_ausente_do_chembl_nao_e_nao_natural():
    """Ausencia de resposta nao e resposta negativa: o acervo natural que o
    usuario traz de COCONUT/LOTUS cai quase todo aqui."""
    rotulo, id_chembl = natureza.natureza_de_inchikey(
        "AAAAAAAAAAAAAA-AAAAAAAAAA-A", obter=_resposta([]))
    assert rotulo == natureza.FORA_DO_CHEMBL
    assert id_chembl == ""


def test_flag_nao_decidida_e_indeterminada():
    """O -1 do ChEMBL e 'nao decidido', e ler isso como 0 afirmaria o que a
    base nao afirma."""
    rotulo, id_chembl = natureza.natureza_de_inchikey(
        "QQQ", obter=_resposta([_molecula("CHEMBL1", -1)]))
    assert rotulo == natureza.INDETERMINADO
    assert id_chembl == "CHEMBL1"


def test_flag_ausente_da_resposta_e_indeterminada():
    rotulo, _ = natureza.natureza_de_inchikey(
        "QQQ", obter=_resposta([{"molecule_chembl_id": "CHEMBL1"}]))
    assert rotulo == natureza.INDETERMINADO


def test_um_sim_curado_vence_entre_varias_moleculas():
    """Duas entradas para a mesma estrutura: a afirmacao de que E natural vale
    sobre a ausencia de flag na outra. O ID publicado e o que afirmou."""
    rotulo, id_chembl = natureza.natureza_de_inchikey("QQQ", obter=_resposta(
        [_molecula("CHEMBL500", 0), _molecula("CHEMBL200", 1)]))
    assert rotulo == natureza.NATURAL
    assert id_chembl == "CHEMBL200"


def test_id_publicado_e_o_menor_quando_ninguem_afirma():
    """Sem afirmacao, a escolha tem de ser REPETIVEL: duas execucoes sobre o
    mesmo dado dao o mesmo arquivo."""
    _, id_chembl = natureza.natureza_de_inchikey("QQQ", obter=_resposta(
        [_molecula("CHEMBL500", 0), _molecula("CHEMBL200", 0)]))
    assert id_chembl == "CHEMBL200"


def test_a_consulta_filtra_por_inchikey():
    visto = {}

    def obter(url):
        visto["url"] = url
        return {"molecules": []}
    natureza.natureza_de_inchikey("RYYVLZVUVIJVGH-UHFFFAOYSA-N", obter=obter)
    assert "standard_inchi_key=RYYVLZVUVIJVGH-UHFFFAOYSA-N" in visto["url"]


# ------------------------------------------------------------- o cache
def test_cache_inexistente_le_vazio(tmp_path):
    assert natureza.ler_cache(tmp_path / "nao_existe.tsv") == {}


def test_cache_ida_e_volta(tmp_path):
    caminho = tmp_path / "c.tsv"
    natureza.escrever_cache(caminho, {
        "KKK": {"natureza": natureza.NATURAL, "chembl_id": "CHEMBL113",
                "consultado_em": "2026-11-29"}})
    lido = natureza.ler_cache(caminho)
    assert lido["KKK"]["natureza"] == natureza.NATURAL
    assert lido["KKK"]["chembl_id"] == "CHEMBL113"
    assert lido["KKK"]["consultado_em"] == "2026-11-29"


def test_cache_sai_ordenado_com_cabecalho(tmp_path):
    texto = natureza.texto_do_cache(
        {"B": {"natureza": natureza.NATURAL},
         "A": {"natureza": natureza.NAO_NATURAL}})
    linhas = texto.splitlines()
    assert linhas[0] == "#" + "\t".join(natureza.COLUNAS_CACHE)
    assert linhas[1].split("\t")[0] == "A"
    assert linhas[2].split("\t")[0] == "B"


def test_fora_do_chembl_fica_no_cache(tmp_path):
    """Linha presente e RESPOSTA ('perguntei, o ChEMBL nao tem'). Sem ela,
    todo composto fora do ChEMBL seria reconsultado em cada execucao."""
    caminho = tmp_path / "c.tsv"
    cache = {}
    natureza.completar(cache, ["QQQ"], obter=_resposta([]),
                       hoje="2026-11-29")
    natureza.escrever_cache(caminho, cache)
    assert natureza.ler_cache(caminho)["QQQ"]["natureza"] == \
        natureza.FORA_DO_CHEMBL


# ------------------------------------------------------------- completar
def test_completar_consulta_so_o_que_falta():
    pedidos = []

    def obter(url):
        pedidos.append(url)
        return {"molecules": [_molecula("CHEMBL1", 1)]}
    cache = {"JA": {"natureza": natureza.NATURAL}}
    novos, problemas = natureza.completar(cache, ["JA", "NOVO"], obter=obter,
                                          hoje="2026-11-29")
    assert novos == 1 and problemas == []
    assert len(pedidos) == 1 and "NOVO" in pedidos[0]


def test_completar_consulta_repetido_uma_vez():
    pedidos = []

    def obter(url):
        pedidos.append(url)
        return {"molecules": []}
    novos, _ = natureza.completar({}, ["K", "K", "K"], obter=obter,
                                  hoje="2026-11-29")
    assert novos == 1 and len(pedidos) == 1


def test_falha_de_rede_nao_entra_no_cache():
    """Gravar 'nao_natural' sobre composto que nao foi lido seria afirmar o
    que ninguem disse."""
    def obter(url):
        raise RuntimeError("500")
    cache = {}
    novos, problemas = natureza.completar(cache, ["K"], obter=obter,
                                          hoje="2026-11-29")
    assert novos == 0 and cache == {}
    assert len(problemas) == 1 and "K" in problemas[0]


def test_falha_num_composto_nao_derruba_os_outros():
    def obter(url):
        if "RUIM" in url:
            raise RuntimeError("500")
        return {"molecules": [_molecula("CHEMBL1", 1)]}
    cache = {}
    novos, problemas = natureza.completar(cache, ["RUIM", "BOM"], obter=obter,
                                          hoje="2026-11-29")
    assert novos == 1 and len(problemas) == 1
    assert cache["BOM"]["natureza"] == natureza.NATURAL


def test_completar_registra_a_data():
    cache = {}
    natureza.completar(cache, ["K"], obter=_resposta(
        [_molecula("CHEMBL1", 1)]), hoje="2026-11-29")
    assert cache["K"]["consultado_em"] == "2026-11-29"


def test_chave_vazia_e_ignorada():
    def obter(url):
        raise AssertionError("nao devia consultar")
    novos, problemas = natureza.completar({}, ["", "  "], obter=obter,
                                          hoje="2026-11-29")
    assert novos == 0 and problemas == []


# ------------------------------------- a resposta tem de ser DAQUELA chave
def test_molecula_de_outra_estrutura_e_descartada():
    """Defesa contra filtro ignorado pelo servidor: se o ChEMBL devolvesse a
    pagina inteira em vez da molecula pedida, o rotulo sairia errado em
    silencio. Sem correspondencia de InChIKey, a resposta e `fora_do_chembl`
    -- que o manifesto conta por token e deixa visivel."""
    def obter(url):
        return {"molecules": [{"molecule_chembl_id": "CHEMBL1",
                               "natural_product": 1,
                               "molecule_structures": {
                                   "standard_inchi_key": "OUTRA-CHAVE-N"}}]}
    rotulo, id_chembl = natureza.natureza_de_inchikey("AAA", obter=obter)
    assert rotulo == natureza.FORA_DO_CHEMBL
    assert id_chembl == ""


def test_inchikey_que_corresponde_e_aceito():
    def obter(url):
        return {"molecules": [{"molecule_chembl_id": "CHEMBL113",
                               "natural_product": 1,
                               "molecule_structures": {
                                   "standard_inchi_key": "AAA"}}]}
    rotulo, id_chembl = natureza.natureza_de_inchikey("AAA", obter=obter)
    assert rotulo == natureza.NATURAL and id_chembl == "CHEMBL113"


def test_correspondencia_ignora_caixa_e_espaco():
    def obter(url):
        return {"molecules": [{"molecule_chembl_id": "CHEMBL113",
                               "natural_product": 1,
                               "molecule_structures": {
                                   "standard_inchi_key": " aaa "}}]}
    rotulo, _ = natureza.natureza_de_inchikey("AAA", obter=obter)
    assert rotulo == natureza.NATURAL


def test_resposta_sem_o_bloco_de_estrutura_e_aceita():
    """Nao se pode CONFERIR o que o servidor nao mandou, e recusar aqui
    transformaria todo o acervo em `fora_do_chembl` por uma mudanca de formato
    do `only`. A defesa vale contra filtro ignorado, que devolve estrutura."""
    rotulo, _ = natureza.natureza_de_inchikey(
        "AAA", obter=_resposta([_molecula("CHEMBL113", 1)]))
    assert rotulo == natureza.NATURAL


def test_a_consulta_pede_a_estrutura_para_poder_conferir():
    visto = {}

    def obter(url):
        visto["url"] = url
        return {"molecules": []}
    natureza.natureza_de_inchikey("AAA", obter=obter)
    # No `only`, nao no nome do filtro -- que tambem contem a substring.
    campos = visto["url"].split("only=")[1].split("&")[0].split(",")
    assert "molecule_structures" in campos


# ------------------------------------------- gravar antes do fim da coleta
def test_completar_grava_de_tempos_em_tempos():
    """Sem isto, a coleta inteira vive em memoria e so vai a disco no fim:
    um SIGTERM na consulta 243 de 244 joga fora tudo o que a rede ja custou.
    Medido em 2026-11-29, foi exatamente o que aconteceu."""
    gravacoes = []

    def obter(url):
        return {"molecules": [_molecula("CHEMBL1", 1)]}
    cache = {}
    natureza.completar(cache, [f"K{i}" for i in range(10)], obter=obter,
                       hoje="2026-11-29",
                       ao_gravar=lambda c: gravacoes.append(len(c)),
                       a_cada=3)
    # A cada 3 novas entradas, e uma vez no fim com as 10.
    assert gravacoes == [3, 6, 9, 10]


def test_nao_grava_duas_vezes_o_mesmo_estado():
    """Quando o total e multiplo do intervalo, a gravacao final nao repete:
    reescrever o mesmo arquivo nao e erro, mas a contagem mentiria."""
    gravacoes = []
    natureza.completar({}, ["A", "B"], obter=_resposta(
        [_molecula("CHEMBL1", 1)]), hoje="2026-11-29",
        ao_gravar=lambda c: gravacoes.append(len(c)), a_cada=2)
    assert gravacoes == [2]


def test_nao_grava_quando_nada_entrou():
    """Nada novo, nada a gravar: uma gravacao aqui tocaria o arquivo (e o MD5
    que a repeticao confere) sem que o conteudo mudasse."""
    gravacoes = []
    natureza.completar({"A": {"natureza": natureza.NATURAL}}, ["A"],
                       obter=_resposta([]), hoje="2026-11-29",
                       ao_gravar=lambda c: gravacoes.append(len(c)), a_cada=3)
    assert gravacoes == []


def test_falha_na_gravacao_intermediaria_nao_derruba_a_coleta():
    """O cache que ja esta em memoria vale mais do que a gravacao parcial: a
    falha e registrada e a coleta segue para a gravacao final."""
    def ao_gravar(c):
        raise OSError("disco cheio")
    cache = {}
    novos, problemas = natureza.completar(
        cache, ["A", "B"], obter=_resposta([_molecula("CHEMBL1", 1)]),
        hoje="2026-11-29", ao_gravar=ao_gravar, a_cada=1)
    assert novos == 2 and len(cache) == 2
    assert any("disco cheio" in p for p in problemas)


def test_sem_ao_gravar_o_comportamento_e_o_de_antes():
    cache = {}
    novos, problemas = natureza.completar(
        cache, ["A"], obter=_resposta([_molecula("CHEMBL1", 1)]),
        hoje="2026-11-29")
    assert novos == 1 and problemas == []
