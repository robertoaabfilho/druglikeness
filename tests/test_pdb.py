# -*- coding: utf-8 -*-
"""UniProt -> PDB, com cache em disco.

Por que isto existe
-------------------
A identidade do alvo e o UniProt; o PDB e DERIVADO dela, pode ser vazio (alvo
sem estrutura resolvida) ou multiplo (o OPRM1 tem dezenas), e e o que diz se
ha estrutura para ancorar o composto. Ele nao e identificador: usar PDB como
chave partiria o mesmo alvo entre suas estruturas.

Por que o cache e um arquivo PROPRIO, e nao o cache de respostas
----------------------------------------------------------------
O cache de `mods/evidencias/cache.py` invalida por pasta de versao (Open
Targets + ChEMBL + Reactome). O UniProt nao esta nessa pasta, logo entradas
dele seriam servidas para sempre sem nunca envelhecer. Aqui cada linha guarda
a release que a respondeu (`x-uniprot-release`, p.ex. `2026_04`) e a data, e
quem le sabe de quando o dado e.

Nada aqui usa rede: o buscador e injetado.
"""

from mods.evidencias import pdb


def _resposta(ids, release="2026_04"):
    def obter(url):
        assert "rest.uniprot.org" in url
        corpo = {"primaryAccession": url.split("/")[-1].split(".")[0],
                 "uniProtKBCrossReferences":
                     [{"database": "PDB", "id": i} for i in ids]}
        return corpo, release
    return obter


# ------------------------------------------------------------- a consulta
def test_le_os_ids_de_pdb_e_a_release():
    ids, release = pdb.pdb_de_uniprot("P35372",
                                      obter=_resposta(["8EF5", "4DKL"]))
    assert ids == ["4DKL", "8EF5"]          # ordenados: a saida e repetivel
    assert release == "2026_04"


def test_alvo_sem_estrutura_devolve_lista_vazia():
    """Resposta legitima e cacheavel ("esta proteina nao tem estrutura"), nao
    falha -- o mesmo tratamento que o 404 do openFDA recebe."""
    ids, _ = pdb.pdb_de_uniprot("Q7ZJM1", obter=_resposta([]))
    assert ids == []


def test_ignora_referencia_que_nao_e_do_pdb():
    def obter(url):
        return {"uniProtKBCrossReferences": [
            {"database": "AlphaFoldDB", "id": "P35372"},
            {"database": "PDB", "id": "4DKL"}]}, "2026_04"
    ids, _ = pdb.pdb_de_uniprot("P35372", obter=obter)
    assert ids == ["4DKL"]


def test_id_repetido_entra_uma_vez():
    ids, _ = pdb.pdb_de_uniprot("P35372", obter=_resposta(["4DKL", "4DKL"]))
    assert ids == ["4DKL"]


# -------------------------------------------------------------- a celula
def test_celula_lista_os_ids_separados_por_espaco():
    assert pdb.celula(["4DKL", "8EF5"]) == "4DKL 8EF5"


def test_celula_trunca_e_diz_quantos_ficaram_de_fora():
    """Alvo muito estudado tem dezenas de estruturas; a celula nao pode
    carregar todas, e esconder a contagem faria "5 estruturas" parecer o
    total. O cache guarda a lista inteira."""
    ids = [f"{n}ABC" for n in range(1, 9)]
    texto = pdb.celula(ids)
    assert texto.startswith("1ABC 2ABC 3ABC 4ABC 5ABC")
    assert texto.endswith("(+3)")


def test_celula_vazia_para_alvo_sem_estrutura():
    assert pdb.celula([]) == ""


# --------------------------------------------------------------- o cache
def test_grava_e_le_o_cache(tmp_path):
    caminho = tmp_path / "pdb.tsv"
    pdb.escrever_cache(caminho, {
        "P35372": {"pdb": ["4DKL", "8EF5"], "release": "2026_04",
                   "consultado_em": "2026-11-29"}})
    lido = pdb.ler_cache(caminho)
    assert lido["P35372"]["pdb"] == ["4DKL", "8EF5"]
    assert lido["P35372"]["release"] == "2026_04"
    assert lido["P35372"]["consultado_em"] == "2026-11-29"


def test_cache_guarda_a_ausencia_de_estrutura(tmp_path):
    """Linha com `pdb` vazio significa "foi perguntado, nao tem" -- e isso e
    diferente de alvo ausente do cache, que significa "nunca perguntado". Sem
    a distincao, todo alvo sem estrutura seria consultado em cada execucao."""
    caminho = tmp_path / "pdb.tsv"
    pdb.escrever_cache(caminho, {"Q7ZJM1": {"pdb": [], "release": "2026_04",
                                            "consultado_em": "2026-11-29"}})
    lido = pdb.ler_cache(caminho)
    assert "Q7ZJM1" in lido
    assert lido["Q7ZJM1"]["pdb"] == []


def test_cache_inexistente_le_como_vazio(tmp_path):
    assert pdb.ler_cache(tmp_path / "nao_existe.tsv") == {}


# ------------------------------------------------------------- completar
def test_completar_consulta_so_o_que_falta(tmp_path):
    pedidos = []

    def obter(url):
        pedidos.append(url)
        return {"uniProtKBCrossReferences":
                [{"database": "PDB", "id": "4DKL"}]}, "2026_04"

    cache = {"P35372": {"pdb": ["8EF5"], "release": "2026_04",
                        "consultado_em": "2026-11-01"}}
    novos, problemas = pdb.completar(cache, ["P35372", "P31645"], obter=obter,
                                     hoje="2026-11-29")
    assert novos == 1
    assert problemas == []
    assert len(pedidos) == 1 and "P31645" in pedidos[0]
    assert cache["P35372"]["pdb"] == ["8EF5"]      # o que havia nao e refeito
    assert cache["P31645"]["pdb"] == ["4DKL"]
    assert cache["P31645"]["consultado_em"] == "2026-11-29"


def test_completar_ignora_acesso_vazio_e_repetido(tmp_path):
    pedidos = []

    def obter(url):
        pedidos.append(url)
        return {"uniProtKBCrossReferences": []}, "2026_04"

    cache = {}
    pdb.completar(cache, ["P35372", "P35372", "", "  "], obter=obter,
                  hoje="2026-11-29")
    assert len(pedidos) == 1


def test_completar_registra_o_problema_e_segue(tmp_path):
    """Falha num alvo nao pode derrubar a coleta dos outros, e nao pode
    entrar no cache como "sem estrutura": isso afirmaria o que nao se sabe."""
    def obter(url):
        if "P31645" in url:
            raise OSError("500 do servidor")
        return {"uniProtKBCrossReferences":
                [{"database": "PDB", "id": "4DKL"}]}, "2026_04"

    cache = {}
    novos, problemas = pdb.completar(cache, ["P31645", "P35372"], obter=obter,
                                     hoje="2026-11-29")
    assert novos == 1
    assert cache["P35372"]["pdb"] == ["4DKL"]
    assert "P31645" not in cache
    assert len(problemas) == 1 and "P31645" in problemas[0]


# ------------------------------------------- a coleta grava antes do fim
def test_completar_grava_a_cada_lote_e_nao_so_no_fim():
    """Sem isto, uma coleta de centenas de alvos interrompida no meio devolve
    o cache vazio: `completar` acumulava em memoria e quem gravava era o
    coletor, DEPOIS do laco. Interromper deixava de fora tudo que a rede ja
    havia custado, e a reexecucao comecava do zero.

    O que se afirma aqui e o momento: a primeira gravacao acontece ANTES de a
    ultima consulta terminar, e o que ela leva ao disco e o que ja estava
    pronto naquele instante -- nao a lista inteira por referencia."""
    fotos = []

    def obter(url):
        return {"uniProtKBCrossReferences":
                [{"database": "PDB", "id": "4DKL"}]}, "2026_04"

    cache = {}
    pdb.completar(cache, [f"P{n:05d}" for n in range(5)], obter=obter,
                  hoje="2026-11-29", ao_gravar=lambda c: fotos.append(dict(c)),
                  a_cada=2)
    assert [len(f) for f in fotos] == [2, 4]
    assert "P00000" in fotos[0] and "P00002" not in fotos[0]


def test_completar_sem_ao_gravar_segue_funcionando():
    """O parametro e opcional: quem chama `completar` para preencher um cache
    em memoria (os testes, e qualquer uso futuro) nao precisa de disco."""
    def obter(url):
        return {"uniProtKBCrossReferences": []}, "2026_04"

    cache = {}
    novos, problemas = pdb.completar(cache, ["P35372"], obter=obter,
                                     hoje="2026-11-29")
    assert (novos, problemas) == (1, [])
