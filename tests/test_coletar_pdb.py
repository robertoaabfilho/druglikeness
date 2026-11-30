# -*- coding: utf-8 -*-
"""O coletor do cache UniProt -> PDB.

Ele e a UNICA peca deste caminho que toca a rede, e existe separada por isso:
a etapa 3 publica `alvo_pdb` lendo o cache, e continua sem consultar servico
nenhum -- o que e o que permite a `procedencia_do_ranking` ser fixa.

Nenhum teste usa rede: o buscador e injetado.
"""
import json

from mods import coletar_pdb
from mods.evidencias import pdb


def _tsv(caminho, colunas, linhas):
    texto = ["#" + "\t".join(colunas)]
    for linha in linhas:
        texto.append("\t".join(str(linha.get(c, "")) for c in colunas))
    caminho.write_text("\n".join(texto) + "\n", encoding="utf-8")
    return str(caminho)


def _obter(mapa, pedidos=None, falhas=()):
    def obter(url):
        acesso = url.split("/")[-1].split(".")[0]
        if pedidos is not None:
            pedidos.append(acesso)
        if acesso in falhas:
            raise OSError("500 do servidor")
        return ({"uniProtKBCrossReferences":
                 [{"database": "PDB", "id": i} for i in mapa.get(acesso, [])]},
                "2026_04")
    return obter


def _evidencias(tmp_path, acessos):
    return _tsv(tmp_path / "evidencias.tsv",
                ["ligante", "alvo_uniprot", "alvo"],
                [{"ligante": "x", "alvo_uniprot": a, "alvo": "y"}
                 for a in acessos])


def test_coleta_o_pdb_dos_uniprot_da_entrada(tmp_path):
    evid = _evidencias(tmp_path, ["P35372", "P31645"])
    cache = tmp_path / "pdb.tsv"
    assert coletar_pdb.main(
        ["--entrada", evid, "--cache", str(cache)],
        obter=_obter({"P35372": ["4DKL"], "P31645": ["5I6X"]})) == 0
    lido = pdb.ler_cache(cache)
    assert lido["P35372"]["pdb"] == ["4DKL"]
    assert lido["P31645"]["pdb"] == ["5I6X"]
    assert lido["P35372"]["release"] == "2026_04"


def test_nao_reconsulta_o_que_o_cache_ja_tem(tmp_path):
    """O cache existe para isto: sao centenas de alvos por execucao."""
    evid = _evidencias(tmp_path, ["P35372", "P31645"])
    cache = tmp_path / "pdb.tsv"
    pdb.escrever_cache(cache, {"P35372": {"pdb": ["4DKL"],
                                          "release": "2026_04",
                                          "consultado_em": "2026-11-01"}})
    pedidos = []
    assert coletar_pdb.main(
        ["--entrada", evid, "--cache", str(cache)],
        obter=_obter({"P31645": ["5I6X"]}, pedidos)) == 0
    assert pedidos == ["P31645"]
    assert pdb.ler_cache(cache)["P35372"]["consultado_em"] == "2026-11-01"


def test_le_a_coluna_uniprot_tambem(tmp_path):
    """Nem toda entrada chama a coluna `alvo_uniprot`: aceitar os dois nomes e
    o que `entrada.py` ja faz com `origem`/`origem_alvo`."""
    entrada = _tsv(tmp_path / "alvos.tsv", ["uniprot", "alvo"],
                   [{"uniprot": "P35372", "alvo": "OPRM1"}])
    cache = tmp_path / "pdb.tsv"
    assert coletar_pdb.main(["--entrada", entrada, "--cache", str(cache)],
                            obter=_obter({"P35372": ["4DKL"]})) == 0
    assert "P35372" in pdb.ler_cache(cache)


def test_aceita_varias_entradas(tmp_path):
    a = _evidencias(tmp_path, ["P35372"])
    b = _tsv(tmp_path / "outra.tsv", ["uniprot"], [{"uniprot": "P31645"}])
    cache = tmp_path / "pdb.tsv"
    assert coletar_pdb.main(
        ["--entrada", a, "--entrada", b, "--cache", str(cache)],
        obter=_obter({"P35372": ["4DKL"], "P31645": ["5I6X"]})) == 0
    assert set(pdb.ler_cache(cache)) == {"P35372", "P31645"}


def test_falha_num_alvo_nao_derruba_os_outros_e_sai_parcial(tmp_path):
    """Codigo 3, nao 0: automacao nao le stderr, e uma coleta incompleta era
    indistinguivel de uma completa. O alvo que falhou NAO entra no cache --
    gravar lista vazia afirmaria "nao tem estrutura"."""
    evid = _evidencias(tmp_path, ["P35372", "P31645"])
    cache = tmp_path / "pdb.tsv"
    assert coletar_pdb.main(
        ["--entrada", evid, "--cache", str(cache)],
        obter=_obter({"P35372": ["4DKL"]}, falhas={"P31645"})) == 3
    lido = pdb.ler_cache(cache)
    assert "P35372" in lido and "P31645" not in lido


def test_entrada_inexistente_e_erro(tmp_path):
    assert coletar_pdb.main(
        ["--entrada", str(tmp_path / "nao_existe.tsv"),
         "--cache", str(tmp_path / "pdb.tsv")], obter=_obter({})) == 2


def test_o_manifesto_registra_a_coleta(tmp_path):
    """Cache sem manifesto nao e citavel: de quando e o dado, e quantos alvos
    ficaram de fora."""
    evid = _evidencias(tmp_path, ["P35372", "P31645"])
    cache = tmp_path / "pdb.tsv"
    assert coletar_pdb.main(
        ["--entrada", evid, "--cache", str(cache)],
        obter=_obter({"P35372": ["4DKL"]}, falhas={"P31645"})) == 3
    manifesto = json.loads(
        (tmp_path / "pdb.manifesto.json").read_text(encoding="utf-8"))
    assert manifesto["contagens"]["novos"] == 1
    assert manifesto["contagens"]["ja_estavam"] == 0
    assert manifesto["contagens"]["total_no_cache"] == 1
    assert manifesto["contagens"]["falharam"] == 1
    assert manifesto["problemas"] == ["P31645: 500 do servidor"]


def test_a_coleta_interrompida_deixa_no_disco_o_que_a_rede_ja_custou(tmp_path):
    """A coleta real passa de centenas de alvos e leva minutos. Enquanto o
    cache so era gravado depois do laco, uma interrupcao -- SIGTERM, a sessao
    caindo, a maquina desligando -- jogava fora TODAS as respostas obtidas, e a
    execucao seguinte recomecava do zero.

    O teste usa o intervalo de PRODUCAO (`pdb.A_CADA`), e nao um parametro
    reduzido so para ele: um intervalo de teste provaria que o mecanismo
    funciona com um numero que ninguem usa. A interrupcao e um
    `KeyboardInterrupt`, que `completar` nao captura de proposito -- ele nao e
    falha de um alvo, e sim o fim da execucao."""
    n = pdb.A_CADA + 5
    acessos = [f"P{i:05d}" for i in range(n)]
    evid = _evidencias(tmp_path, acessos)
    cache = tmp_path / "pdb.tsv"
    limite = acessos[pdb.A_CADA + 2]

    def obter(url):
        acesso = url.split("/")[-1].split(".")[0]
        if acesso == limite:
            raise KeyboardInterrupt
        return {"uniProtKBCrossReferences":
                [{"database": "PDB", "id": "4DKL"}]}, "2026_04"

    try:
        coletar_pdb.main(["--entrada", evid, "--cache", str(cache)],
                         obter=obter)
    except KeyboardInterrupt:
        pass
    lido = pdb.ler_cache(cache)
    assert len(lido) == pdb.A_CADA, sorted(lido)
    assert lido[acessos[0]]["pdb"] == ["4DKL"]
