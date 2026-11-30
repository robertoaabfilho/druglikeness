# -*- coding: utf-8 -*-
"""O coletor do cache InChIKey -> natural/nao natural.

Ele e a UNICA peca deste caminho que toca a rede, e existe separada por isso:
a fase 3 publica `ligante_natureza` lendo o cache, e continua sem consultar
servico nenhum -- o que e o que permite a `procedencia_do_ranking` ser fixa e
a repeticao da fase conferir a entrada por MD5.

Nenhum teste usa rede: o buscador e injetado.
"""
import json

from mods import coletar_natureza
from mods.evidencias import natureza


def _tsv(caminho, colunas, linhas):
    texto = ["#" + "\t".join(colunas)]
    for linha in linhas:
        texto.append("\t".join(str(linha.get(c, "")) for c in colunas))
    caminho.write_text("\n".join(texto) + "\n", encoding="utf-8")
    return str(caminho)


def _obter(mapa, pedidos=None, falhas=()):
    """`mapa` e {inchikey: flag do ChEMBL}; chave ausente = fora do ChEMBL."""
    def obter(url):
        chave = url.split("standard_inchi_key=")[1].split("&")[0]
        if pedidos is not None:
            pedidos.append(chave)
        if chave in falhas:
            raise OSError("500 do servidor")
        if chave not in mapa:
            return {"molecules": []}
        return {"molecules": [{"molecule_chembl_id": "CHEMBL" + chave[:3],
                               "natural_product": mapa[chave]}]}
    return obter


def _ligantes(tmp_path, chaves):
    return _tsv(tmp_path / "ligantes.tsv", ["nome", "inchikey_parental"],
                [{"nome": f"c{i}", "inchikey_parental": k}
                 for i, k in enumerate(chaves)])


def test_coleta_a_natureza_dos_inchikey_da_entrada(tmp_path):
    lig = _ligantes(tmp_path, ["AAA", "BBB"])
    cache = tmp_path / "natureza.tsv"
    assert coletar_natureza.main(
        ["--entrada", lig, "--cache", str(cache)],
        obter=_obter({"AAA": 1, "BBB": 0})) == 0
    lido = natureza.ler_cache(cache)
    assert lido["AAA"]["natureza"] == natureza.NATURAL
    assert lido["BBB"]["natureza"] == natureza.NAO_NATURAL
    assert lido["AAA"]["chembl_id"] == "CHEMBLAAA"


def test_fora_do_chembl_e_gravado_como_resposta(tmp_path):
    """Sem isto, o acervo natural do usuario -- que cai quase todo fora do
    ChEMBL -- seria reconsultado inteiro em cada execucao."""
    lig = _ligantes(tmp_path, ["ZZZ"])
    cache = tmp_path / "natureza.tsv"
    assert coletar_natureza.main(["--entrada", lig, "--cache", str(cache)],
                                 obter=_obter({})) == 0
    assert natureza.ler_cache(cache)["ZZZ"]["natureza"] == \
        natureza.FORA_DO_CHEMBL


def test_nao_reconsulta_o_que_o_cache_ja_tem(tmp_path):
    lig = _ligantes(tmp_path, ["AAA", "BBB"])
    cache = tmp_path / "natureza.tsv"
    natureza.escrever_cache(cache, {"AAA": {"natureza": natureza.NATURAL,
                                            "chembl_id": "CHEMBL113",
                                            "consultado_em": "2026-11-01"}})
    pedidos = []
    assert coletar_natureza.main(["--entrada", lig, "--cache", str(cache)],
                                 obter=_obter({"BBB": 0}, pedidos)) == 0
    assert pedidos == ["BBB"]
    assert natureza.ler_cache(cache)["AAA"]["consultado_em"] == "2026-11-01"


def test_le_os_outros_nomes_da_coluna(tmp_path):
    """A chave tem tres nomes nas saidas do pipeline; aceitar os tres e o que
    `_ligantes_de_entrada` da fase 3 ja faz."""
    for coluna in ("inchikey", "ligante_inchikey_parental"):
        entrada = _tsv(tmp_path / f"e_{coluna}.tsv", [coluna],
                       [{coluna: "AAA"}])
        cache = tmp_path / f"c_{coluna}.tsv"
        assert coletar_natureza.main(
            ["--entrada", entrada, "--cache", str(cache)],
            obter=_obter({"AAA": 1})) == 0
        assert "AAA" in natureza.ler_cache(cache)


def test_aceita_varias_entradas(tmp_path):
    a = _ligantes(tmp_path, ["AAA"])
    b = _tsv(tmp_path / "outra.tsv", ["inchikey"], [{"inchikey": "BBB"}])
    cache = tmp_path / "natureza.tsv"
    assert coletar_natureza.main(
        ["--entrada", a, "--entrada", b, "--cache", str(cache)],
        obter=_obter({"AAA": 1, "BBB": 0})) == 0
    assert set(natureza.ler_cache(cache)) == {"AAA", "BBB"}


def test_falha_num_composto_nao_derruba_os_outros_e_sai_parcial(tmp_path):
    """Codigo 3, nao 0: automacao nao le stderr. O composto que falhou NAO
    entra no cache -- gravar `nao_natural` afirmaria o que ninguem disse."""
    lig = _ligantes(tmp_path, ["AAA", "BBB"])
    cache = tmp_path / "natureza.tsv"
    assert coletar_natureza.main(
        ["--entrada", lig, "--cache", str(cache)],
        obter=_obter({"AAA": 1}, falhas={"BBB"})) == 3
    lido = natureza.ler_cache(cache)
    assert "AAA" in lido and "BBB" not in lido


def test_entrada_inexistente_e_erro(tmp_path):
    assert coletar_natureza.main(
        ["--entrada", str(tmp_path / "nao_existe.tsv"),
         "--cache", str(tmp_path / "n.tsv")], obter=_obter({})) == 2


def test_o_manifesto_registra_a_coleta(tmp_path):
    lig = _ligantes(tmp_path, ["AAA", "BBB"])
    cache = tmp_path / "natureza.tsv"
    assert coletar_natureza.main(
        ["--entrada", lig, "--cache", str(cache)],
        obter=_obter({"AAA": 1}, falhas={"BBB"})) == 3
    manifesto = json.loads(
        (tmp_path / "natureza.manifesto.json").read_text(encoding="utf-8"))
    assert manifesto["contagens"] == {"pedidos": 2, "ja_estavam": 0,
                                      "novos": 1, "falharam": 1,
                                      "total_no_cache": 1}
    assert manifesto["problemas"] == ["BBB: 500 do servidor"]


def test_o_manifesto_conta_por_token(tmp_path):
    """A contagem por token e o que diz se a coluna vale: um acervo que sai
    inteiro `fora_do_chembl` nao respondeu a pergunta, e o manifesto precisa
    deixar isso visivel sem abrir o cache."""
    lig = _ligantes(tmp_path, ["AAA", "BBB", "CCC"])
    cache = tmp_path / "natureza.tsv"
    assert coletar_natureza.main(
        ["--entrada", lig, "--cache", str(cache)],
        obter=_obter({"AAA": 1, "BBB": 0})) == 0
    manifesto = json.loads(
        (tmp_path / "natureza.manifesto.json").read_text(encoding="utf-8"))
    assert manifesto["por_natureza"] == {natureza.FORA_DO_CHEMBL: 1,
                                         natureza.NAO_NATURAL: 1,
                                         natureza.NATURAL: 1}


def test_o_cache_vai_a_disco_antes_do_fim_da_coleta(tmp_path):
    """SIGTERM na consulta 243 de 244 nao pode jogar fora a coleta inteira --
    medido em 2026-11-29, foi o que aconteceu. Na consulta 27 o arquivo ja tem
    de existir com as 25 primeiras, pelo intervalo REAL do modulo."""
    from mods.evidencias import natureza as mod_nat
    chaves = [f"K{i:03d}" for i in range(30)]
    lig = _ligantes(tmp_path, chaves)
    cache = tmp_path / "natureza.tsv"
    visto = {}

    def obter(url):
        chave = url.split("standard_inchi_key=")[1].split("&")[0]
        if chave == "K026":
            visto["no_disco"] = len(mod_nat.ler_cache(cache))
        return {"molecules": [{"molecule_chembl_id": "CHEMBL1",
                               "natural_product": 1}]}

    assert coletar_natureza.main(
        ["--entrada", lig, "--cache", str(cache)], obter=obter) == 0
    assert visto["no_disco"] == mod_nat.A_CADA
    assert len(mod_nat.ler_cache(cache)) == 30


def test_reexecutar_retoma_de_onde_parou(tmp_path):
    """E o que a gravacao periodica compra: chave no arquivo nao e
    reconsultada, logo a segunda execucao paga so o que falta."""
    from mods.evidencias import natureza as mod_nat
    lig = _ligantes(tmp_path, ["AAA", "BBB"])
    cache = tmp_path / "natureza.tsv"
    mod_nat.escrever_cache(cache, {"AAA": {"natureza": mod_nat.NATURAL,
                                           "chembl_id": "CHEMBL1",
                                           "consultado_em": "2026-11-29"}})
    pedidos = []
    assert coletar_natureza.main(["--entrada", lig, "--cache", str(cache)],
                                 obter=_obter({"BBB": 0}, pedidos)) == 0
    assert pedidos == ["BBB"]
