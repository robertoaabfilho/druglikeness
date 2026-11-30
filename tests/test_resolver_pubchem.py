# -*- coding: utf-8 -*-
"""Nome de farmaco -> estrutura, pelo PubChem.

Por que isto existe
-------------------
`ler_ligantes` exige `nome` E `smiles`, e linha sem SMILES e ERRO: o ligante e
descartado e a execucao sai parcial. Mas as listas que o pesquisador tem na mao
sao listas de NOME -- o Orange Book da FDA da nome de produto e numero de
aplicacao, nunca estrutura. Nao havia passo de nome -> estrutura em lugar
nenhum do pipeline, e o coletor de evidencia resolve por InChIKey, nao por
nome.

Isto NAO e adivinhacao de modelo de linguagem: e PUG REST do PubChem,
deterministico, com cache e manifesto, como `coletar_pdb.py` e
`coletar_chembl.py`.

O que ele nao decide
--------------------
Nome ambiguo (varios CIDs) nao e resolvido em silencio: usa o primeiro, DIZ
quantos havia e registra os outros numa coluna. Sal e ester ficam como o
PubChem os devolve -- quem reduz a forma parental e `ler_ligantes`, pelo RDKit,
e e ela que deduplica. Nome que o PubChem nao conhece nao gera linha: inventar
estrutura e pior que faltar uma.
"""
import json

import pytest

from mods.resolver_pubchem import (CABECALHO, SAIDA_OK, SAIDA_PARCIAL,
                                   escolher_smiles, main)

PENICILINA = "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O"


def _nomes(tmp_path, *nomes, arquivo="nomes.txt"):
    caminho = tmp_path / arquivo
    caminho.write_text("# comentario\n" + "\n".join(nomes) + "\n",
                       encoding="utf-8")
    return str(caminho)


def _resolvedor(mapa):
    """Substitui a rede: nome -> (cids, propriedades do primeiro)."""
    def resolver(nome):
        return mapa[nome.casefold()]
    return resolver


PROPS_PENICILINA = {"CID": 5904, "SMILES": PENICILINA,
                    "InChIKey": "JGSARLDLIJGVTE-MBNYWOFBSA-N",
                    "Title": "Penicillin G"}


# ===========================================================================
# A escolha do SMILES
# ===========================================================================
def test_prefere_o_smiles_com_estereoquimica():
    """O PubChem devolve duas formas. A que tem estereoquimica e a que o
    pipeline precisa: a InChIKey completa e a chave exata com que `medido.py`
    casa a evidencia, e a forma sem estereo casaria o enantiomero errado."""
    assert escolher_smiles({"IsomericSMILES": PENICILINA,
                            "CanonicalSMILES": "CC1(C)SC2C(NC(=O)Cc3ccccc3)"
                                               "C(=O)N2C1C(=O)O"}) == PENICILINA


def test_aceita_o_nome_novo_e_o_antigo_da_chave():
    """O PubChem renomeou `IsomericSMILES` para `SMILES` e `CanonicalSMILES`
    para `ConnectivitySMILES`. Ler so um dos vocabularios faria o resolvedor
    parar de funcionar sem erro -- devolveria vazio e todo ligante cairia."""
    assert escolher_smiles({"SMILES": PENICILINA}) == PENICILINA
    assert escolher_smiles({"IsomericSMILES": PENICILINA}) == PENICILINA
    assert escolher_smiles({"ConnectivitySMILES": "CCO"}) == "CCO"
    assert escolher_smiles({"CanonicalSMILES": "CCO"}) == "CCO"
    assert escolher_smiles({}) == ""


# ===========================================================================
# A saida
# ===========================================================================
def test_o_cabecalho_serve_a_etapa_1():
    assert CABECALHO[:2] == ["nome", "smiles"]
    for coluna in ("inchikey", "pubchem_cid", "fonte_smiles", "nome_pubchem"):
        assert coluna in CABECALHO, coluna


def test_um_nome_vira_uma_linha_com_estrutura(tmp_path):
    saida = tmp_path / "ligantes.tsv"
    codigo = main(["--nomes", _nomes(tmp_path, "Penicillin G"),
                   "--saida", str(saida)],
                  resolver=_resolvedor({"penicillin g": ([5904],
                                                         PROPS_PENICILINA)}))
    assert codigo == SAIDA_OK
    linhas = saida.read_text(encoding="utf-8").splitlines()
    assert linhas[0] == "#" + "\t".join(CABECALHO)
    campos = dict(zip(CABECALHO, linhas[1].split("\t")))
    assert campos["nome"] == "Penicillin G"
    assert campos["smiles"] == PENICILINA
    assert campos["inchikey"] == "JGSARLDLIJGVTE-MBNYWOFBSA-N"
    assert campos["pubchem_cid"] == "5904"
    assert campos["fonte_smiles"] == "PubChem"
    assert campos["nome_pubchem"] == "Penicillin G"


def test_o_nome_do_usuario_e_preservado_junto_do_nome_do_pubchem(tmp_path):
    """O usuario pode ter escrito 'penicilina G benzatina'; o PubChem responde
    com o titulo dele. As duas colunas existem porque o rastro de quem pediu o
    que nao pode ser perdido -- e e `nome` que aparece no produto final."""
    saida = tmp_path / "l.tsv"
    main(["--nomes", _nomes(tmp_path, "penicilina G"), "--saida", str(saida)],
         resolver=_resolvedor({"penicilina g": ([5904], PROPS_PENICILINA)}))
    campos = dict(zip(CABECALHO,
                      saida.read_text(encoding="utf-8").splitlines()[1]
                      .split("\t")))
    assert campos["nome"] == "penicilina G"
    assert campos["nome_pubchem"] == "Penicillin G"


def test_nome_ambiguo_usa_o_primeiro_e_registra_os_outros(tmp_path):
    """Nao resolve em silencio: o primeiro CID do PubChem e o usado, e a
    coluna diz quantos havia e quais. Escolher sem dizer poria o sal no lugar
    da base sem rastro."""
    saida = tmp_path / "l.tsv"
    codigo = main(["--nomes", _nomes(tmp_path, "amoxicillin"),
                   "--saida", str(saida)],
                  resolver=_resolvedor({"amoxicillin": (
                      [33613, 71749], {"CID": 33613, "SMILES": "CCO",
                                       "InChIKey": "A" * 27,
                                       "Title": "Amoxicillin"})}))
    assert codigo == SAIDA_OK
    campos = dict(zip(CABECALHO,
                      saida.read_text(encoding="utf-8").splitlines()[1]
                      .split("\t")))
    assert campos["pubchem_cid"] == "33613"
    assert campos["pubchem_cids_alternativos"] == "71749"


def test_nome_desconhecido_nao_gera_linha_e_a_execucao_e_parcial(tmp_path):
    """Inventar estrutura e pior que faltar uma: um SMILES errado produz
    fingerprint, previsao e faixa, e nada na tabela diria que o composto nao e
    o que o nome diz."""
    saida = tmp_path / "l.tsv"

    def resolver(nome):
        return [], {}

    codigo = main(["--nomes", _nomes(tmp_path, "composto inexistente"),
                   "--saida", str(saida)], resolver=resolver)
    assert codigo == SAIDA_PARCIAL
    assert saida.read_text(encoding="utf-8").splitlines() == \
        ["#" + "\t".join(CABECALHO)]
    manifesto = json.loads((tmp_path / "ligantes.manifesto.json")
                           .read_text(encoding="utf-8")) \
        if (tmp_path / "ligantes.manifesto.json").exists() else \
        json.loads((tmp_path / "l.manifesto.json").read_text(encoding="utf-8"))
    assert manifesto["contagens"]["nao_resolvidos"] == 1


def test_falha_de_rede_num_nome_nao_derruba_os_outros(tmp_path):
    saida = tmp_path / "l.tsv"

    def resolver(nome):
        if nome == "ruim":
            raise OSError("rede caiu")
        return [1], {"CID": 1, "SMILES": "CCO", "InChIKey": "B" * 27,
                     "Title": "Etanol"}

    codigo = main(["--nomes", _nomes(tmp_path, "ruim", "bom"),
                   "--saida", str(saida)], resolver=resolver)
    assert codigo == SAIDA_PARCIAL
    assert len(saida.read_text(encoding="utf-8").splitlines()) == 2


def test_a_saida_nao_e_publicada_pela_metade(tmp_path):
    saida = tmp_path / "l.tsv"
    saida.write_text("ANTIGO\n", encoding="utf-8")

    def explode(nome):
        raise KeyboardInterrupt

    with pytest.raises(KeyboardInterrupt):
        main(["--nomes", _nomes(tmp_path, "x"), "--saida", str(saida)],
             resolver=explode)
    assert saida.read_text(encoding="utf-8") == "ANTIGO\n"


def test_o_cache_evita_a_segunda_consulta(tmp_path):
    """Uma lista de centenas de nomes nao pode pagar a rede duas vezes, e
    retomar depois de uma interrupcao e o caso normal."""
    saida = tmp_path / "l.tsv"
    cache = tmp_path / "cache.tsv"
    chamadas = []

    def resolver(nome):
        chamadas.append(nome)
        return [5904], PROPS_PENICILINA

    for _ in range(2):
        main(["--nomes", _nomes(tmp_path, "Penicillin G"),
              "--saida", str(saida), "--cache", str(cache)],
             resolver=resolver)
    assert chamadas == ["Penicillin G"]


def test_a_saida_e_lida_pela_etapa_1(tmp_path):
    """O circuito fechado: o arquivo que o resolvedor escreve e um
    `ligantes.tsv` valido, e a etapa 1 deriva dele a chave parental."""
    from mods.evidencias.entrada import ler_ligantes

    saida = tmp_path / "l.tsv"
    main(["--nomes", _nomes(tmp_path, "Penicillin G"), "--saida", str(saida)],
         resolver=_resolvedor({"penicillin g": ([5904], PROPS_PENICILINA)}))
    ligantes, problemas = ler_ligantes(str(saida))
    assert not [p for p in problemas if p.gravidade == "erro"]
    assert len(ligantes) == 1
    assert ligantes[0]["inchikey_parental"] == "JGSARLDLIJGVTE-MBNYWOFBSA-N"


def test_o_cache_sobrevive_a_interrupcao(tmp_path):
    """A mesma classe de defeito do `coletar_chembl`: o cache era gravado so
    no FIM, entao uma interrupcao perdia toda a rede ja gasta. Com 130 nomes
    sao dois minutos; com a base inteira, horas.

    O DESTINO continua intocado numa interrupcao -- quem guarda o progresso e
    o cache, que existe exatamente para isso."""
    saida = tmp_path / "l.tsv"
    cache = tmp_path / "cache.tsv"
    vistos = []

    def obter(nome):
        vistos.append(nome)
        if len(vistos) > 1:
            raise KeyboardInterrupt
        return [5904], PROPS_PENICILINA

    with pytest.raises(KeyboardInterrupt):
        main(["--nomes", _nomes(tmp_path, "Penicillin G", "Outro"),
              "--saida", str(saida), "--cache", str(cache)], resolver=obter,
             a_cada=1)
    assert not saida.exists()
    assert cache.exists(), "o cache nao guardou o que a rede custou"
    assert "Penicillin G" in cache.read_text(encoding="utf-8")


def test_depois_da_interrupcao_a_retomada_nao_repete_a_rede(tmp_path):
    saida = tmp_path / "l.tsv"
    cache = tmp_path / "cache.tsv"
    chamadas = []

    def obter(nome):
        chamadas.append(nome)
        if nome == "Outro":
            raise KeyboardInterrupt
        return [5904], PROPS_PENICILINA

    with pytest.raises(KeyboardInterrupt):
        main(["--nomes", _nomes(tmp_path, "Penicillin G", "Outro"),
              "--saida", str(saida), "--cache", str(cache)], resolver=obter,
             a_cada=1)
    chamadas.clear()

    def obter2(nome):
        chamadas.append(nome)
        return [1], {"CID": 1, "SMILES": "CCO", "InChIKey": "B" * 27,
                     "Title": "Outro"}

    main(["--nomes", _nomes(tmp_path, "Penicillin G", "Outro"),
          "--saida", str(saida), "--cache", str(cache)], resolver=obter2)
    assert chamadas == ["Outro"], chamadas
