import pytest

from mods.evidencias.esquema import (
    COLUNAS_EVIDENCIA, EscritorEvidencias, ler_evidencias, formatar_atividade,
)


def test_cabecalho_tem_as_colunas_na_ordem(tmp_path):
    destino = tmp_path / "e.tsv"
    with EscritorEvidencias(destino) as esc:
        esc.escrever({"ligante": "quercetina", "alvo_chembl_id": "CHEMBL230"})
    primeira = destino.read_text(encoding="utf-8").splitlines()[0]
    assert primeira == "#" + "\t".join(COLUNAS_EVIDENCIA)


def test_nome_com_virgula_e_tabulacao_sobrevive_a_ida_e_volta(tmp_path):
    # Review Focus 1: 42,8% dos nomes têm vírgula, e tabulação quebraria a linha.
    nome = "1,8-cineol\tsin.: eucaliptol"
    destino = tmp_path / "e.tsv"
    with EscritorEvidencias(destino) as esc:
        esc.escrever({"ligante": nome, "alvo_chembl_id": "CHEMBL230"})
    linhas = list(ler_evidencias(destino))
    assert len(linhas) == 1
    assert linhas[0]["ligante"] == nome
    assert linhas[0]["alvo_chembl_id"] == "CHEMBL230"


def test_separador_decimal_e_ponto():
    assert formatar_atividade("IC50", "=", 120.5, "nM") == "IC50 = 120.5 nM"


def test_campo_ausente_vira_vazio_nao_a_palavra_none(tmp_path):
    destino = tmp_path / "e.tsv"
    with EscritorEvidencias(destino) as esc:
        esc.escrever({"ligante": "x"})
    assert "None" not in destino.read_text(encoding="utf-8")


def test_barra_invertida_literal_tambem_volta_exata(tmp_path):
    nomes = ["a\\tb", "fim\\", "x\r\ny\nz", "#comeca com cerquilha"]
    destino = tmp_path / "e.tsv"
    with EscritorEvidencias(destino) as esc:
        for n in nomes:
            esc.escrever({"ligante": n})
    assert [l["ligante"] for l in ler_evidencias(destino)] == nomes
    assert len(destino.read_text(encoding="utf-8").splitlines()) == 1 + len(nomes)


def test_escrever_chave_desconhecida_levanta_valueerror(tmp_path):
    with EscritorEvidencias(tmp_path / "e.tsv") as esc:
        with pytest.raises(ValueError):
            esc.escrever({"ligante": "x", "coluna_inventada": "y"})


def test_formatar_atividade_float_inteiro_sem_ponto_zero():
    assert formatar_atividade("IC50", "=", 120.0, "nM") == "IC50 = 120 nM"


def test_formatar_atividade_relacao_vazia_e_omitida():
    assert formatar_atividade("IC50", "", 120.5, "nM") == "IC50 120.5 nM"


def test_linha_malformada_levanta_valueerror_com_numero_da_linha(tmp_path):
    cab = "#" + "\t".join(COLUNAS_EVIDENCIA) + "\n"
    n = len(COLUNAS_EVIDENCIA)
    curta = "\t".join(["a"] * (n - 1)) + "\n"
    longa = "\t".join(["a"] * (n + 1)) + "\n"
    for conteudo in (curta, longa):
        destino = tmp_path / "m.tsv"
        destino.write_text(cab + conteudo, encoding="utf-8")
        with pytest.raises(ValueError, match="linha 2"):
            list(ler_evidencias(destino))


# ===========================================================================
# Nenhum cabecalho publicado repete nome de coluna
# ===========================================================================
def test_nenhum_cabecalho_publicado_repete_nome_de_coluna():
    """`alvos_anotados.tsv` saia com `escore_rna_expression` DUAS vezes: a
    coluna vinha da lista enriquecida da etapa 1 (`COLUNAS_ENRIQUECIDOS`) e o
    bloco de expressao a repetia (`COLUNAS_ALVOS_EXTRA`).

    Nome repetido num cabecalho nao e cosmetico: `pandas.read_csv` renomeia a
    segunda para `escore_rna_expression.1`, e quem seleciona por nome pega uma
    coluna que nao e a documentada. A guarda vale para TODOS os cabecalhos
    publicados, e nao so para o que estava errado -- um cabecalho e contrato, e
    a soma de duas listas e exatamente onde a duplicata nasce."""
    from mods.portao import decisao
    from mods.portao import esquema as pesq
    from mods.ranque import esquema as resq
    from mods.evidencias.esquema import COLUNAS_EVIDENCIA

    cabecalhos = {
        "evidencias.tsv": list(COLUNAS_EVIDENCIA),
        "propriedades.tsv": pesq.COLUNAS_PROPRIEDADES,
        "alertas_bula.tsv": pesq.COLUNAS_ALERTAS_BULA,
        "portao.tsv": pesq.colunas_portao(decisao.CRITERIOS),
        "alvos_anotados.tsv": pesq.colunas_alvos_anotados(),
        "ranking.tsv": resq.COLUNAS_RANKING,
        "lista.tsv": resq.COLUNAS_LISTA,
        "nao_ranqueados.tsv": resq.COLUNAS_NAO_RANQUEADOS,
    }
    repetidas = {}
    for nome, colunas in cabecalhos.items():
        vistas, duplas = set(), []
        for c in colunas:
            (duplas.append(c) if c in vistas else vistas.add(c))
        if duplas:
            repetidas[nome] = duplas
    assert not repetidas, repetidas
