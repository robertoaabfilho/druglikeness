# -*- coding: utf-8 -*-
"""Declarar alvo por acesso UniProt.

Por que isto existe
-------------------
O UniProt e o NIVEL 1 da identidade de alvo em todo o pipeline -- e por ele
que `entrada._identidade`, `dominio.carregar_referencias` e `faixa` casam, e e
ele que faz a juncao da zona de dominio acertar. Mas ele nao podia ser
DECLARADO: as colunas aceitas em `--alvos` eram `alvo_chembl_id`, `alvo` e
`organismo`, e o UniProt so aparecia DERIVADO do ID do ChEMBL, por
`_anotar_uniprot`.

Quem sabe qual proteina quer -- e quem pesquisa patogeno costuma saber, porque
o ChEMBL nomeia alvo de forma instavel -- tinha de descobrir o ID do ChEMBL
primeiro.

Um acesso expande para TODOS os alvos do ChEMBL que o contem
-----------------------------------------------------------
Requisito do usuario, e esta certo: a mesma proteina aparece no ChEMBL como
`SINGLE PROTEIN` e dentro de `PROTEIN COMPLEX`, `PROTEIN FAMILY` ou
`SELECTIVITY GROUP`, e cada um desses alvos tem o SEU conjunto de ensaios.
Ficar com um so jogaria fora a medida dos outros.

Nao ha risco de dobrar ensaio nisso: alvos com IDs do ChEMBL diferentes tem
conjuntos de ensaio diferentes, e a faixa agrega por `max`. O que a
deduplicacao existe para impedir e o MESMO alvo pedido duas vezes (uma por ID,
outra por nome), que repetiria cada ensaio dele.

O acesso declarado fica em `uniprot_declarado`, e nao em `uniprot`: a segunda
e a identidade ANOTADA, e sobrescreve-la com o acesso pedido colapsaria a
expansao de volta -- os varios alvos voltariam a ser um.
"""
import pytest

from mods.evidencias.entrada import RE_UNIPROT, ler_alvos


def _lista(tmp_path, texto, nome="alvos.txt"):
    caminho = tmp_path / nome
    caminho.write_text(texto, encoding="utf-8")
    return str(caminho)


def _expansor(mapa):
    """Substitui a rede: acesso -> alvos do ChEMBL que o contem."""
    def expandir(acesso):
        return mapa[acesso]
    return expandir


ALVOS_DE_Q15858 = [
    {"chembl_id": "CHEMBL4296", "nome": "Sodium channel Nav1.7",
     "organismo": "Homo sapiens", "tipo": "SINGLE PROTEIN"},
    {"chembl_id": "CHEMBL2362994", "nome": "Voltage-gated sodium channel",
     "organismo": "Homo sapiens", "tipo": "PROTEIN FAMILY"},
]


# ===========================================================================
# O reconhecimento do acesso
# ===========================================================================
@pytest.mark.parametrize("acesso", [
    "P35372",      # receptor opioide mu
    "Q15858",      # SCN9A
    "A0A023GPI8",  # acesso longo, 10 caracteres
    "O14733",
])
def test_reconhece_acesso_uniprot(acesso):
    assert RE_UNIPROT.fullmatch(acesso), acesso


@pytest.mark.parametrize("nao", [
    "CHEMBL228",   # ID do ChEMBL, que ja tem caminho proprio
    "SCN9A",       # simbolo de gene
    "P3537",       # curto
    "35372",
    "",
])
def test_nao_confunde_outra_coisa_com_acesso(nao):
    assert not RE_UNIPROT.fullmatch(nao), nao


# ===========================================================================
# Na lista de alvos
# ===========================================================================
def test_acesso_na_lista_expande_para_todos_os_alvos_do_chembl(tmp_path):
    caminho = _lista(tmp_path, "Q15858   # SCN9A, Nav1.7\n")
    alvos, problemas = ler_alvos(
        caminho, expandir_uniprot=_expansor({"Q15858": ALVOS_DE_Q15858}))
    assert [a["alvo_chembl_id"] for a in alvos] == ["CHEMBL4296", "CHEMBL2362994"]
    assert [a["alvo"] for a in alvos] == ["Sodium channel Nav1.7",
                                          "Voltage-gated sodium channel"]
    assert all(a["organismo"] == "Homo sapiens" for a in alvos)
    assert all(a["uniprot_declarado"] == "Q15858" for a in alvos)
    assert not [p for p in problemas if p.gravidade == "erro"]


def test_a_expansao_nao_e_colapsada_pela_deduplicacao(tmp_path):
    """O acesso declarado vai em `uniprot_declarado` e NAO em `uniprot`. Se
    fosse em `uniprot`, `_identidade` daria a mesma chave para os dois alvos e
    a deduplicacao os reduziria a um -- desfazendo exatamente o que o
    requisito pede."""
    caminho = _lista(tmp_path, "Q15858\n")
    alvos, _ = ler_alvos(caminho,
                         expandir_uniprot=_expansor({"Q15858": ALVOS_DE_Q15858}))
    assert len(alvos) == 2
    assert all(not a.get("uniprot") for a in alvos)


def test_acesso_sem_alvo_no_chembl_e_relatado_e_nao_inventado(tmp_path):
    """O caso das enzimas do LOS de C. jejuni: a proteina existe no UniProt e
    NAO existe como alvo do ChEMBL. Sem alvo nao ha acervo medido nem coluna
    no modelo, e o pipeline tem de dizer isso em vez de fabricar uma linha."""
    caminho = _lista(tmp_path, "Q9EYC9   # CstII, sialiltransferase\n")
    alvos, problemas = ler_alvos(caminho,
                                 expandir_uniprot=_expansor({"Q9EYC9": []}))
    assert alvos == []
    assert len(problemas) == 1
    assert "Q9EYC9" in problemas[0].mensagem
    assert "ChEMBL" in problemas[0].mensagem


def test_sem_expansor_a_leitura_segue_offline_e_avisa(tmp_path):
    """A leitura de entrada e PURA por contrato -- a suite exige. Sem rede o
    acesso nao pode ser expandido, e a linha fica com a identidade declarada e
    o resto vazio, com AVISO (nao erro): nao se perdeu nada, nao se avaliou."""
    caminho = _lista(tmp_path, "Q15858\n")
    alvos, problemas = ler_alvos(caminho)
    assert len(alvos) == 1
    assert alvos[0]["uniprot_declarado"] == "Q15858"
    assert alvos[0]["alvo_chembl_id"] == "" and alvos[0]["alvo"] == ""
    assert [p.gravidade for p in problemas] == ["aviso"]


def test_acesso_e_id_do_chembl_na_mesma_lista(tmp_path):
    caminho = _lista(tmp_path, "CHEMBL233\nQ15858\n")
    alvos, _ = ler_alvos(caminho,
                         expandir_uniprot=_expansor({"Q15858": ALVOS_DE_Q15858}))
    assert [a["alvo_chembl_id"] for a in alvos] == [
        "CHEMBL233", "CHEMBL4296", "CHEMBL2362994"]


# ===========================================================================
# Na tabela de alvos
# ===========================================================================
def test_coluna_uniprot_na_tabela(tmp_path):
    caminho = _lista(tmp_path, "uniprot\torganismo\nQ15858\t\n", nome="a.tsv")
    alvos, _ = ler_alvos(caminho,
                         expandir_uniprot=_expansor({"Q15858": ALVOS_DE_Q15858}))
    assert len(alvos) == 2
    assert all(a["uniprot_declarado"] == "Q15858" for a in alvos)


def test_a_tabela_aceita_uniprot_sozinho_sem_exigir_alvo_e_organismo(tmp_path):
    """Antes a tabela exigia `alvo_chembl_id`, ou `alvo` E `organismo`. Um
    arquivo so com `uniprot` caia como cabecalho invalido."""
    caminho = _lista(tmp_path, "uniprot\nP35372\n", nome="a.tsv")
    alvos, problemas = ler_alvos(
        caminho, expandir_uniprot=_expansor({"P35372": [
            {"chembl_id": "CHEMBL233", "nome": "Mu opioid receptor",
             "organismo": "Homo sapiens", "tipo": "SINGLE PROTEIN"}]}))
    assert [a["alvo_chembl_id"] for a in alvos] == ["CHEMBL233"]
    assert not [p for p in problemas if p.gravidade == "erro"]


def test_falha_de_rede_num_acesso_nao_derruba_os_outros(tmp_path):
    caminho = _lista(tmp_path, "Q15858\nP35372\n")

    def expandir(acesso):
        if acesso == "Q15858":
            raise OSError("rede caiu")
        return [{"chembl_id": "CHEMBL233", "nome": "MOR",
                 "organismo": "Homo sapiens", "tipo": "SINGLE PROTEIN"}]

    alvos, problemas = ler_alvos(caminho, expandir_uniprot=expandir)
    assert [a["alvo_chembl_id"] for a in alvos] == ["CHEMBL233"]
    assert any("Q15858" in p.mensagem for p in problemas)


# ===========================================================================
# A expansao ONLINE, sobre a lista ja lida offline
# ===========================================================================
# A leitura de `--alvos` acontece ANTES de o cache de rede abrir, por contrato:
# entrada vazia, coluna faltando e organismo ausente tem de virar erro sem
# gastar requisicao. A expansao exige rede, entao ela e um segundo passo sobre
# a lista ja lida -- a mesma forma de `reidentificar_alvos`, que anota o
# UniProt depois, com o cache em maos.
def test_expande_os_marcadores_deixados_pela_leitura_offline():
    from mods.evidencias.entrada import expandir_alvos_declarados

    alvos = [{"alvo_chembl_id": "CHEMBL233", "alvo": "", "organismo": "",
              "origem_alvo": "usuario"},
             {"alvo_chembl_id": "", "alvo": "", "organismo": "",
              "uniprot_declarado": "Q15858", "origem_alvo": "usuario"}]
    problemas = []
    saida = expandir_alvos_declarados(
        alvos, _expansor({"Q15858": ALVOS_DE_Q15858}), problemas)
    assert [a["alvo_chembl_id"] for a in saida] == [
        "CHEMBL233", "CHEMBL4296", "CHEMBL2362994"]
    assert not problemas


def test_a_expansao_preserva_a_ordem_e_o_alvo_que_nao_e_de_uniprot():
    from mods.evidencias.entrada import expandir_alvos_declarados

    alvos = [{"alvo_chembl_id": "", "alvo": "", "organismo": "",
              "uniprot_declarado": "P35372", "origem_alvo": "usuario"},
             {"alvo_chembl_id": "CHEMBL233", "alvo": "x", "organismo": "y",
              "origem_alvo": "usuario"}]
    saida = expandir_alvos_declarados(alvos, _expansor({"P35372": [
        {"chembl_id": "CHEMBL999", "nome": "a", "organismo": "b",
         "tipo": "SINGLE PROTEIN"}]}), [])
    assert [a["alvo_chembl_id"] for a in saida] == ["CHEMBL999", "CHEMBL233"]


def test_alvo_ja_expandido_nao_e_expandido_de_novo():
    """Idempotencia: a linha que ja tem ID do ChEMBL passou pela expansao ou
    veio com ID. Reexpandi-la multiplicaria o alvo a cada execucao."""
    from mods.evidencias.entrada import expandir_alvos_declarados

    alvos = [{"alvo_chembl_id": "CHEMBL4296", "alvo": "Nav1.7",
              "organismo": "Homo sapiens", "uniprot_declarado": "Q15858",
              "origem_alvo": "usuario"}]

    def nunca(acesso):
        raise AssertionError("nao deveria consultar")

    assert expandir_alvos_declarados(alvos, nunca, []) == alvos


def test_sem_expansor_a_lista_passa_intacta():
    from mods.evidencias.entrada import expandir_alvos_declarados
    alvos = [{"alvo_chembl_id": "", "alvo": "", "organismo": "",
              "uniprot_declarado": "Q15858", "origem_alvo": "usuario"}]
    assert expandir_alvos_declarados(alvos, None, []) == alvos


# ===========================================================================
# Dois defeitos achados pela EXECUCAO real, nao pela suite
# ===========================================================================
def test_dois_acessos_diferentes_nao_colapsam_antes_de_expandir():
    """Defeito que a execucao de C. jejuni pegou.

    A leitura offline deixa um MARCADOR por acesso, com `alvo_chembl_id`,
    `alvo` e `organismo` vazios. `_identidade` cai no nivel 3 -- nome +
    organismo -- e dois marcadores de acessos DIFERENTES dao a mesma chave
    `("nome", "", "")`. A deduplicacao os colapsava num so, ANTES de a
    expansao rodar.

    Medido: declarando Q9LAK3 (CstII) e Q9RGF1 (CstI), a etapa 1 avisou
    `alvo repetido na entrada ( ())` e o Q9RGF1 DESAPARECEU em silencio -- o
    pesquisador pediu dois alvos, um sumiu, e a unica pista era um aviso com
    o nome vazio entre parenteses.
    """
    from mods.evidencias.entrada import _identidade

    a = {"alvo_chembl_id": "", "alvo": "", "organismo": "",
         "uniprot_declarado": "Q9LAK3"}
    b = {"alvo_chembl_id": "", "alvo": "", "organismo": "",
         "uniprot_declarado": "Q9RGF1"}
    assert _identidade(a) != _identidade(b)


def test_os_dois_marcadores_sobrevivem_a_leitura(tmp_path):
    """O mesmo defeito, pela porta da frente."""
    caminho = _lista(tmp_path, "Q9LAK3\nQ9RGF1\n")
    alvos, _ = ler_alvos(caminho)
    assert [a["uniprot_declarado"] for a in alvos] == ["Q9LAK3", "Q9RGF1"]


def test_cada_acesso_sem_alvo_no_chembl_e_relatado_em_separado(tmp_path):
    """E a consequencia que importa: DOIS acessos sem cobertura produzem DOIS
    erros nomeados. Um erro so faria o pesquisador acreditar que o outro
    acesso foi aceito."""
    caminho = _lista(tmp_path, "Q9LAK3\nQ9RGF1\n")
    alvos, problemas = ler_alvos(
        caminho, expandir_uniprot=_expansor({"Q9LAK3": [], "Q9RGF1": []}))
    assert alvos == []
    nomeados = [p.mensagem for p in problemas if p.gravidade == "erro"]
    assert len(nomeados) == 2
    assert any("Q9LAK3" in m for m in nomeados)
    assert any("Q9RGF1" in m for m in nomeados)
