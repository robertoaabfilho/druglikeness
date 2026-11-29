# -*- coding: utf-8 -*-
"""Anotar `pchembl` em `referencias_alvo.tsv` SEM mexer nas linhas.

Por que isto existe, e por que so acrescenta coluna
---------------------------------------------------
`similar_pchembl` responde "o conhecido mais parecido age ali com que forca?",
e o arquivo de referencias foi coletado com o filtro `pchembl >= 6` mas sem
guardar o VALOR.

Recoletar o arquivo do zero mudaria o conjunto de linhas -- o ChEMBL andou
desde a coleta --, e a contagem de referencias por alvo e o que decide
`indeterminado` em `dominio.MIN_REFERENCIAS` (o salto medido esta entre 373 e
1.549, o corte declarado e 500). Trocar linhas aqui mudaria zonas e, por elas,
a ORDEM do ranking, de carona numa mudanca que era para ser de coluna. Entao
este script so ACRESCENTA a coluna, por junção em (alvo, molecula), e levanta
erro se o conjunto de linhas nao sair identico.

Molecula que a consulta nao encontrar fica com a celula VAZIA, nao com zero:
zero afirmaria afinidade nenhuma sobre um ativo selecionado por ter
pchembl >= 6.

Nenhum teste usa rede: o buscador e injetado.
"""
from mods import anotar_pchembl


def _arquivo(tmp_path, linhas, cabecalho=None):
    p = tmp_path / "referencias_alvo.tsv"
    cab = cabecalho or "#alvo_chembl_id\tuniprot\tmolecula_chembl_id\tsmiles"
    p.write_text(cab + "\n" + "\n".join(linhas) + "\n", encoding="utf-8")
    return p


def _obter(mapa, pedidos=None):
    def obter(alvo):
        if pedidos is not None:
            pedidos.append(alvo)
        return mapa.get(alvo, {})
    return obter


# Nenhum teste pode cair na rede: a repescagem par a par tambem e injetada em
# TODOS eles, e esta versao falha o teste se for chamada sem que o teste a
# esperasse -- foi assim que a primeira versao destes testes ficou pendurada
# consultando o ChEMBL de verdade.
def _sem_repescagem(alvo, molecula):
    raise AssertionError(f"repescagem nao esperada: {alvo} {molecula}")


def test_acrescenta_a_coluna_mantendo_as_linhas(tmp_path):
    p = _arquivo(tmp_path, ["CHEMBL233\tP35372\tCHEMBL70\tCCO",
                            "CHEMBL233\tP35372\tCHEMBL71\tCCC"])
    n, sem = anotar_pchembl.anotar(
        p, obter=_obter({"CHEMBL233": {"CHEMBL70": 8.9, "CHEMBL71": 6.4}}),
        obter_par=_sem_repescagem)
    assert (n, sem) == (2, 0)
    linhas = p.read_text(encoding="utf-8").splitlines()
    assert linhas[0].endswith("\tpchembl")
    assert linhas[1] == "CHEMBL233\tP35372\tCHEMBL70\tCCO\t8.9"
    assert linhas[2] == "CHEMBL233\tP35372\tCHEMBL71\tCCC\t6.4"


def test_molecula_nao_encontrada_fica_vazia(tmp_path):
    p = _arquivo(tmp_path, ["CHEMBL233\tP35372\tCHEMBL70\tCCO",
                            "CHEMBL233\tP35372\tCHEMBL_SUMIU\tCCC"])
    n, sem = anotar_pchembl.anotar(
        p, obter=_obter({"CHEMBL233": {"CHEMBL70": 8.9}}),
        obter_par=lambda alvo, molecula: None)
    assert (n, sem) == (1, 1)
    assert p.read_text(encoding="utf-8").splitlines()[2].endswith("CCC\t")


def test_consulta_cada_alvo_uma_vez(tmp_path):
    p = _arquivo(tmp_path, ["CHEMBL233\tP35372\tCHEMBL70\tCCO",
                            "CHEMBL233\tP35372\tCHEMBL71\tCCC",
                            "CHEMBL228\tP31645\tCHEMBL72\tCCCC"])
    pedidos = []
    anotar_pchembl.anotar(p, obter=_obter({}, pedidos),
                          obter_par=lambda alvo, molecula: None)
    assert sorted(pedidos) == ["CHEMBL228", "CHEMBL233"]


def test_arquivo_que_ja_tem_a_coluna_e_atualizado_sem_duplicar(tmp_path):
    """Rodar duas vezes nao pode criar `pchembl` duas vezes nem mudar as
    linhas."""
    p = _arquivo(tmp_path, ["CHEMBL233\tP35372\tCHEMBL70\tCCO\t"],
                 cabecalho="#alvo_chembl_id\tuniprot\tmolecula_chembl_id\t"
                           "smiles\tpchembl")
    anotar_pchembl.anotar(p, obter=_obter({"CHEMBL233": {"CHEMBL70": 8.9}}),
                          obter_par=_sem_repescagem)
    linhas = p.read_text(encoding="utf-8").splitlines()
    assert linhas[0].count("pchembl") == 1
    assert linhas[1] == "CHEMBL233\tP35372\tCHEMBL70\tCCO\t8.9"


def test_a_contagem_por_alvo_nao_muda(tmp_path):
    """A guarda que protege a ordem do ranking: `n` por alvo decide
    `indeterminado`, e `indeterminado` desempata o ranking."""
    p = _arquivo(tmp_path, ["CHEMBL233\tP35372\tCHEMBL70\tCCO",
                            "CHEMBL233\tP35372\tCHEMBL71\tCCC",
                            "CHEMBL228\tP31645\tCHEMBL72\tCCCC"])
    antes = p.read_text(encoding="utf-8")
    anotar_pchembl.anotar(p, obter=_obter({"CHEMBL233": {"CHEMBL70": 8.9}}),
                          obter_par=lambda alvo, molecula: None)
    def chaves(texto):
        return [l.split("\t")[:4] for l in texto.splitlines()[1:]]
    assert chaves(p.read_text(encoding="utf-8")) == chaves(antes)


def test_falta_de_coluna_de_molecula_e_erro(tmp_path):
    """Sem `molecula_chembl_id` nao ha chave de juncao, e anotar por posicao
    colaria o pchembl de uma molecula noutra."""
    p = _arquivo(tmp_path, ["CHEMBL233\tCCO"],
                 cabecalho="#alvo_chembl_id\tsmiles")
    try:
        anotar_pchembl.anotar(p, obter=_obter({}),
                              obter_par=_sem_repescagem)
    except ValueError as e:
        assert "molecula_chembl_id" in str(e)
    else:
        raise AssertionError("deveria ter levantado ValueError")


# ------------------------------------------------------------- repescagem
def test_o_que_a_consulta_em_lote_nao_trouxe_e_pedido_par_a_par(tmp_path):
    """A paginacao por offset do ChEMBL nao e estavel sem ordenacao, e a
    primeira execucao real deixou 2.631 das 5.790 linhas de CHEMBL233 vazias
    enquanto o par existia na API (CHEMBL100574, Ki 6,64, ensaio B).

    A celula vazia nao reclamava de nada: o arquivo sairia incompleto e
    `similar_pchembl` mentiria por omissao. Entao o que falta no lote e pedido
    par a par, que e consulta exata.
    """
    p = _arquivo(tmp_path, ["CHEMBL233\tP35372\tCHEMBL70\tCCO",
                            "CHEMBL233\tP35372\tCHEMBL_FALTOU\tCCC"])
    pares = []

    def obter_par(alvo, molecula):
        pares.append((alvo, molecula))
        return 7.25

    n, sem = anotar_pchembl.anotar(
        p, obter=_obter({"CHEMBL233": {"CHEMBL70": 8.9}}),
        obter_par=obter_par)
    assert pares == [("CHEMBL233", "CHEMBL_FALTOU")]
    assert (n, sem) == (2, 0)
    assert p.read_text(encoding="utf-8").splitlines()[2].endswith("CCC\t7.25")


def test_par_que_nao_existe_mesmo_fica_vazio(tmp_path):
    """Repescagem sem resultado e resposta: o par nao tem medida que passe o
    filtro. Vazio, nunca zero."""
    p = _arquivo(tmp_path, ["CHEMBL233\tP35372\tCHEMBL_SUMIU\tCCC"])
    n, sem = anotar_pchembl.anotar(
        p, obter=_obter({}), obter_par=lambda alvo, molecula: None)
    assert (n, sem) == (0, 1)
    assert p.read_text(encoding="utf-8").splitlines()[1].endswith("CCC\t")
