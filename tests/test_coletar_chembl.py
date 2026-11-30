# -*- coding: utf-8 -*-
"""O coletor de evidencia MEDIDA, por COMPOSTO.

Por que este arquivo existe
---------------------------
`input/evidencias_chembl.csv` sempre veio de uma COPIA MANUAL. O
`input/procedencia.json` registra a origem -- um CSV de 138 MB da base de
prospeccao, trazido por `mods/instantaneo.py` -- e o pipeline nunca gerou esse
arquivo. Duas consequencias:

* o acervo nao corresponde aos alvos da execucao: 175 mil linhas, a maioria de
  alvo que ninguem pediu;
* a VERSAO do ChEMBL nao entra no manifesto. O MD5 de um arquivo de 138 MB e
  tudo que amarra a medida.

A coleta e por COMPOSTO e nao por alvo, e a aritmetica e o motivo:

    por alvo      1 requisicao por ~1.000 ensaios do alvo -- barato com
                  poucos alvos, inviavel com os ~939 alvos humanos que o
                  enriquecimento de uma doenca produz
    por composto  1 requisicao por composto, e cobre TODOS os alvos de uma vez
    por par       ligantes x alvos -- inviavel sempre

Por composto tambem e o que a pergunta pede: o acervo passa a ser "tudo o que
se mediu DESTES compostos", e a etapa 1 filtra pelos alvos que importam.

O ligante casa pela InChIKey, com a mesma regra de `medido.py`: exata primeiro,
parental depois, e `correspondencia` registrando qual das duas foi.
"""
import json

import pytest

from mods.coletar_chembl import (SAIDA_OK, SAIDA_PARCIAL, CABECALHO,
                                 linhas_do_composto, main)

LIGANTES = "tests/dados/ligantes_minimo.tsv"


def _resposta(**campos):
    """Uma atividade como a API do ChEMBL a devolve, so com o que se usa."""
    linha = {"molecule_chembl_id": "CHEMBL29",
             "molecule_pref_name": "PENICILLIN G",
             "parent_molecule_chembl_id": "CHEMBL29",
             "target_chembl_id": "CHEMBL614622",
             "target_pref_name": "Streptococcus agalactiae",
             "target_organism": "Streptococcus agalactiae",
             "assay_description": "In vitro MIC against S. agalactiae",
             "assay_type": "F", "standard_type": "MIC",
             "standard_relation": "=", "standard_value": "0.25",
             "standard_units": "ug.mL-1", "pchembl_value": None,
             "activity_comment": None, "document_chembl_id": "CHEMBL1",
             "document_year": 2003, "document_journal": "JAC"}
    linha.update(campos)
    return linha


def test_o_cabecalho_e_o_que_medido_py_exige():
    """O arquivo gerado tem de ser lido por `medido.validar_cabecalho`, senao
    toda linha cai como 'sem alvo' e o resultado parece 'sem evidencia'."""
    from mods.evidencias.medido import COLUNAS_OBRIGATORIAS
    for coluna in COLUNAS_OBRIGATORIAS:
        assert coluna in CABECALHO, coluna


def test_uma_atividade_vira_uma_linha_do_csv():
    linhas = list(linhas_do_composto(
        {"nome": "Penicilina G", "inchikey": "JGSARLDLIJGVTE-MBNYWOFBSA-N",
         "inchikey_parental": "JGSARLDLIJGVTE-MBNYWOFBSA-N"},
        [_resposta()], correspondencia="exata"))
    assert len(linhas) == 1
    l = linhas[0]
    assert l["InChIKey"] == "JGSARLDLIJGVTE-MBNYWOFBSA-N"
    assert l["alvo"] == "Streptococcus agalactiae"
    assert l["organismo_alvo"] == "Streptococcus agalactiae"
    assert l["medida"] == "MIC" and l["relacao"] == "=" and l["valor"] == "0.25"
    assert l["unidade"] == "ug.mL-1"
    assert l["pchembl"] == ""
    assert l["correspondencia"] == "exata"
    assert l["molecula_ensaiada"] == "CHEMBL29"
    assert l["ano"] == "2003"


def test_alvo_sem_nome_nao_e_inventado():
    """`medido.py` descarta linha sem alvo ou com `Unchecked`. Escrever um
    nome no lugar faria a linha casar com um alvo que o ensaio nao mediu."""
    linhas = list(linhas_do_composto(
        {"nome": "x", "inchikey": "A" * 27, "inchikey_parental": "A" * 27},
        [_resposta(target_pref_name=None, target_organism=None)],
        correspondencia="exata"))
    assert linhas[0]["alvo"] == "" and linhas[0]["organismo_alvo"] == ""


def test_pchembl_da_fonte_e_copiado_e_nao_calculado():
    """Quem converte MIC em ug/mL para pchembl e `medido.py`, na etapa 1, com
    a massa molar. O coletor COPIA a fonte -- derivar aqui tambem poria a
    mesma conta em dois lugares."""
    linhas = list(linhas_do_composto(
        {"nome": "x", "inchikey": "A" * 27, "inchikey_parental": "A" * 27},
        [_resposta(pchembl_value="7.5")], correspondencia="exata"))
    assert linhas[0]["pchembl"] == "7.5"


def test_estereoisomero_e_rotulado_e_nao_descartado():
    """A molecula ensaiada pode ser outra: `medido.py` mantem a linha e a
    rotula, e quem le filtra por `correspondencia_ligante`. O rotulo tem de
    chegar correto daqui."""
    linhas = list(linhas_do_composto(
        {"nome": "x", "inchikey": "A" * 27, "inchikey_parental": "B" * 27},
        [_resposta()], correspondencia="estereoisomero"))
    assert linhas[0]["correspondencia"] == "estereoisomero"


# ===========================================================================
# A CLI
# ===========================================================================
def _coletor(respostas, falhas=()):
    """Substitui a rede: devolve (atividades, correspondencia) por InChIKey.

    Aceita a chave exata OU a parental, porque o coletor recebe as duas e a
    fixture tem ligante em que elas diferem (cloridrato de duloxetina)."""
    def obter(inchikey, parental):
        if inchikey in falhas or parental in falhas:
            raise OSError(f"rede caiu em {inchikey or parental}")
        for chave in (inchikey, parental):
            if chave in respostas:
                return respostas[chave]
        return [], "exata"
    return obter


def test_escreve_o_csv_e_o_manifesto(tmp_path):
    saida = tmp_path / "evidencias_chembl.csv"
    codigo = main(["--ligantes", LIGANTES, "--saida", str(saida)],
                  obter=_coletor({}), versao_chembl="ChEMBL_35")
    assert codigo == SAIDA_OK
    assert saida.exists()
    assert saida.read_text(encoding="utf-8").splitlines()[0] == \
        ",".join(CABECALHO)
    manifesto = json.loads((tmp_path / "evidencias_chembl.manifesto.json")
                           .read_text(encoding="utf-8"))
    assert manifesto["versoes"]["chembl"]
    assert manifesto["contagens"]["compostos_consultados"] >= 1


def test_a_versao_do_chembl_entra_no_manifesto(tmp_path):
    """O que a copia manual nao tinha. Sem a versao, duas coletas em meses
    diferentes sao indistinguiveis."""
    saida = tmp_path / "e.csv"
    main(["--ligantes", LIGANTES, "--saida", str(saida)], obter=_coletor({}),
         versao_chembl="ChEMBL_99")
    manifesto = json.loads((tmp_path / "e.manifesto.json")
                           .read_text(encoding="utf-8"))
    assert manifesto["versoes"]["chembl"] == "ChEMBL_99"


def test_falha_num_composto_nao_derruba_os_outros(tmp_path):
    """Uma lista de 107 mil compostos nao pode perder tudo por uma requisicao.
    Codigo 3: a saida existe e esta incompleta, e o manifesto registra."""
    from mods.evidencias.entrada import ler_ligantes
    ligs, _ = ler_ligantes(LIGANTES)
    chaves = [l["inchikey_parental"] for l in ligs]
    assert len(chaves) >= 2
    saida = tmp_path / "e.csv"
    codigo = main(["--ligantes", LIGANTES, "--saida", str(saida)],
                  obter=_coletor({chaves[1]: ([_resposta()], "exata")},
                                 falhas={chaves[0]}),
                  versao_chembl="ChEMBL_35")
    assert codigo == SAIDA_PARCIAL
    linhas = saida.read_text(encoding="utf-8").splitlines()
    assert len(linhas) == 2, linhas          # cabecalho + a linha que deu
    manifesto = json.loads((tmp_path / "e.manifesto.json")
                           .read_text(encoding="utf-8"))
    assert manifesto["parametros"]["execucao_parcial"] is True
    assert manifesto["contagens"]["problemas"] == 1


def test_a_saida_nao_e_publicada_pela_metade(tmp_path):
    """Temporario e troca, como o resto do pipeline: uma interrupcao no meio
    nao pode deixar um CSV truncado no lugar do destino."""
    saida = tmp_path / "e.csv"
    saida.write_text("ANTIGO\n", encoding="utf-8")

    def explode(inchikey, parental):
        raise KeyboardInterrupt

    with pytest.raises(KeyboardInterrupt):
        main(["--ligantes", LIGANTES, "--saida", str(saida)], obter=explode,
             versao_chembl="ChEMBL_35")
    assert saida.read_text(encoding="utf-8") == "ANTIGO\n"


def test_o_csv_gerado_e_lido_por_medido_py(tmp_path):
    """O teste que fecha o circuito: o arquivo que o coletor escreve passa
    pelo validador da etapa 1 e produz linha de evidencia."""
    from mods.evidencias.medido import linhas_medidas, validar_cabecalho
    from mods.evidencias.entrada import ler_ligantes

    ligs, _ = ler_ligantes(LIGANTES)
    saida = tmp_path / "e.csv"
    main(["--ligantes", LIGANTES, "--saida", str(saida)],
         versao_chembl="ChEMBL_35",
         obter=_coletor({l["inchikey_parental"]: ([_resposta(
             molecule_chembl_id="CHEMBL1", target_pref_name="SERT",
             target_organism="Homo sapiens")], "exata") for l in ligs}))
    validar_cabecalho(str(saida))
    alvos = [{"alvo_chembl_id": "", "alvo": "SERT", "organismo": "Homo sapiens"}]
    emitidas = list(linhas_medidas(str(saida), ligs, alvos))
    assert emitidas, "o CSV do coletor nao produziu evidencia na etapa 1"
    assert all(e["tipo_evidencia"] == "medido" for e in emitidas)


# ===========================================================================
# Interrupcao nao pode custar a rede ja gasta
# ===========================================================================
# Defeito da MESMA CLASSE que `pdb.completar` tinha e que foi consertada nesta
# arvore: acumular tudo e gravar so no fim. MEDIDO: a coleta dos 126
# antibioticos do Orange Book levou ~8 minutos e 218.069 linhas; uma
# interrupcao perdia as duas coisas, e com os 107.123 ligantes da base real
# seriam horas.
#
# O destino continua sendo publicado de forma ATOMICA -- ele nunca fica meio
# escrito. O que muda e que ele e publicado A CADA LOTE, com o manifesto ao
# lado marcando `execucao_parcial`, e `--retomar` le o que ja esta la.
def test_a_coleta_interrompida_deixa_no_disco_o_que_a_rede_ja_custou(tmp_path):
    """O progresso vai para `<saida>.parcial`, e NAO para o destino.

    As duas garantias tem de valer juntas, e elas se contradiziam na minha
    primeira tentativa: publicar o parcial no destino salvava a rede e
    DESTRUIA uma coleta completa anterior que estivesse ali. O arquivo
    separado -- a mesma convencao `.parcial` que `empacotar.py` ja usa --
    atende as tres: o destino nunca fica meio escrito, o destino anterior
    nunca e trocado por um parcial, e a rede nunca se perde.
    """
    saida = tmp_path / "e.csv"
    vistos = []

    def obter(inchikey, parental):
        vistos.append(inchikey or parental)
        if len(vistos) > 1:
            raise KeyboardInterrupt
        return [_resposta()], "exata"

    with pytest.raises(KeyboardInterrupt):
        main(["--ligantes", "tests/dados/ligantes_minimo.tsv",
              "--saida", str(saida)], obter=obter, versao_chembl="ChEMBL_35",
             a_cada=1)
    assert not saida.exists(), "o destino foi escrito por uma coleta parcial"
    parcial = tmp_path / "e.csv.parcial"
    linhas = parcial.read_text(encoding="utf-8").splitlines()
    assert len(linhas) > 1, "o parcial nao guardou o que a rede custou"


def test_o_parcial_nao_substitui_uma_coleta_completa_anterior(tmp_path):
    """A garantia que a primeira tentativa quebrou."""
    saida = tmp_path / "e.csv"
    saida.write_text("COLETA,COMPLETA,ANTERIOR\n", encoding="utf-8")

    def obter(inchikey, parental):
        raise KeyboardInterrupt

    with pytest.raises(KeyboardInterrupt):
        main(["--ligantes", "tests/dados/ligantes_minimo.tsv",
              "--saida", str(saida)], obter=obter, versao_chembl="ChEMBL_35",
             a_cada=1)
    assert saida.read_text(encoding="utf-8") == "COLETA,COMPLETA,ANTERIOR\n"


def test_o_parcial_e_removido_quando_a_coleta_termina(tmp_path):
    """Ele e arquivo de RETOMADA, nao saida. Deixa-lo para tras faria a
    proxima execucao com --retomar pular compostos por causa de uma coleta que
    ja foi concluida e publicada."""
    saida = tmp_path / "e.csv"
    main(["--ligantes", "tests/dados/ligantes_minimo.tsv", "--saida",
          str(saida)], obter=_coletor({}), versao_chembl="ChEMBL_35")
    assert saida.exists()
    assert not (tmp_path / "e.csv.parcial").exists()


def test_retomar_nao_consulta_de_novo_quem_ja_esta_na_saida(tmp_path):
    """Retomar e o caso NORMAL depois de uma interrupcao, e ele tem de ser
    barato: o que ja esta na saida nao volta a rede."""
    from mods.evidencias.entrada import ler_ligantes

    ligs, _ = ler_ligantes("tests/dados/ligantes_minimo.tsv")
    saida = tmp_path / "e.csv"
    chamadas = []

    def obter(inchikey, parental):
        chamadas.append(inchikey or parental)
        return [_resposta(molecule_chembl_id="CHEMBL1")], "exata"

    main(["--ligantes", "tests/dados/ligantes_minimo.tsv", "--saida",
          str(saida)], obter=obter, versao_chembl="ChEMBL_35")
    primeira = list(chamadas)
    assert len(primeira) == len(ligs)

    chamadas.clear()
    main(["--ligantes", "tests/dados/ligantes_minimo.tsv", "--saida",
          str(saida), "--retomar"], obter=obter, versao_chembl="ChEMBL_35")
    assert chamadas == [], "retomar consultou de novo quem ja estava na saida"
    # E a saida nao encolheu.
    assert len(saida.read_text(encoding="utf-8").splitlines()) == \
        len(primeira) + 1


def test_sem_retomar_a_saida_e_refeita(tmp_path):
    """Sem a flag, a saida anterior nao e lida: uma coleta nova sobre a mesma
    lista tem de poder substituir a antiga, senao um acervo velho contaminaria
    o novo em silencio."""
    saida = tmp_path / "e.csv"
    saida.write_text("InChIKey,composto\nLIXO,LIXO\n", encoding="utf-8")

    def obter(inchikey, parental):
        return [], "exata"

    main(["--ligantes", "tests/dados/ligantes_minimo.tsv", "--saida",
          str(saida)], obter=obter, versao_chembl="ChEMBL_35")
    assert "LIXO" not in saida.read_text(encoding="utf-8")
