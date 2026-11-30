# -*- coding: utf-8 -*-
"""Evidencia medida: linhas de ensaio do ChEMBL, sem rede e sem o arquivo de 60 MB."""
from mods.evidencias.chembl import ListaTruncada, RespostaInesperada
from mods.evidencias.medido import linhas_medidas

AMOSTRA = "tests/dados/evidencias_amostra.csv"


def _lig(nome, chave):
    return {"nome": nome, "inchikey": chave, "inchikey_parental": chave}


LIGANTES = [
    _lig("composto-hts", "AAASNKNLMQBKFV-UHFFFAOYSA-N"),
    _lig("ligante-3-ensaios", "AAOVKJBEBIDNHE-UHFFFAOYSA-N"),
    _lig("pregabalin", "AYXYPKUFHZROOJ-ZETCQYMHSA-N"),
    _lig("ligante-limite", "BIXJFIJYBLJTMK-MEBBXXQBSA-N"),
    _lig("ligante-pct", "FJUKDAZEABGEIH-UHFFFAOYSA-N"),
    _lig("ligante-estereo", "AABSZBMLGKTAOK-IPPJXQLGSA-N"),
]
ALVOS = [
    {"alvo_chembl_id": "CHEMBL1", "alvo": "Microtubule-associated protein tau",
     "organismo": "Homo sapiens"},
    {"alvo_chembl_id": "CHEMBL2", "alvo": "Translocator protein",
     "organismo": "Rattus norvegicus"},
    {"alvo_chembl_id": "CHEMBL3", "alvo": "Kallikrein-7", "organismo": "Homo sapiens"},
    {"alvo_chembl_id": "CHEMBL4", "alvo": "Alpha-1A adrenergic receptor",
     "organismo": "Homo sapiens"},
    {"alvo_chembl_id": "CHEMBL5", "alvo": "Histamine H1 receptor",
     "organismo": "Homo sapiens"},
    {"alvo_chembl_id": "CHEMBL6", "alvo": "Voltage-dependent calcium channel",
     "organismo": "Homo sapiens"},
    {"alvo_chembl_id": "CHEMBL7",
     "alvo": "Peroxisome proliferator-activated receptor alpha",
     "organismo": "Homo sapiens"},
]


def test_registro_em_porcentagem_nao_preenche_pchembl():
    # Review Focus 4: 120 nM e 78% nao se ordenam; pchembl e a unica coluna comparavel.
    linhas = list(linhas_medidas(AMOSTRA, LIGANTES, ALVOS))
    pct = [l for l in linhas if l["unidade"] == "%"]
    assert pct and all(l["pchembl"] == "" for l in pct)
    assert all(l["valor"] != "" for l in pct)


def test_triagem_hts_e_marcada():
    linhas = list(linhas_medidas(AMOSTRA, LIGANTES, ALVOS))
    assert any(l["triagem_hts"] == "sim" for l in linhas)
    assert any(l["triagem_hts"] == "nao" for l in linhas)


def test_relacao_de_limite_inferior_entra_marcada():
    linhas = list(linhas_medidas(AMOSTRA, LIGANTES, ALVOS))
    assert any(l["relacao"] == ">" for l in linhas)


def test_uma_linha_por_ensaio_nao_por_par():
    linhas = list(linhas_medidas(AMOSTRA, LIGANTES, ALVOS))
    pares = [(l["ligante"], l["alvo_chembl_id"]) for l in linhas]
    assert len(pares) > len(set(pares))


def test_linha_medida_nunca_parece_previsao():
    linhas = list(linhas_medidas(AMOSTRA, LIGANTES, ALVOS))
    assert linhas
    for l in linhas:
        assert l["tipo_evidencia"] == "medido" and l["fonte"] == "ChEMBL"
        assert l["medida"] != "probabilidade"
    # pchembl so existe quando a fonte o trouxe, em ponto decimal
    assert any(l["pchembl"] == 6.67 for l in linhas)
    assert all("," not in str(l["valor"]) + str(l["pchembl"]) for l in linhas)


def test_alvo_so_casa_pelo_par_nome_organismo():
    ratos = [{"alvo_chembl_id": "CHEMBL9", "alvo": "Translocator protein",
              "organismo": "Homo sapiens"}]
    assert list(linhas_medidas(AMOSTRA, LIGANTES, ratos)) == []


def test_estereoisomero_fica_marcado_e_sem_id_do_ligante():
    linhas = [l for l in linhas_medidas(AMOSTRA, LIGANTES, ALVOS)
              if l["ligante"] == "ligante-estereo"]
    assert linhas and all("estereoisomero" in l["procedencia"] for l in linhas)
    assert all(l["ligante_chembl_id"] == "" for l in linhas)


def test_alvo_so_com_id_usa_rotulos_e_falha_de_um_item_nao_aborta():
    rotulos = [{"chembl_id": "CHEMBL3", "nome": "Kallikrein-7",
                "organismo": "Homo sapiens", "tipo": "SINGLE PROTEIN", "n_ativos": 5}]
    alvos = [{"alvo_chembl_id": "CHEMBL3", "alvo": "", "organismo": ""},
             {"alvo_chembl_id": "CHEMBL404", "alvo": "", "organismo": ""}]
    contagens = {}
    linhas = list(linhas_medidas(AMOSTRA, LIGANTES, alvos, rotulos=rotulos,
                                 contagens=contagens))
    assert linhas and {l["alvo_chembl_id"] for l in linhas} == {"CHEMBL3"}
    assert linhas[0]["tipo_alvo"] == "SINGLE PROTEIN"
    assert any("CHEMBL404" in p for p in contagens["problemas"])


def test_erro_de_resolucao_de_ligante_e_alvo_vira_problema_e_segue():
    def resolver_ligante(chave, parental):
        if chave.startswith("AABSZB"):  # so o ligante de estereo precisa de consulta
            raise ListaTruncada("truncada")
        return "CHEMBL999"

    def nome_do_alvo(chembl_id):
        raise RespostaInesperada("sem 'pref_name'")

    contagens = {}
    alvos = ALVOS + [{"alvo_chembl_id": "CHEMBLX", "alvo": "", "organismo": ""}]
    linhas = list(linhas_medidas(AMOSTRA, LIGANTES, alvos,
                                 resolver_ligante=resolver_ligante,
                                 resolver_alvo=nome_do_alvo, contagens=contagens))
    assert any(l["ligante"] == "pregabalin" for l in linhas)
    assert any(l["ligante"] == "ligante-estereo" for l in linhas)  # linha mantida
    assert len(contagens["problemas"]) >= 2


def test_correspondencia_do_ligante_e_coluna_propria():
    linhas = list(linhas_medidas(AMOSTRA, LIGANTES, ALVOS))
    por = {l["ligante"]: l["correspondencia_ligante"] for l in linhas}
    assert por["ligante-estereo"] == "estereoisomero"
    assert por["pregabalin"] == "exata"


def test_cli_grava_medido_sem_pchembl_misturado(tmp_path):
    from mods.coletar_evidencias import main
    from mods.evidencias.esquema import ler_evidencias
    rot = tmp_path / "rotulos.tsv"
    rot.write_text("target_idx\tchembl_id\tpref_name\torganism\ttarget_type\t"
                   "active_molecules\n0\tCHEMBL3\tKallikrein-7\tHomo sapiens\t"
                   "SINGLE PROTEIN\t5\n", encoding="utf-8")
    alv = tmp_path / "alvos.tsv"
    alv.write_text("alvo_chembl_id\nCHEMBL3\n", encoding="utf-8")
    lig = tmp_path / "lig.tsv"
    lig.write_text("#nome\tsmiles\nx\tCCO\n", encoding="utf-8")
    amostra = tmp_path / "amostra.csv"
    # InChIKey do etanol, trocada pela do ligante da amostra com Kallikrein-7
    from mods.evidencias.entrada import ler_ligantes
    chave = ler_ligantes(lig)[0][0]["inchikey"]
    from pathlib import Path
    cab, *corpo = Path(AMOSTRA).read_text(encoding="utf-8").splitlines()
    amostra.write_text("\n".join([cab] + [
        l.replace("BIXJFIJYBLJTMK-MEBBXXQBSA-N", chave, 1) for l in corpo
        if l.startswith("BIXJFIJYBLJTMK")]) + "\n", encoding="utf-8")
    saida = tmp_path / "e.tsv"
    rc = main(["--ligantes", str(lig), "--alvos", str(alv), "--sintomas",
               "tests/dados/sintomas.txt", "--saida", str(saida), "--sem-rede",
               "--rotulos", str(rot), "--evidencias-chembl", str(amostra)])
    assert rc == 0
    from mods.evidencias.manifesto import ler_manifesto
    par = ler_manifesto(tmp_path / "manifesto.json")["parametros"]
    assert par["rotulos_md5"] and par["evidencias_chembl_md5"]
    linhas = list(ler_evidencias(saida))
    assert linhas and all(l["tipo_evidencia"] == "medido" for l in linhas)
    assert not [l for l in linhas
                if l["pchembl"] != "" and l["medida"] == "probabilidade"]


def _csv_com(tmp_path, cabecalho, linhas=()):
    f = tmp_path / "x.csv"
    f.write_text(cabecalho + "\n" + "\n".join(linhas) + "\n", encoding="utf-8")
    return str(f)


def test_arquivo_errado_falha_nomeando_as_colunas(tmp_path):
    import pytest
    errado = _csv_com(tmp_path, "id,nome,smiles", ["1,a,CCO"])
    with pytest.raises(ValueError, match="alvo.*organismo_alvo"):
        list(linhas_medidas(errado, LIGANTES, ALVOS))


def test_cli_recusa_arquivo_errado_sem_deixar_saida(tmp_path, capsys):
    from mods.coletar_evidencias import main
    errado = _csv_com(tmp_path, "id,nome", ["1,a"])
    saida = tmp_path / "e.tsv"
    rc = main(["--ligantes", "tests/dados/ligantes_minimo.tsv",
               "--alvos", "tests/dados/alvos_minimo.tsv", "--sintomas",
               "tests/dados/sintomas.txt", "--saida", str(saida), "--sem-rede",
               "--evidencias-chembl", errado])
    assert rc == 2 and not saida.exists()
    assert "evidencia medida" in capsys.readouterr().err


def test_cli_avisa_quando_leu_linhas_e_nenhuma_casou(tmp_path, capsys):
    from mods.coletar_evidencias import main
    saida = tmp_path / "e.tsv"
    rc = main(["--ligantes", "tests/dados/ligantes_minimo.tsv",
               "--alvos", "tests/dados/alvos_minimo.tsv", "--sintomas",
               "tests/dados/sintomas.txt", "--saida", str(saida), "--sem-rede",
               "--evidencias-chembl", AMOSTRA])
    err = capsys.readouterr().err
    from mods.coletar_evidencias import SAIDA_PARCIAL
    assert rc == SAIDA_PARCIAL and "NENHUMA casou" in err


def test_correspondencia_desconhecida_ou_nfd_nao_vira_estereoisomero(tmp_path):
    import csv
    import unicodedata
    with open(AMOSTRA, encoding="utf-8") as f:
        leitor = csv.DictReader(f)
        base = next(l for l in leitor if l["InChIKey"].startswith("BIXJFIJYBL"))
        cab = leitor.fieldnames
    destino = tmp_path / "c.csv"
    with open(destino, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, cab)
        w.writeheader()
        for valor in ("", "estranha",
                      unicodedata.normalize("NFD", "estereoisômero")):
            w.writerow({**base, "correspondencia": valor})
    contagens = {}
    linhas = list(linhas_medidas(str(destino), LIGANTES, ALVOS, contagens=contagens))
    assert [l["correspondencia_ligante"] for l in linhas] == [
        "desconhecida", "desconhecida", "estereoisomero"]
    assert all("estereoisomero da" not in l["procedencia"] for l in linhas[:2])
    assert len(contagens["problemas"]) == 2


def test_inteiros_saem_como_inteiros():
    linhas = list(linhas_medidas(AMOSTRA, LIGANTES, ALVOS))
    assert all(not str(l["valor"]).endswith(".0") for l in linhas)
    assert all(not l["ano"].endswith(".0") and not l["pmid"].endswith(".0")
               for l in linhas)
    assert any(l["valor"] == 213 for l in linhas)


def test_alvo_pedido_duas_vezes_nao_dobra_a_evidencia():
    """Mesmo alvo por ID e por nome: um ensaio tem de dar UMA linha. Numa tabela
    de uma linha por evidencia, a linha repetida pareceria um segundo ensaio."""
    rotulos = [{"chembl_id": "CHEMBL3", "nome": "Kallikrein-7",
                "organismo": "Homo sapiens", "tipo": "SINGLE PROTEIN", "n_ativos": 5}]
    uma_vez = list(linhas_medidas(AMOSTRA, LIGANTES, [
        {"alvo_chembl_id": "CHEMBL3", "alvo": "", "organismo": ""}], rotulos=rotulos))
    contagens = {}
    duas_vezes = list(linhas_medidas(AMOSTRA, LIGANTES, [
        {"alvo_chembl_id": "CHEMBL3", "alvo": "", "organismo": ""},
        {"alvo_chembl_id": "", "alvo": "Kallikrein-7", "organismo": "Homo sapiens"}],
        rotulos=rotulos, contagens=contagens))
    assert uma_vez and len(duas_vezes) == len(uma_vez)
    assert not contagens["problemas"]
    assert any("mesmo alvo" in a for a in contagens["avisos"])


def test_origem_do_alvo_sai_na_linha_medida():
    alvos = [{**ALVOS[2], "origem_alvo": "open_targets"}]
    linhas = list(linhas_medidas(AMOSTRA, LIGANTES, alvos))
    assert linhas and all(l["origem_alvo"] == "open_targets" for l in linhas)


def test_alvo_por_id_e_por_nome_sai_com_codigo_zero(tmp_path, capsys):
    """Deduplicar nao e falhar: a saida esta completa, entao o codigo e 0."""
    from mods.coletar_evidencias import main
    rot = tmp_path / "rotulos.tsv"
    rot.write_text("target_idx\tchembl_id\tpref_name\torganism\ttarget_type\t"
                   "active_molecules\n0\tCHEMBL222\tnoradrenaline transporter\t"
                   "Homo sapiens\tSINGLE PROTEIN\t5\n", encoding="utf-8")
    alv = tmp_path / "alvos.tsv"
    alv.write_text("alvo_chembl_id\talvo\torganismo\nCHEMBL222\t\t\n"
                   "\tnoradrenaline transporter\tHomo sapiens\n", encoding="utf-8")
    lig = tmp_path / "lig.tsv"
    lig.write_text("#nome\tsmiles\nx\tCCO\n", encoding="utf-8")
    amostra = tmp_path / "amostra.csv"
    amostra.write_text(open(AMOSTRA, encoding="utf-8").readline(), encoding="utf-8")
    rc = main(["--ligantes", str(lig), "--alvos", str(alv), "--sintomas",
               "tests/dados/sintomas.txt", "--saida", str(tmp_path / "e.tsv"),
               "--sem-rede", "--rotulos", str(rot),
               "--evidencias-chembl", str(amostra)])
    err = capsys.readouterr().err
    assert "mesmo alvo" in err and "incompleta" not in err
    assert rc == 0


# ===========================================================================
# MIC em ug/mL: a metade MEDIDA de um painel antibacteriano
# ===========================================================================
# Medido no painel de 20 antibioticos contra Streptococcus agalactiae: o ChEMBL
# publica MIC de GBS em ug/mL e NAO deriva pchembl de ug/mL -- 9 de 1.987
# ensaios (0,45%) trazem pchembl, e dos 471 que casaram com os 20 ligantes,
# NENHUM. O canal medido tinha 471 ensaios e nenhum valor comparavel, a faixa
# caia toda para o canal previsto, e quatro compostos COM ensaio publicado
# saiam rotulados `sem evidencia em alvo afirmativo` -- a vancomicina, que e a
# segunda linha padrao em GBS, entre eles.
#
# O ChEMBL deriva pchembl do MESMO MIC quando a unidade e nM: a conversao
# abaixo nao inventa grandeza nova, faz a conversao de unidade que a fonte
# deixou de fazer. Por isso ela e anunciada em `pchembl_origem`, e nunca se
# mistura com o valor que veio da fonte.
CAB_MASSICO = ("InChIKey,composto,atividade,correspondencia,molecula_ensaiada,"
               "alvo,organismo_alvo,descricao_ensaio,tipo_ensaio,medida,"
               "relacao,valor,unidade,pchembl,comentario,PMID,DOI,ano,revista,"
               "documento_chembl")
PENICILINA = "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O"
CHAVE_PEN = "JGSARLDLIJGVTE-MBNYWOFBSA-N"
ALVO_GBS = [{"alvo_chembl_id": "CHEMBL614622", "alvo": "Streptococcus agalactiae",
             "organismo": "Streptococcus agalactiae"}]


def _lig_pen(smiles=PENICILINA):
    return [{"nome": "Penicilina G", "inchikey": CHAVE_PEN,
             "inchikey_parental": CHAVE_PEN, "smiles": smiles}]


def _csv_massico(tmp_path, **campos):
    linha = {"InChIKey": CHAVE_PEN, "composto": "PENICILLIN G",
             "atividade": "Streptococcus agalactiae (MIC)",
             "correspondencia": "exata", "molecula_ensaiada": "CHEMBL29",
             "alvo": "Streptococcus agalactiae",
             "organismo_alvo": "Streptococcus agalactiae",
             "descricao_ensaio": "In vitro MIC against S. agalactiae",
             "tipo_ensaio": "F", "medida": "MIC", "relacao": "=",
             "valor": "0.25", "unidade": "ug.mL-1", "pchembl": "",
             "comentario": "", "PMID": "", "DOI": "", "ano": "2003",
             "revista": "J Antimicrob Chemother", "documento_chembl": "CHEMBL1"}
    linha.update(campos)
    caminho = tmp_path / "massico.csv"
    caminho.write_text(
        CAB_MASSICO + "\n"
        + ",".join('"%s"' % linha[c] for c in CAB_MASSICO.split(",")) + "\n",
        encoding="utf-8")
    return str(caminho)


def _uma(tmp_path, ligantes=None, **campos):
    linhas = list(linhas_medidas(_csv_massico(tmp_path, **campos),
                                 ligantes if ligantes is not None else _lig_pen(),
                                 ALVO_GBS))
    assert len(linhas) == 1, linhas
    return linhas[0]


def test_mic_em_ug_por_ml_vira_pchembl_pela_massa_molar(tmp_path):
    """0,25 ug/mL de penicilina G (334,4 g/mol) = 7,476e-7 M -> pchembl 6,13.
    Conferido a mao: 0,25e-3 g/L / 334,4 = 7,476e-7; -log10 = 6,126."""
    linha = _uma(tmp_path)
    assert abs(float(linha["pchembl"]) - 6.126) < 0.005
    assert linha["pchembl_origem"] == "derivado_de_concentracao_massica"
    # O valor e a unidade da FONTE ficam intactos: a conversao acrescenta uma
    # coluna comparavel, nao reescreve o que o ensaio relatou.
    assert linha["valor"] == 0.25 and linha["unidade"] == "ug.mL-1"
    assert linha["atividade_relatada"] == "MIC = 0.25 ug.mL-1"


def test_pchembl_da_fonte_nunca_e_recalculado(tmp_path):
    """Quando a fonte traz o numero, ele manda -- e a procedencia diz isso.
    Recalcular por cima apagaria a unica coluna que a fonte curou."""
    linha = _uma(tmp_path, pchembl="7.5")
    assert float(linha["pchembl"]) == 7.5
    assert linha["pchembl_origem"] == "fonte"


def test_sem_smiles_do_ligante_nao_ha_massa_e_nao_ha_derivacao(tmp_path):
    """Sem SMILES nao ha massa molar, e sem massa molar a conversao e
    impossivel. Celula vazia, nunca um numero chutado."""
    linha = _uma(tmp_path, ligantes=[{"nome": "Penicilina G",
                                      "inchikey": CHAVE_PEN,
                                      "inchikey_parental": CHAVE_PEN}])
    assert linha["pchembl"] == "" and linha["pchembl_origem"] == ""


def test_unidade_que_nao_e_concentracao_em_massa_nao_converte(tmp_path):
    """`%` de inibicao e `mm` de halo nao sao concentracao: converte-los
    produziria um pchembl a partir de uma grandeza que nao tem molaridade."""
    for unidade in ("%", "mm", "hr", ""):
        linha = _uma(tmp_path, unidade=unidade, medida="Activity")
        assert linha["pchembl"] == "", unidade
        assert linha["pchembl_origem"] == "", unidade


def test_relacao_que_nao_e_igualdade_nao_converte(tmp_path):
    """`> 32 ug/mL` diz 'nao se mediu acima daqui', e o ChEMBL tambem so
    atribui pchembl a linha de igualdade: das 9 linhas de GBS com pchembl, as
    9 sao `=`. Derivar de um limite publicaria um teto como medida."""
    for relacao in (">", "<", ">=", "<=", ""):
        linha = _uma(tmp_path, relacao=relacao)
        assert linha["pchembl"] == "", relacao
        assert linha["pchembl_origem"] == "", relacao


def test_valor_nao_positivo_nao_converte(tmp_path):
    """log10(0) nao existe, e MIC negativa nao existe."""
    for valor in ("0", "-1"):
        assert _uma(tmp_path, valor=valor)["pchembl"] == "", valor


def test_a_tabela_de_unidades_e_declarada_e_a_conversao_confere(tmp_path):
    """As quatro grafias de ug/mL que o ChEMBL usa, mais mg/L -- que e o MESMO
    numero -- tem de dar o MESMO pchembl. E mg/mL e mil vezes mais concentrado,
    logo 3 unidades de pchembl abaixo."""
    iguais = ("ug.mL-1", "ug ml-1", "ug/ml", "ug/mL", "mg/L", "mg.L-1")
    valores = {u: float(_uma(tmp_path, unidade=u)["pchembl"]) for u in iguais}
    assert max(valores.values()) - min(valores.values()) < 1e-9, valores
    forte = float(_uma(tmp_path, unidade="mg/ml")["pchembl"])
    assert abs(forte - (valores["mg/L"] - 3)) < 1e-6


def test_o_acervo_de_producao_so_conhece_dois_valores_de_origem():
    """Na amostra real (toda em nM) nenhuma linha e derivada: a coluna sai
    `fonte` quando ha pchembl e vazia quando nao ha. MEDIDO no acervo de
    producao `input/evidencias_chembl.csv`: 175.286 linhas em nM, 358 em uM,
    44 em `%` e nenhuma em unidade de massa -- esta mudanca nao pode deslocar
    numero nenhum de producao, e este teste e o que prende isso."""
    linhas = list(linhas_medidas(AMOSTRA, LIGANTES, ALVOS))
    assert linhas
    for l in linhas:
        esperado = "fonte" if l["pchembl"] != "" else ""
        assert l["pchembl_origem"] == esperado, l
