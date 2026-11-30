# -*- coding: utf-8 -*-
import inspect

from mods.evidencias.predito import linhas_preditas

LIGANTES = [
    {"nome": "aspirina", "smiles": "CC(=O)Oc1ccccc1C(=O)O",
     "inchikey_parental": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"},
    {"nome": "cafeina", "smiles": "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
     "inchikey_parental": "RYYVLZVUVIJVGH-UHFFFAOYSA-N"},
]
ALVOS = [{"alvo_chembl_id": "CHEMBL100"}, {"alvo_chembl_id": "CHEMBL101"},
         {"alvo_chembl_id": "CHEMBL103"}]


def test_respeita_o_corte(modelo_falso, rotulos_falsos):
    linhas = list(linhas_preditas(LIGANTES, ALVOS, checkpoint=modelo_falso,
                                  rotulos=rotulos_falsos, corte=0.99))
    assert linhas == []
    todas = list(linhas_preditas(LIGANTES, ALVOS, checkpoint=modelo_falso,
                                 rotulos=rotulos_falsos, corte=0.0))
    # CHEMBL100, 101 e 103 existem no modelo falso
    assert len(todas) == len(LIGANTES) * len(ALVOS)
    assert all(l["tipo_evidencia"] == "predito" for l in todas)


def test_corte_filtra_de_verdade(modelo_falso, rotulos_falsos):
    todas = list(linhas_preditas(LIGANTES, ALVOS, checkpoint=modelo_falso,
                                 rotulos=rotulos_falsos, corte=0.0))
    assert len(todas) == len(LIGANTES) * len(ALVOS)
    # pesos aleatorios dao p perto de 0.5; 0.505 separa os pares sem depender
    # de valor exato
    corte = 0.505
    acima = list(linhas_preditas(LIGANTES, ALVOS, checkpoint=modelo_falso,
                                 rotulos=rotulos_falsos, corte=corte))
    assert 0 < len(acima) < len(todas)
    assert all(float(l["valor"]) >= corte for l in acima)
    assert all(float(l["valor"]) < corte for l in todas if l not in acima)


def test_alvo_fora_do_modelo_nao_gera_linha(modelo_falso, rotulos_falsos):
    alvos = ALVOS + [{"alvo_chembl_id": "CHEMBL_INEXISTENTE", "no_modelo": False}]
    linhas = list(linhas_preditas(LIGANTES, alvos, checkpoint=modelo_falso,
                                  rotulos=rotulos_falsos, corte=0.0))
    assert not any(l["alvo_chembl_id"] == "CHEMBL_INEXISTENTE" for l in linhas)


def test_nunca_preenche_pchembl(modelo_falso, rotulos_falsos):
    linhas = list(linhas_preditas(LIGANTES, ALVOS, checkpoint=modelo_falso,
                                  rotulos=rotulos_falsos, corte=0.0))
    assert all(l["pchembl"] == "" for l in linhas)
    assert all(l["n_moleculas_treino"] != "" for l in linhas)


def test_formato_das_linhas_e_geracao_preguicosa(modelo_falso, rotulos_falsos):
    gen = linhas_preditas(LIGANTES, ALVOS, checkpoint=modelo_falso,
                          rotulos=rotulos_falsos, corte=0.0)
    assert inspect.isgenerator(gen)
    l = next(gen)
    assert l["atividade_relatada"].startswith("p = 0.")
    assert l["atividade_relatada"].endswith(" (ECFP4)")
    assert l["procedencia"] == "predito (PP4CKD ECFP4 ecfp4_falso.pt)"
    assert l["n_moleculas_treino"] == 4000
    assert l["ligante"] == "aspirina"


def test_valor_e_numero_legivel_por_maquina(modelo_falso, rotulos_falsos,
                                            monkeypatch):
    import math
    import torch
    from mods.evidencias import predito

    # rede de 1 alvo que sempre devolve p = 0.9341
    rede = torch.nn.Sequential(torch.nn.Linear(4096, 1))
    with torch.no_grad():
        rede[0].weight.zero_()
        rede[0].bias.fill_(math.log(0.9341 / (1 - 0.9341)))
    monkeypatch.setattr(predito, "carregar_modelo",
                        lambda *a, **k: (rede, {"raio": 2, "bits": 4096}, "cpu", "x.pt"))
    # Uma saida na rede, UM rotulo: o par tem de descrever o mesmo espaco de
    # alvos (ver test_largura_do_checkpoint_diferente_dos_rotulos_e_recusada).
    linhas = list(linhas_preditas(LIGANTES, [{"alvo_chembl_id": "CHEMBL100"}],
                                  checkpoint="x.pt", rotulos=rotulos_falsos[:1],
                                  corte=0.0))
    assert len(linhas) == 2
    for l in linhas:
        assert l["medida"] == "probabilidade" and l["relacao"] == "="
        assert l["unidade"] == ""
        assert abs(float(l["valor"]) - 0.9341) < 1e-5
        assert float(l["valor"]) != 0.93
        assert l["atividade_relatada"] == "p = 0.93 (ECFP4)"


def test_valor_sobrevive_a_gravacao(modelo_falso, rotulos_falsos, tmp_path):
    from mods.evidencias.esquema import EscritorEvidencias, ler_evidencias
    destino = tmp_path / "e.tsv"
    with EscritorEvidencias(destino) as w:
        for l in linhas_preditas(LIGANTES, ALVOS, checkpoint=modelo_falso,
                                 rotulos=rotulos_falsos, corte=0.0):
            w.escrever(l)
    lidas = list(ler_evidencias(destino))
    assert lidas and all("," not in l["valor"] and 0 < float(l["valor"]) < 1
                         for l in lidas)


def test_smiles_ilegivel_e_contado(modelo_falso, rotulos_falsos):
    ruins = LIGANTES + [{"nome": "lixo", "smiles": "isto nao e smiles"}]
    contagens = {}
    linhas = list(linhas_preditas(ruins, ALVOS, checkpoint=modelo_falso,
                                  rotulos=rotulos_falsos, corte=0.0,
                                  contagens=contagens))
    assert contagens["smiles_ilegiveis"] == 1
    assert len(linhas) == len(LIGANTES) * len(ALVOS)


def test_largura_do_checkpoint_diferente_dos_rotulos_e_recusada(
        modelo_falso, rotulos_falsos):
    """O README manda trocar o checkpoint (o tarball publicado esta truncado),
    entao par divergente e o caso esperado. Antes, os indices alem da largura
    eram descartados em silencio -- zero linhas, nenhuma mensagem -- e um par
    com a MESMA largura atribuia a coluna i ao alvo i do outro arquivo."""
    import pytest
    curtos = rotulos_falsos[:3]  # modelo com 6 saidas, rotulos com 3
    with pytest.raises(ValueError) as e:
        list(linhas_preditas(LIGANTES, ALVOS, checkpoint=modelo_falso,
                             rotulos=curtos, corte=0.0))
    assert "6 saidas" in str(e.value) and "3 alvos" in str(e.value)
    longos = rotulos_falsos + [
        {"chembl_id": "CHEMBL999", "nome": "extra", "organismo": "Homo sapiens",
         "tipo": "SINGLE PROTEIN", "n_ativos": 1}]
    with pytest.raises(ValueError, match="7 alvos"):
        list(linhas_preditas(LIGANTES, ALVOS, checkpoint=modelo_falso,
                             rotulos=longos, corte=0.0))


def test_organismo_casa_exato_e_nao_por_trecho(rotulos_falsos):
    from mods.evidencias.predito import casar_alvos
    nome = rotulos_falsos[0]["nome"]
    assert casar_alvos([{"alvo": nome, "organismo": "Homo sapiens"}],
                       rotulos_falsos) == [(0, {"alvo": nome,
                                                "organismo": "Homo sapiens"})]
    # "Homo" casava por trecho e trazia o alvo humano sem o usuario pedir;
    # "sapiens" idem. Ortologo em silencio e anti-objetivo do desenho.
    for parcial in ("Homo", "sapiens", "homo sapiens (human)"):
        assert casar_alvos([{"alvo": nome, "organismo": parcial}],
                           rotulos_falsos) == []


def test_nome_ambiguo_no_modelo_nao_escolhe_nenhum(rotulos_falsos):
    from mods.evidencias.predito import casar_alvos
    gemeos = rotulos_falsos + [
        {**rotulos_falsos[0], "chembl_id": "CHEMBL999"}]  # mesmo nome e organismo
    problemas = []
    pares = casar_alvos([{"alvo": gemeos[0]["nome"], "organismo": "Homo sapiens"}],
                        gemeos, problemas)
    assert pares == []
    assert len(problemas) == 1 and "ambiguo" in problemas[0]
    assert "CHEMBL100" in problemas[0] and "CHEMBL999" in problemas[0]


def test_origem_do_alvo_sai_na_linha_prevista(modelo_falso, rotulos_falsos):
    alvos = [{"alvo_chembl_id": "CHEMBL100", "origem_alvo": "usuario"},
             {"alvo_chembl_id": "CHEMBL101", "origem_alvo": "open_targets"}]
    linhas = list(linhas_preditas(LIGANTES, alvos, checkpoint=modelo_falso,
                                  rotulos=rotulos_falsos, corte=0.0))
    por_alvo = {l["alvo_chembl_id"]: l["origem_alvo"] for l in linhas}
    assert por_alvo == {"CHEMBL100": "usuario", "CHEMBL101": "open_targets"}


def test_nenhum_alvo_no_modelo_e_relatado(modelo_falso, rotulos_falsos):
    contagens = {}
    linhas = list(linhas_preditas(LIGANTES, [{"alvo_chembl_id": "CHEMBL404"}],
                                  checkpoint=modelo_falso, rotulos=rotulos_falsos,
                                  corte=0.0, contagens=contagens))
    assert linhas == []
    assert any("NENHUMA linha prevista" in p for p in contagens["problemas"])


def test_alvo_pedido_por_id_e_por_nome_e_aviso_nao_problema(rotulos_falsos):
    """Mesmo tratamento da evidencia medida: deduplicar nao e falha."""
    from mods.evidencias.predito import casar_alvos
    r = rotulos_falsos[0]
    problemas, avisos = [], []
    pares = casar_alvos([{"alvo_chembl_id": r["chembl_id"]},
                         {"alvo": r["nome"], "organismo": r["organismo"]}],
                        rotulos_falsos, problemas, avisos)
    assert len(pares) == 1 and not problemas and avisos


def test_a_previsao_roda_na_cpu_e_nao_na_gpu_quando_ha_uma(modelo_falso,
                                                           rotulos_falsos,
                                                           monkeypatch):
    """A etapa 1 nao tem flag de dispositivo, e `carregar_modelo` sem
    dispositivo escolhe `cuda` quando ha GPU. Medido na etapa 2: 36 de 312
    colunas diferem entre duas execucoes de GPU, e 0 de 312 entre duas de CPU.
    A etapa que grava a evidencia prevista nao pode ser a nao reprodutivel."""
    import mods.evidencias.predito as mod
    vistos = {}
    original = mod.carregar_modelo

    def espiao(diretorio, fp="ECFP4", dispositivo=None, checkpoint=None):
        vistos["dispositivo"] = dispositivo
        return original(diretorio, fp, dispositivo=dispositivo,
                        checkpoint=checkpoint)

    monkeypatch.setattr(mod, "carregar_modelo", espiao)
    list(mod.linhas_preditas(
        [{"inchikey_parental": "AAA", "smiles": "CN1C=NC2=C1C(=O)N(C)C(=O)N2C",
          "nome": "Cafeina"}],
        [{"alvo_chembl_id": "CHEMBL100", "origem_alvo": "usuario"}],
        checkpoint=modelo_falso, rotulos=rotulos_falsos, corte=0.0))
    assert vistos["dispositivo"] == "cpu"


# ===========================================================================
# O corte de publicacao: zero por padrao
# ===========================================================================
def test_o_corte_de_publicacao_padrao_e_zero():
    """A etapa 1 publica a previsao de TODO par ligante x alvo.

    O corte era 0,1 e o proposito dele e tamanho de arquivo -- mas ele estava
    decidindo coisa que nao e dele: a faixa da etapa 3 usava a EXISTENCIA da
    linha como critério, entao o corte de publicacao escolhia a faixa de todo
    composto. E a coluna `p_afirmativo` saia vazia para quem ficava abaixo
    dele, o que nao distingue 0,09 de 0,0001 -- medido no painel de GBS, onde a
    vancomicina saiu sem previsao nenhuma publicada.

    Quem decide a faixa agora e `faixa.CORTE_FAIXA`, declarado na etapa que a
    usa. Aqui o padrao passa a ser publicar tudo.
    """
    import inspect
    from mods.evidencias import predito
    assert inspect.signature(
        predito.linhas_preditas).parameters["corte"].default == 0.0


def test_sem_passar_corte_sai_a_matriz_densa(modelo_falso, rotulos_falsos):
    """A consequencia do padrao: uma linha por par, sem omissao. Chamar sem
    `corte` tem de dar o mesmo que chamar com 0,0."""
    padrao = list(linhas_preditas(LIGANTES, ALVOS, checkpoint=modelo_falso,
                                  rotulos=rotulos_falsos))
    assert len(padrao) == len(LIGANTES) * len(ALVOS)
    explicito = list(linhas_preditas(LIGANTES, ALVOS, checkpoint=modelo_falso,
                                     rotulos=rotulos_falsos, corte=0.0))
    assert [l["valor"] for l in padrao] == [l["valor"] for l in explicito]


def test_probabilidade_minuscula_nao_e_publicada_como_zero(modelo_falso,
                                                           rotulos_falsos):
    """`round(p, 6)` sao SEIS CASAS FIXAS: tudo abaixo de 5e-7 achatava para
    `0.0`. Com o corte em 0,1 isso era inalcancavel; publicando todo par, nao
    e -- e MEDIDO no painel de GBS, a vancomicina e a daptomicina sairam com
    `valor = 0` nos dois alvos.

    Zero e uma AFIRMACAO ('nenhuma atividade'), e o modelo nao a fez: ele disse
    um numero pequeno. A etapa 3 ja resolvia isto na saida dela, com seis
    digitos SIGNIFICATIVOS (`ranquear._texto`); a etapa 1 tinha o mesmo
    problema e nenhuma guarda, e duas formatacoes diferentes para a mesma
    grandeza divergem na primeira vez que uma delas mudar."""
    from mods.evidencias.esquema import numero_para_celula

    class _Minusculo:
        cfg = {"fp": "ECFP4", "bits": 16, "raio": 2}

    # A guarda de formato, direto: e ela que a etapa 1 passa a usar.
    assert numero_para_celula(1e-9) == "1e-09"
    assert numero_para_celula(0.0) == "0"
    assert numero_para_celula(4.54068e-05) == "4.54068e-05"
    assert numero_para_celula(0.5) == "0.5"

    linhas = list(linhas_preditas(LIGANTES, ALVOS, checkpoint=modelo_falso,
                                  rotulos=rotulos_falsos))
    assert all(l["valor"] != "0" for l in linhas), \
        "pesos aleatorios dao p ~0,5; nenhuma linha deveria sair zerada"


def test_a_etapa_1_e_a_etapa_3_formatam_numero_do_mesmo_modo():
    """Uma fonte so. A etapa 3 importava a sua propria copia, e a etapa 1 usava
    `round`: o mesmo `p` aparecia diferente nas duas tabelas."""
    from mods.evidencias.esquema import numero_para_celula
    from mods.ranquear import _texto
    for v in (0.0, 1e-9, 4.54068e-05, 0.000114, 0.5, 0.846348):
        assert _texto(v) == numero_para_celula(v), v
