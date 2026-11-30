# -*- coding: utf-8 -*-
"""A identidade do alvo e o UniProt, nao o rotulo.

Por que esta mudanca
--------------------
`_identidade` tinha dois caminhos. Com `alvo_chembl_id` a identidade ja era o
ID, e isso estava correto. Sem ID ela caia em
`("nome", nome.casefold(), organismo.casefold())` -- e ai o NOME virava
identificador. Duas consequencias medidas na propria arvore:

* `pref_name` nao e unico no ChEMBL, logo dois rotulos do mesmo gene viram
  dois alvos e a evidencia MEDIDA do gene sai partida entre eles;
* o enriquecimento (Open Targets, Reactome) e nativo de UniProt
  (`enriquecimento.py` indexa candidato por `c["uniprot"]`), logo ele chega
  com acesso e tem de converter para casar com o que o usuario declarou.

O UniProt resolve as duas: e o mesmo identificador que as duas fontes de
enriquecimento usam, e um alvo declarado por nome passa a cair na MESMA chave
de um declarado por ID quando os dois sao a mesma proteina.

O que esta mudanca NAO e
------------------------
Nao e troca de chave onde o ID ja servia. Nos nove alvos de dor declarados em
`input/alvos.txt`, todos sao de componente unico e nenhum UniProt e
compartilhado -- medido contra a API do ChEMBL. Para ESSES alvos a mudanca e
um no-op, e e por isso que o recuo para `alvo_chembl_id` continua existindo em
vez de ser substituido: ele e o que funciona hoje.

Complexo e grupo nao tem UniProt unico (`uniprot_do_alvo` devolve None para
mais de um componente), logo para eles o ID continua sendo a identidade -- nao
por omissao, mas porque nao existe um acesso que represente o complexo.

A rede nao vira pre-requisito
-----------------------------
`ler_alvos` e puro e offline, e a suite depende disso. O resolvedor entra por
injecao, com padrao `None` que preserva o comportamento atual exatamente.
"""

from mods.evidencias import chembl
from mods.evidencias.entrada import ler_alvos
from mods.evidencias.esquema import COLUNAS_EVIDENCIA
from mods.ranque import dominio, faixa


# ---------------------------------------------------------------- resolucao
def _resposta_de_alvo(accessions, *, nome="Receptor", organismo="Homo sapiens"):
    def obter_json(url):
        return {"pref_name": nome, "organism": organismo,
                "target_type": "SINGLE PROTEIN",
                "target_components": [{"accession": a} for a in accessions]}
    return obter_json


def test_dados_do_alvo_traz_o_uniprot_do_componente_unico():
    d = chembl.dados_do_alvo("CHEMBL233",
                             obter_json=_resposta_de_alvo(["P35372"]))
    assert d["uniprot"] == "P35372"
    assert d["nome"] == "Receptor"


def test_dados_do_alvo_nao_inventa_uniprot_para_complexo():
    """Mais de um componente nao tem um acesso que o represente."""
    d = chembl.dados_do_alvo("CHEMBL2095180",
                             obter_json=_resposta_de_alvo(["P54289", "Q9NY47"]))
    assert d["uniprot"] == ""


def test_dados_do_alvo_sem_componente_nao_quebra():
    d = chembl.dados_do_alvo("CHEMBL1", obter_json=_resposta_de_alvo([]))
    assert d["uniprot"] == ""


# ----------------------------------------------------------- identidade
def _escrever(tmp_path, texto):
    p = tmp_path / "alvos.tsv"
    p.write_text(texto, encoding="utf-8")
    return p


TABELA_DOIS_ROTULOS = (
    "alvo_chembl_id\talvo\torganismo\n"
    "CHEMBL233\t\t\n"
    "\tMu opioid receptor\tHomo sapiens\n")


def test_sem_resolvedor_o_comportamento_nao_muda(tmp_path):
    """O padrao e offline: sem resolvedor, nome e ID seguem sendo dois alvos.

    Este teste existe para que a mudanca nao possa introduzir rede como
    pre-requisito de leitura de entrada sem a suite ver."""
    alvos, problemas = ler_alvos(_escrever(tmp_path, TABELA_DOIS_ROTULOS))
    assert len(alvos) == 2
    assert not [p for p in problemas if p.gravidade == "erro"]


def test_com_resolvedor_nome_e_id_da_mesma_proteina_viram_um_alvo(tmp_path):
    """O caso que a mudanca conserta: o mesmo gene declarado de duas formas."""
    def resolver(alvo):
        if alvo["alvo_chembl_id"] == "CHEMBL233":
            return "P35372"
        if alvo["alvo"].casefold().startswith("mu opioid"):
            return "P35372"
        return None

    alvos, problemas = ler_alvos(_escrever(tmp_path, TABELA_DOIS_ROTULOS),
                                 resolver_uniprot=resolver)
    assert len(alvos) == 1, "o mesmo UniProt deveria dobrar os dois rotulos"
    assert alvos[0]["uniprot"] == "P35372"
    # O que sobrevive e a primeira ocorrencia, e o aviso diz que dobrou.
    assert alvos[0]["alvo_chembl_id"] == "CHEMBL233"
    assert any("repetido" in p.mensagem for p in problemas)


def test_proteinas_diferentes_com_o_mesmo_nome_nao_se_dobram(tmp_path):
    """O inverso: nome igual, proteina diferente. Sem UniProt isso se dobrava
    (a chave era o nome); com UniProt nao."""
    tabela = ("alvo_chembl_id\talvo\torganismo\n"
              "\tCanal de calcio\tHomo sapiens\n"
              "\tCanal de calcio\tHomo sapiens\n")
    acessos = iter(["P54289", "Q9NY47"])
    alvos, _ = ler_alvos(_escrever(tmp_path, tabela),
                         resolver_uniprot=lambda a: next(acessos))
    assert len(alvos) == 2


def test_alvo_sem_uniprot_resolvido_cai_no_id(tmp_path):
    """Complexo: o resolvedor devolve None e o ID segue sendo a identidade."""
    tabela = ("alvo_chembl_id\talvo\torganismo\n"
              "CHEMBL2095180\t\t\n"
              "CHEMBL2095186\t\t\n")
    alvos, _ = ler_alvos(_escrever(tmp_path, tabela),
                         resolver_uniprot=lambda a: None)
    assert len(alvos) == 2
    assert all(a["uniprot"] == "" for a in alvos)


def test_resolvedor_que_falha_nao_derruba_a_leitura(tmp_path):
    """Rede e opcional: se ela cair, a leitura continua pelo ID e o problema
    e relatado. Derrubar a etapa 1 por causa de uma consulta de anotacao
    trocaria uma degradacao por uma parada."""
    def resolver(alvo):
        raise OSError("rede caiu")

    alvos, problemas = ler_alvos(_escrever(tmp_path, TABELA_DOIS_ROTULOS),
                                 resolver_uniprot=resolver)
    assert len(alvos) == 2
    assert any("uniprot" in p.mensagem.lower() for p in problemas)
    assert not [p for p in problemas if p.gravidade == "erro"]


# --------------------------------------------------------------- esquema
def test_o_esquema_carrega_o_uniprot_do_alvo():
    assert "alvo_uniprot" in COLUNAS_EVIDENCIA
    # Ao lado do ID, nao no fim: as duas colunas sao a identidade do alvo e
    # quem le o arquivo a olho precisa ve-las juntas.
    assert (COLUNAS_EVIDENCIA.index("alvo_uniprot")
            == COLUNAS_EVIDENCIA.index("alvo_chembl_id") + 1)


# -------------------------------------------------- join da zona de dominio
def test_referencias_indexam_por_uniprot_quando_a_coluna_existe(tmp_path):
    p = tmp_path / "ref.tsv"
    p.write_text("#alvo_chembl_id\tuniprot\tsmiles\n"
                 "CHEMBL233\tP35372\tCCO\n"
                 "CHEMBL233\tP35372\tCCC\n", encoding="utf-8")
    assert dominio.carregar_referencias(p) == {"P35372": ["CCO", "CCC"]}


def test_referencias_sem_coluna_uniprot_seguem_indexando_por_id(tmp_path):
    """O arquivo publicado hoje nao tem a coluna; ele nao pode parar de ler."""
    p = tmp_path / "ref.tsv"
    p.write_text("#alvo_chembl_id\tsmiles\nCHEMBL233\tCCO\n", encoding="utf-8")
    assert dominio.carregar_referencias(p) == {"CHEMBL233": ["CCO"]}


def test_referencia_com_uniprot_vazio_cai_no_id(tmp_path):
    """Linha a linha: complexo sem acesso convive com proteina com acesso no
    mesmo arquivo."""
    p = tmp_path / "ref.tsv"
    p.write_text("#alvo_chembl_id\tuniprot\tsmiles\n"
                 "CHEMBL233\tP35372\tCCO\n"
                 "CHEMBL2095180\t\tCCC\n", encoding="utf-8")
    assert dominio.carregar_referencias(p) == {"P35372": ["CCO"],
                                              "CHEMBL2095180": ["CCC"]}


# ------------------------------------------------------ faixa usa a chave
def _linha_prevista(**extra):
    base = {"tipo_evidencia": "predito", "origem_alvo": "usuario",
            "alvo_chembl_id": "CHEMBL233", "alvo": "Receptor opioide mu",
            "valor": "0.9"}
    base.update(extra)
    return base


def test_a_faixa_procura_a_zona_pelo_uniprot_quando_a_linha_tem_um():
    r = faixa.classificar([_linha_prevista(alvo_uniprot="P35372")],
                          p_negativo=None,
                          zona_por_alvo={"P35372": dominio.ANALOGO})
    assert r["zona_dominio"] == dominio.ANALOGO


def test_a_faixa_recua_para_o_id_quando_a_linha_nao_tem_uniprot():
    r = faixa.classificar([_linha_prevista()], p_negativo=None,
                          zona_por_alvo={"CHEMBL233": dominio.BANDA})
    assert r["zona_dominio"] == dominio.BANDA


def test_uniprot_na_linha_nao_casa_com_zona_indexada_por_id():
    """Chave errada nao pode virar zona errada: sem casar, fica indeterminado,
    e `dominio.ordem` trata indeterminado como neutro -- ausencia de medida
    nao vira punicao nem premio."""
    r = faixa.classificar([_linha_prevista(alvo_uniprot="P35372")],
                          p_negativo=None,
                          zona_por_alvo={"CHEMBL233": dominio.ANALOGO})
    assert r["zona_dominio"] == dominio.INDETERMINADO


# ------------------------------------------------- emissao nas duas vias
# A coluna `alvo_uniprot` so serve se as DUAS vias de evidencia a preencherem.
# Se so uma preencher, o join da zona de dominio casa metade das linhas e a
# outra metade sai `indeterminado` -- um erro que nao levanta excecao nenhuma.

def test_a_evidencia_medida_emite_o_uniprot_do_alvo():
    from mods.evidencias.medido import _indexar_alvos
    indice = _indexar_alvos(
        [{"alvo_chembl_id": "CHEMBL233", "alvo": "Mu", "organismo": "Homo sapiens",
          "uniprot": "P35372", "origem_alvo": "usuario"}],
        [], None, [])
    assert [r["alvo_uniprot"] for r in indice.values()] == ["P35372"]


def test_a_medida_pega_o_uniprot_do_resolvedor_quando_a_entrada_nao_traz():
    """`ler_alvos` sem resolvedor nao anota; o resolvedor da etapa 1 anota. A
    coluna nao pode depender de qual dos dois caminhos trouxe o alvo."""
    from mods.evidencias.medido import _indexar_alvos
    indice = _indexar_alvos(
        [{"alvo_chembl_id": "CHEMBL233", "alvo": "", "organismo": "",
          "origem_alvo": "usuario"}],
        [],
        lambda i: {"nome": "Mu", "organismo": "Homo sapiens",
                   "tipo": "SINGLE PROTEIN", "uniprot": "P35372"},
        [])
    assert [r["alvo_uniprot"] for r in indice.values()] == ["P35372"]


def test_a_evidencia_prevista_emite_o_uniprot_do_alvo_pedido():
    """Na via prevista as colunas do alvo vem do ROTULO do modelo, nao do
    registro do usuario -- mas o UniProt foi resolvido para o registro do
    usuario, logo ele tem de viajar junto pelo par (indice, alvo)."""
    from mods.evidencias.predito import casar_alvos
    rotulos = [{"chembl_id": "CHEMBL233", "nome": "Mu",
                "organismo": "Homo sapiens", "tipo": "SINGLE PROTEIN"}]
    pares = casar_alvos([{"alvo_chembl_id": "CHEMBL233", "alvo": "",
                          "organismo": "", "uniprot": "P35372",
                          "origem_alvo": "usuario"}], rotulos, [], [])
    assert [a.get("uniprot") for _, a in pares] == ["P35372"]


# ------------------------------------------- a guarda do join em silencio
# O pior caso desta mudanca nao e excecao, e silencio: `evidencias.tsv` antigo
# (sem `alvo_uniprot`) com `referencias_alvo.tsv` novo (indexado por UniProt)
# nao casa NENHUMA linha. Toda zona sai `indeterminado`, `dominio.ordem` trata
# indeterminado como neutro, o ranking fica identico ao de antes da zona existir
# -- e nada reclama, porque "sem medida de dominio" e estado legitimo. Os dois
# arquivos sao versionados em lugares diferentes, logo o descasamento e
# provavel, nao hipotetico.

def test_a_guarda_morde_quando_as_chaves_nao_se_cruzam():
    from mods.ranquear import _chaves_incompativeis
    assert _chaves_incompativeis({"P35372"}, {"CHEMBL233"})


def test_a_guarda_fica_calada_quando_as_chaves_se_cruzam():
    from mods.ranquear import _chaves_incompativeis
    assert not _chaves_incompativeis({"P35372"}, {"P35372", "CHEMBL999"})


def test_a_guarda_fica_calada_sem_linha_prevista():
    """Execucao so com evidencia medida nao tem chave de alvo previsto, e isso
    nao e descasamento: nao ha nada a casar."""
    from mods.ranquear import _chaves_incompativeis
    assert not _chaves_incompativeis({"P35372"}, set())


def test_a_guarda_fica_calada_sem_referencia():
    """Sem `--referencias-de-alvo` a zona nem e calculada."""
    from mods.ranquear import _chaves_incompativeis
    assert not _chaves_incompativeis(set(), {"CHEMBL233"})


# --------------------------------------- refinar a identidade depois da leitura
# A etapa 1 le e valida a entrada ANTES de abrir o cache de rede, e isso e
# deliberado: entrada vazia, coluna faltando e organismo ausente tem de virar
# erro sem gastar uma requisicao. Mas o UniProt precisa de rede. Entao a
# identidade e refinada numa segunda passada, depois do cache existir -- e o
# refino tem de deduplicar DE NOVO, porque e justamente o dobramento que so o
# UniProt revela.

def test_reidentificar_dobra_o_que_so_o_uniprot_revela():
    from mods.evidencias.entrada import reidentificar_alvos
    alvos = [{"alvo_chembl_id": "CHEMBL233", "alvo": "", "organismo": "",
              "origem_alvo": "usuario"},
             {"alvo_chembl_id": "", "alvo": "Mu opioid receptor",
              "organismo": "Homo sapiens", "origem_alvo": "usuario"}]
    problemas = []
    saida = reidentificar_alvos(alvos, lambda a: "P35372", problemas)
    assert len(saida) == 1
    assert saida[0]["uniprot"] == "P35372"
    assert any("repetido" in p.mensagem for p in problemas)


def test_reidentificar_sem_resolvedor_devolve_o_que_recebeu():
    from mods.evidencias.entrada import reidentificar_alvos
    alvos = [{"alvo_chembl_id": "CHEMBL233", "alvo": "", "organismo": "",
              "origem_alvo": "usuario"}]
    problemas = []
    assert reidentificar_alvos(alvos, None, problemas) == alvos
    assert problemas == []


def test_o_aviso_de_chave_incompativel_nomeia_a_causa_que_se_reproduz():
    """O aviso existe porque o descasamento de chave nao levanta excecao: ele
    apaga a zona de dominio em silencio, e `indeterminado` e um estado
    legitimo, logo nada mais reclama.

    A causa que QUALQUER pessoa reproduz hoje e rodar a etapa 1 com
    `--sem-rede`: o UniProt exige rede, a coluna sai vazia, a chave cai para o
    ID do ChEMBL e `referencias_alvo.tsv` esta indexado por UniProt. Um aviso
    que nao nomeia essa causa manda o pesquisador procurar outra coisa.
    """
    import inspect

    from mods import ranquear
    fonte = inspect.getsource(ranquear.main)
    i = fonte.index("nao casou NENHUM alvo")
    aviso = fonte[i:i + 1200]
    assert "--sem-rede" in aviso
    assert "alvo_uniprot" in aviso
