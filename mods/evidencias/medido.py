# -*- coding: utf-8 -*-
"""
medido.py

Evidencia MEDIDA: ensaios do ChEMBL lidos de `evidencias_chembl.csv` (uma linha
por ensaio, nao por par ligante/alvo).

Regras
------
* O alvo casa pelo PAR (nome, organismo): o arquivo nao traz ID de alvo e o
  mesmo nome existe em varias especies. Nunca so pelo nome.
* UM alvo por par (nome, organismo). Dois pedidos para o mesmo alvo (um por
  ID, outro por nome) sao dobrados e relatados: a tabela tem uma linha por
  evidencia, e a linha repetida pareceria um segundo ensaio.
* O ligante casa pela InChIKey completa (estereo incluso).
* Todo registro e mantido e rotulado; nada e descartado aqui. A etapa 2 decide.
  Rotulos: `relacao` (um `>` e limite, nao medida), `triagem_hts`, `unidade`,
  `tipo_ensaio` e, em `procedencia`, `estereoisomero` quando a molecula
  ensaiada nao e a do ligante.
* `correspondencia_ligante` traz a `correspondencia` da fonte: "exata" ou
  "estereoisomero". Um estereoisomero NAO e uma correspondencia de identidade:
  e outro composto, e a atividade medida nele nao e a do ligante. As linhas
  ficam (a etapa 2 decide) mas filtraveis por esta coluna, sem ler prosa.
  Linhas previstas deixam a coluna vazia.
* `valor` e `unidade` NAO sao comparaveis entre linhas (120 nM e 78% nao se
  ordenam). `pchembl` e a unica coluna comparavel.
* `pchembl` tem UMA excecao declarada a regra de nao ser calculada: a
  conversao de unidade de MASSA por volume (MIC em ug/mL) para molaridade,
  pela massa molar do SMILES. Ela existe porque o ChEMBL deriva pchembl do
  MESMO MIC quando a unidade e nM e nao o deriva quando e ug/mL -- sem a
  conversao, um painel antibacteriano inteiro fica sem valor comparavel e
  compostos com ensaio publicado saem como "sem evidencia". A derivacao e
  anunciada em `pchembl_origem` e exige as tres pontas (unidade na tabela
  declarada, relacao `=`, massa molar do ligante); faltando qualquer uma, a
  celula fica vazia. Fora disso, `pchembl` continua vindo so da fonte.
* `confianca_ensaio` fica vazia: o arquivo de origem nao a traz.
* Erro de resolucao de UM ligante ou alvo (`ListaTruncada`, `RespostaInesperada`,
  rede) vira problema em `contagens["problemas"]` e o resto segue.
* Leitura em fluxo: o arquivo tem ~60 MB e a saida pode ter milhoes de linhas.
"""

import csv
import math
import unicodedata
from pathlib import Path
from typing import Callable, Iterator

from mods.evidencias.chembl import ListaTruncada, RespostaInesperada
from mods.quimica import massa_molar, molecula
from mods.evidencias import esquema
from mods.evidencias.esquema import formatar_atividade

# Falhas de uma consulta isolada: registradas e puladas, nunca abortam a carga.
ERROS_DE_ITEM = (ListaTruncada, RespostaInesperada, LookupError, OSError)

csv.field_size_limit(1 << 24)


def e_triagem(descricao: str) -> bool:
    """Varredura HTS de painel, em vez de ensaio dirigido a um alvo."""
    return "PUBCHEM_BIOASSAY" in descricao or "qHTS" in descricao


# Concentracao em MASSA por volume, em gramas por litro. Tabela DECLARADA, e
# nao um parser de unidade: uma grafia que nao esta aqui nao converte, e e isso
# que impede `%` de inibicao e `mm` de halo de virarem molaridade.
#
# O ChEMBL grafa ug/mL de quatro maneiras no mesmo acervo (`ug.mL-1` e a
# canonica, `ug ml-1` aparece em 15 das 1.987 linhas de GBS). mg/L e o MESMO
# numero que ug/mL, e esta aqui porque a literatura de antibiotico usa as duas
# grafias para a mesma medida.
GRAMAS_POR_LITRO = {
    "ug.ml-1": 1e-3, "ug ml-1": 1e-3, "ug/ml": 1e-3, "ug ml^-1": 1e-3,
    "mcg/ml": 1e-3, "mg/l": 1e-3, "mg.l-1": 1e-3, "mg l-1": 1e-3,
    "ng/ml": 1e-6, "ng.ml-1": 1e-6, "ug/l": 1e-6, "ug.l-1": 1e-6,
    "mg/ml": 1.0, "mg.ml-1": 1.0, "g/l": 1.0, "g.l-1": 1.0,
}

# So a IGUALDADE converte. `> 32 ug/mL` afirma "nao se mediu acima daqui", que
# e um teto e nao uma medida, e o proprio ChEMBL segue essa regra: das 9 linhas
# de GBS que trazem pchembl, as 9 sao `=`.
RELACAO_QUE_CONVERTE = "="

ORIGEM_DA_FONTE = "fonte"
ORIGEM_DERIVADA = "derivado_de_concentracao_massica"


def pchembl_de_concentracao_massica(valor, unidade: str,
                                    massa_molar) -> float | None:
    """pchembl = -log10(mol/L) a partir de concentracao em massa, ou None.

    None -- e nunca um numero -- quando falta qualquer uma das tres pontas:
    unidade fora de `GRAMAS_POR_LITRO`, valor nao positivo (log10(0) nao
    existe, MIC negativa nao existe) ou massa molar ausente.

    Isto NAO e uma grandeza nova: e a conversao de unidade que a fonte deixou
    de fazer. O ChEMBL deriva pchembl do mesmo MIC quando a unidade e nM.
    Quem consome a coluna sabe que o numero foi derivado por
    `pchembl_origem`.
    """
    fator = GRAMAS_POR_LITRO.get((unidade or "").strip().casefold())
    if fator is None or valor is None or valor <= 0:
        return None
    if not massa_molar or massa_molar <= 0:
        return None
    return -math.log10(valor * fator / massa_molar)


COLUNAS_OBRIGATORIAS = ("InChIKey", "alvo", "organismo_alvo", "medida", "valor",
                        "pchembl", "correspondencia", "descricao_ensaio")


def validar_cabecalho(caminho_csv: str) -> None:
    """ValueError nomeando as colunas que faltam: com o arquivo errado toda
    linha cairia como 'sem alvo' e o resultado pareceria 'sem evidencia'."""
    with open(Path(caminho_csv).expanduser(), encoding="utf-8-sig", newline="") as f:
        cabecalho = next(csv.reader(f), [])
    faltam = [c for c in COLUNAS_OBRIGATORIAS if c not in cabecalho]
    if faltam:
        raise ValueError(f"{caminho_csv}: nao parece evidencias_chembl.csv; "
                         f"colunas ausentes: {', '.join(faltam)}")


def _inteiro_se_inteiro(n: float):
    return int(n) if n.is_integer() else n


def _texto_numerico(texto: str) -> str:
    """'2021.0' -> '2021'; texto que nao e numero fica como veio."""
    n = _numero(texto)
    return str(_inteiro_se_inteiro(n)) if n is not None else (texto or "").strip()


def _correspondencia(texto: str) -> str:
    """'exata', 'estereoisomero' ou 'desconhecida' (nunca chuta estereoisomero).
    Aceita a forma acentuada em NFC ou NFD."""
    base = unicodedata.normalize("NFKD", texto or "")
    base = "".join(ch for ch in base if not unicodedata.combining(ch))
    base = base.strip().casefold()
    return base if base in ("exata", "estereoisomero") else "desconhecida"


def _numero(texto: str):
    """float finito, ou None. Aceita so ponto decimal, como a fonte."""
    try:
        n = float((texto or "").strip())
    except ValueError:
        return None
    return n if math.isfinite(n) else None


def _chave_alvo(nome: str, organismo: str) -> tuple[str, str]:
    return (nome or "").strip().casefold(), (organismo or "").strip().casefold()


def _indexar_alvos(alvos, rotulos, resolver_alvo, problemas, avisos=None):
    """{(nome, organismo): alvo resolvido}; alvo sem nome e resolvido pelo ID.

    UM alvo por par (nome, organismo). Dois pedidos que resolvem para o mesmo
    alvo (um por ID, outro por nome) dobrariam cada ensaio dele, e a linha
    repetida seria indistinguivel de dois ensaios de verdade numa tabela de uma
    linha por evidencia. O ID chega normalizado da leitura (`ler_alvos`)."""
    por_id = {r["chembl_id"]: r for r in rotulos or [] if r.get("chembl_id")}
    indice: dict[tuple[str, str], dict] = {}
    for alvo in alvos:
        chembl_id = (alvo.get("alvo_chembl_id") or "").strip()
        nome, organismo, tipo = alvo.get("alvo", ""), alvo.get("organismo", ""), ""
        # O UniProt pode chegar por dois caminhos independentes: anotado na
        # leitura da entrada (`ler_alvos(resolver_uniprot=...)`) ou vindo do
        # resolvedor desta etapa (`dados_do_alvo`, que ja o devolve). A coluna
        # nao pode depender de qual deles trouxe o alvo, senao o join da zona
        # de dominio casa so parte das linhas.
        uniprot = (alvo.get("uniprot") or "").strip()
        if chembl_id:
            r = por_id.get(chembl_id)
            if r is not None:
                nome, organismo, tipo = r["nome"], r["organismo"], r.get("tipo", "")
                uniprot = uniprot or (r.get("uniprot") or "").strip()
            elif not (nome and organismo) and resolver_alvo is not None:
                try:
                    achado = resolver_alvo(chembl_id)
                except ERROS_DE_ITEM as e:
                    problemas.append(f"alvo {chembl_id}: {type(e).__name__}: {e}")
                    continue
                nome, organismo = achado["nome"], achado["organismo"]
                tipo = achado.get("tipo", "")
                uniprot = uniprot or (achado.get("uniprot") or "").strip()
        if not (nome and organismo):
            problemas.append(f"alvo {chembl_id or nome or '?'}: sem nome e organismo "
                             "para casar com o arquivo; nenhuma linha medida dele")
            continue
        chave = _chave_alvo(nome, organismo)
        if chave in indice:
            ja = indice[chave]
            # Deduplicacao deliberada, nao falha: vai para `avisos`, que nao
            # torna a execucao parcial.
            (problemas if avisos is None else avisos).append(
                f"alvo {chembl_id or nome}: e o mesmo alvo que "
                f"{ja['alvo_chembl_id'] or ja['alvo']} ({nome}, {organismo}); "
                "usado uma vez so, para nao repetir cada ensaio medido dele")
            continue
        indice[chave] = {
            "alvo_chembl_id": chembl_id, "alvo_uniprot": uniprot,
            "alvo": nome, "organismo": organismo,
            "tipo_alvo": tipo, "origem_alvo": alvo.get("origem_alvo", "")}
    return indice


def linhas_medidas(caminho_csv: str, ligantes: list[dict], alvos: list[dict], *,
                   rotulos: list[dict] | None = None,
                   resolver_alvo: Callable[[str], dict] | None = None,
                   resolver_ligante: Callable[[str, str], str | None] | None = None,
                   contagens: dict | None = None) -> Iterator[dict]:
    """Uma linha por ensaio medido de um ligante sobre um alvo pedidos.

    `rotulos`: rotulos do modelo, para dar nome/organismo a alvo dado so por ID.
    `resolver_alvo(chembl_id) -> {nome, organismo, tipo}` e
    `resolver_ligante(inchikey, parental) -> chembl_id | None`: opcionais (rede);
    suas falhas por item entram em `contagens["problemas"]`.
    `contagens` recebe: linhas_lidas, linhas_emitidas, sem_alvo_utilizavel,
    ligante_ou_alvo_nao_pedido, problemas (lista de textos), avisos (avisos
    que nao tornam a execucao parcial, como alvo pedido duas vezes)."""
    c = contagens if contagens is not None else {}
    for k in ("linhas_lidas", "linhas_emitidas", "sem_alvo_utilizavel",
              "ligante_ou_alvo_nao_pedido"):
        c.setdefault(k, 0)
    problemas = c.setdefault("problemas", [])
    avisos = c.setdefault("avisos", [])

    indice_alvos = _indexar_alvos(alvos, rotulos, resolver_alvo, problemas, avisos)
    por_chave: dict[str, dict] = {}
    for campo in ("inchikey", "inchikey_parental"):  # a chave exata tem prioridade
        for lig in ligantes:
            chave = (lig.get(campo) or "").strip().upper()
            if chave:
                por_chave.setdefault(chave, lig)
    ids_ligante: dict[str, str] = {}
    massas: dict[int, float | None] = {}

    def massa_do_ligante(lig: dict) -> float | None:
        """Massa molar do SMILES do ligante, calculada UMA vez por ligante.

        O SMILES e o da entrada do usuario, nao o da forma parental: MIC em
        ug/mL se refere a massa da substancia ensaiada. Ligante sem SMILES fica
        sem massa, e a derivacao nao acontece."""
        chave = id(lig)
        if chave not in massas:
            massas[chave] = massa_molar(molecula((lig.get("smiles") or "").strip()))
        return massas[chave]


    def id_do_ligante(lig: dict) -> str:
        if lig.get("chembl_id"):
            return lig["chembl_id"]
        ik, parental = lig.get("inchikey", ""), lig.get("inchikey_parental", "")
        if resolver_ligante is None:
            return ""
        if (ik, parental) not in ids_ligante:
            try:
                ids_ligante[(ik, parental)] = resolver_ligante(ik, parental) or ""
            except ERROS_DE_ITEM as e:
                problemas.append(f"ligante {lig.get('nome', ik)}: "
                                 f"{type(e).__name__}: {e}")
                ids_ligante[(ik, parental)] = ""
        return ids_ligante[(ik, parental)]

    validar_cabecalho(caminho_csv)
    if not indice_alvos or not por_chave:
        return
    desconhecidas: set[str] = set()
    with open(Path(caminho_csv).expanduser(), encoding="utf-8-sig", newline="") as f:
        for linha in csv.DictReader(f):
            c["linhas_lidas"] += 1
            nome = (linha.get("alvo") or "").strip()
            if not nome or nome == "Unchecked":
                c["sem_alvo_utilizavel"] += 1
                continue
            lig = por_chave.get((linha.get("InChIKey") or "").strip().upper())
            alvo = indice_alvos.get(_chave_alvo(nome, linha.get("organismo_alvo", "")))
            if lig is None or alvo is None:
                c["ligante_ou_alvo_nao_pedido"] += 1
                continue

            medida = (linha.get("medida") or "").strip()
            relacao = (linha.get("relacao") or "").strip()
            unidade = (linha.get("unidade") or "").strip()
            valor = _numero(linha.get("valor"))
            pchembl = _numero(linha.get("pchembl"))
            origem_pchembl = ORIGEM_DA_FONTE if pchembl is not None else ""
            if pchembl is None and relacao == RELACAO_QUE_CONVERTE:
                derivado = pchembl_de_concentracao_massica(
                    valor, unidade, massa_do_ligante(lig))
                if derivado is not None:
                    pchembl = round(derivado, 2)
                    origem_pchembl = ORIGEM_DERIVADA
            bruta = (linha.get("correspondencia") or "").strip()
            corresp = _correspondencia(bruta)
            exata = corresp == "exata"
            if corresp == "desconhecida" and bruta not in desconhecidas:
                desconhecidas.add(bruta)
                problemas.append(f"correspondencia nao reconhecida {bruta!r}: linhas "
                                 "marcadas 'desconhecida', sem ID de ligante")
            ensaiada = (linha.get("molecula_ensaiada") or "").strip()
            descricao = linha.get("descricao_ensaio") or ""
            procedencia = "medido (ChEMBL, evidencias_chembl.csv"
            if exata:
                procedencia += ")"
                id_lig = lig.get("chembl_id") or ensaiada or id_do_ligante(lig)
            elif corresp == "desconhecida":
                procedencia += "; correspondencia desconhecida)"
                id_lig = lig.get("chembl_id") or ""
            else:
                # Outra molecula (estereoisomero) foi ensaiada: o ID dela nao e o do ligante.
                procedencia += f"; estereoisomero da molecula ensaiada {ensaiada})"
                id_lig = id_do_ligante(lig)

            c["linhas_emitidas"] += 1
            yield {
                "ligante": lig.get("nome", ""),
                "ligante_inchikey_parental": lig.get("inchikey_parental", ""),
                "ligante_chembl_id": id_lig,
                "correspondencia_ligante": corresp,
                "alvo_chembl_id": alvo["alvo_chembl_id"],
                "alvo_uniprot": alvo["alvo_uniprot"],
                "alvo": alvo["alvo"],
                "organismo": alvo["organismo"],
                "tipo_alvo": alvo["tipo_alvo"],
                "origem_alvo": alvo["origem_alvo"],
                "tipo_evidencia": esquema.TIPO_MEDIDO,
                "fonte": "ChEMBL",
                "atividade_relatada": formatar_atividade(
                    medida, relacao, valor, unidade),
                "medida": medida,
                "relacao": relacao,
                "valor": "" if valor is None else _inteiro_se_inteiro(valor),
                "unidade": unidade,
                "pchembl": "" if pchembl is None else _inteiro_se_inteiro(pchembl),
                "pchembl_origem": origem_pchembl,
                "tipo_ensaio": (linha.get("tipo_ensaio") or "").strip(),
                "ensaio_descricao": descricao,
                "triagem_hts": "sim" if e_triagem(descricao) else "nao",
                "confianca_ensaio": "",
                "n_moleculas_treino": "",
                "documento": (linha.get("documento_chembl") or "").strip(),
                "pmid": _texto_numerico(linha.get("PMID")),
                "ano": _texto_numerico(linha.get("ano")),
                "procedencia": procedencia,
            }
