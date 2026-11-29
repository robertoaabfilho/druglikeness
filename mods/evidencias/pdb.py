# -*- coding: utf-8 -*-
"""
pdb.py

UniProt -> estruturas do PDB, com cache em arquivo proprio.

O PDB e DERIVADO, nao identidade
--------------------------------
A identidade do alvo e o UniProt. O PDB pode ser vazio (proteina sem estrutura
resolvida) ou multiplo (o OPRM1 tem dezenas), e usa-lo como chave partiria o
mesmo alvo entre suas estruturas. Ele entra na saida porque responde outra
pergunta: ha estrutura para ancorar o composto neste alvo?

Por que o cache e um arquivo proprio
------------------------------------
O cache de `cache.py` invalida por PASTA DE VERSAO (Open Targets + ChEMBL +
Reactome). O UniProt nao esta nessa pasta: uma entrada dele seria servida para
sempre, sem nunca envelhecer, porque nada no nome da pasta mudaria quando o
UniProt publicasse uma release nova.

Aqui cada LINHA guarda a release que a respondeu (`x-uniprot-release`, p.ex.
`2026_04`) e a data da consulta. Com isso o dado velho se declara em vez de se
disfarcar -- e o viés do envelhecimento e conhecido: a lista de estruturas de
uma proteina quase so CRESCE, logo um cache velho subestima, nao mente.

Linha com `pdb` vazio e resposta, nao falta: significa "foi perguntado, nao
tem". Alvo AUSENTE do arquivo e que significa "nunca perguntado". Sem a
distincao, toda proteina sem estrutura seria reconsultada em cada execucao --
o mesmo motivo pelo qual o 404 do openFDA e cacheado como lista vazia.

Falha de rede num alvo NAO entra no cache: gravar lista vazia ali afirmaria
"nao tem estrutura" sobre um alvo que nao foi lido.
"""

from pathlib import Path
from typing import Callable
from urllib.parse import quote

from mods.evidencias.atomico import escrever_texto
from mods.evidencias.esquema import escapar
from mods.portao.esquema import ler_tsv

URL = "https://rest.uniprot.org/uniprotkb/{acesso}.json?fields=xref_pdb"
BASE_PDB = "PDB"
# Cinco cabem numa celula e dao ao leitor o que escolher; a contagem do resto
# sai no proprio texto, para que "5 estruturas" nao passe por total. A lista
# inteira fica no cache.
LIMITE_NA_CELULA = 5

COLUNAS_CACHE = ["uniprot", "pdb", "n_pdb", "release_uniprot", "consultado_em"]


def _obter_requests(url: str) -> tuple[dict, str]:
    """(corpo, release). Cliente generico: nenhum dado do usuario vai no
    cabecalho."""
    import requests
    resposta = requests.get(
        url, timeout=60,
        headers={"User-Agent": "druglikeness-benchmark/1.0 (research script)"})
    resposta.raise_for_status()
    return resposta.json(), resposta.headers.get("x-uniprot-release", "")


def pdb_de_uniprot(acesso: str, *,
                   obter: Callable[[str], tuple[dict, str]] = _obter_requests
                   ) -> tuple[list[str], str]:
    """(IDs do PDB ORDENADOS, release do UniProt).

    Ordenados e sem repeticao para que duas execucoes sobre o mesmo dado deem
    o mesmo arquivo: a repeticao byte a byte vale aqui como no resto."""
    corpo, release = obter(URL.format(acesso=quote(acesso)))
    ids = {(x.get("id") or "").strip()
           for x in (corpo.get("uniProtKBCrossReferences") or [])
           if (x.get("database") or "").strip().upper() == BASE_PDB}
    ids.discard("")
    return sorted(ids), release


def celula(ids, limite: int = LIMITE_NA_CELULA) -> str:
    """Os IDs numa celula de TSV. Vazia quando nao ha estrutura."""
    ids = list(ids)
    if not ids:
        return ""
    if len(ids) <= limite:
        return " ".join(ids)
    return " ".join(ids[:limite]) + f" (+{len(ids) - limite})"


def ler_cache(caminho) -> dict:
    """{uniprot: {"pdb": [ids], "release", "consultado_em"}}.

    Arquivo inexistente le como vazio: a primeira execucao nao e erro."""
    caminho = Path(caminho)
    if not caminho.exists():
        return {}
    cache = {}
    for linha in ler_tsv(caminho):
        acesso = (linha.get("uniprot") or "").strip()
        if not acesso:
            continue
        cache[acesso] = {
            "pdb": (linha.get("pdb") or "").split(),
            "release": (linha.get("release_uniprot") or "").strip(),
            "consultado_em": (linha.get("consultado_em") or "").strip()}
    return cache


def texto_do_cache(cache: dict) -> str:
    linhas = ["#" + "\t".join(COLUNAS_CACHE)]
    for acesso in sorted(cache):
        entrada = cache[acesso]
        ids = list(entrada.get("pdb") or [])
        linhas.append("\t".join(escapar(v) for v in (
            acesso, " ".join(ids), len(ids), entrada.get("release", ""),
            entrada.get("consultado_em", ""))))
    return "\n".join(linhas) + "\n"


def escrever_cache(caminho, cache: dict) -> None:
    """Escrita atomica: uma falha no meio nao pode destruir o cache que ja
    custou centenas de consultas."""
    escrever_texto(caminho, texto_do_cache(cache))


def completar(cache: dict, acessos, *,
              obter: Callable[[str], tuple[dict, str]] = _obter_requests,
              hoje: str | None = None) -> tuple[int, list[str]]:
    """Consulta so os acessos que FALTAM no cache; altera `cache` no lugar.

    Devolve (quantos entraram, problemas). Falha num alvo nao derruba os
    outros e nao entra no cache: ver o cabecalho do modulo."""
    if hoje is None:
        from datetime import date
        hoje = date.today().isoformat()
    novos = 0
    problemas: list[str] = []
    vistos = set()
    for acesso in acessos:
        acesso = (acesso or "").strip()
        if not acesso or acesso in vistos or acesso in cache:
            continue
        vistos.add(acesso)
        try:
            ids, release = pdb_de_uniprot(acesso, obter=obter)
        except Exception as erro:            # noqa: BLE001 -- registra e segue
            problemas.append(f"{acesso}: {erro}")
            continue
        cache[acesso] = {"pdb": ids, "release": release,
                         "consultado_em": hoje}
        novos += 1
    return novos, problemas
