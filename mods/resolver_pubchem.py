#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
resolver_pubchem.py

Nome de farmaco -> estrutura, pelo PubChem. Escreve um `ligantes.tsv` que a
etapa 1 le sem alteracao.

    python -m mods.resolver_pubchem --nomes nomes.txt \\
        --saida input/ligantes.tsv --cache dados/pubchem_por_nome.tsv

Por que isto existe
-------------------
`ler_ligantes` exige `nome` E `smiles`, e linha sem SMILES e ERRO: o ligante e
descartado e a execucao sai parcial. Mas as listas que o pesquisador tem na mao
sao listas de NOME -- o Orange Book da FDA da nome de produto e numero de
aplicacao, nunca estrutura --, e nao havia passo de nome -> estrutura em lugar
nenhum do pipeline. O coletor de evidencia resolve por InChIKey, nao por nome.

Isto NAO e adivinhacao de modelo de linguagem: e PUG REST do PubChem,
deterministico, com cache e manifesto, como `coletar_pdb.py` e
`coletar_chembl.py`.

O que ele NAO decide
--------------------
* Nome AMBIGUO nao e resolvido em silencio: usa o primeiro CID, diz quantos
  havia e registra os outros em `pubchem_cids_alternativos`. Escolher sem dizer
  poria o sal no lugar da base sem rastro.
* Sal e ester ficam como o PubChem os devolve. Quem reduz a forma parental e
  `ler_ligantes`, pelo RDKit, e e ela que deduplica -- duas formas do mesmo
  principio colapsam la, com aviso nomeando a descartada.
* Nome que o PubChem nao conhece NAO gera linha. Inventar estrutura e pior que
  faltar uma: um SMILES errado produz fingerprint, previsao e faixa, e nada na
  tabela diria que o composto nao e o que o nome diz.

Codigos de saida
----------------
0 completa; 3 PARCIAL (algum nome nao resolvido; a saida existe e esta
incompleta, e o manifesto registra); 2 erro (nada gravado).
"""

import argparse
import sys
import time
import urllib.parse
from pathlib import Path

from mods.evidencias import atomico
from mods.evidencias.manifesto import texto_do_manifesto
from mods.evidencias.procedencia import md5_ou_none
from mods.portao.esquema import EscritorTSV, ler_tsv

SAIDA_OK = 0
SAIDA_ERRO = 2
SAIDA_PARCIAL = 3

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"

# As propriedades pedidas. Os dois vocabularios de SMILES vao juntos porque o
# PubChem renomeou as chaves: `IsomericSMILES` -> `SMILES` e `CanonicalSMILES`
# -> `ConnectivitySMILES`. Pedir e ler so um dos dois faria o resolvedor parar
# de funcionar SEM ERRO -- devolveria vazio, e todo ligante cairia na etapa 1
# como "smiles ausente".
PROPRIEDADES = "SMILES,ConnectivitySMILES,IsomericSMILES,CanonicalSMILES,InChIKey,Title"

# Ordem de preferencia do SMILES: com estereoquimica primeiro.
#
# A InChIKey completa e a chave EXATA com que `medido.py` casa a evidencia
# medida; a forma sem estereoquimica casaria o enantiomero errado, e a
# atividade medida num enantiomero nao e a do outro.
CHAVES_DE_SMILES = ("SMILES", "IsomericSMILES",
                    "ConnectivitySMILES", "CanonicalSMILES")

CABECALHO = ["nome", "smiles", "inchikey", "pubchem_cid",
             "pubchem_cids_alternativos", "nome_pubchem", "fonte_smiles"]

# O PubChem pede no maximo 5 requisicoes por segundo. Duas por nome (CID e
# propriedades), entao 0,4 s entre nomes fica dentro com folga.
ESPERA = 0.4

# A cada quantos nomes NOVOS o cache e gravado.
#
# A mesma licao de `pdb.completar` e de `coletar_chembl`: gravar so no fim faz
# uma interrupcao custar toda a rede ja gasta. Com 130 nomes sao dois minutos;
# com a base inteira, horas. O DESTINO continua intocado numa interrupcao --
# quem guarda o progresso e o cache, que existe exatamente para isso.
A_CADA = 25


def escolher_smiles(propriedades: dict) -> str:
    """O SMILES preferido entre as formas que o PubChem devolve, ou "".

    Com estereoquimica primeiro, pelos dois vocabularios de chave.
    """
    for chave in CHAVES_DE_SMILES:
        valor = (propriedades.get(chave) or "").strip()
        if valor:
            return valor
    return ""


def _obter_requests(nome: str) -> tuple[list[int], dict]:
    """(CIDs do nome, propriedades do primeiro). Pela rede.

    Dois pedidos: nome -> CIDs e CID -> propriedades. O primeiro CID e o
    usado; os demais sao devolvidos para a coluna de alternativos.
    """
    import requests

    cabecalhos = {"User-Agent": "druglikeness-pipeline/1.0 (research script)"}
    alvo = urllib.parse.quote(nome, safe="")
    r = requests.get(f"{BASE}/name/{alvo}/cids/JSON", headers=cabecalhos,
                     timeout=60)
    if r.status_code == 404:
        return [], {}          # nome desconhecido e resposta, nao falha
    r.raise_for_status()
    cids = ((r.json().get("IdentifierList") or {}).get("CID") or [])
    if not cids:
        return [], {}
    r = requests.get(f"{BASE}/cid/{cids[0]}/property/{PROPRIEDADES}/JSON",
                     headers=cabecalhos, timeout=60)
    r.raise_for_status()
    tabela = ((r.json().get("PropertyTable") or {}).get("Properties") or [{}])
    return cids, tabela[0]


def analisar(argv=None):
    ap = argparse.ArgumentParser(
        prog="resolver_pubchem",
        description="nome de farmaco -> SMILES e InChIKey, pelo PubChem")
    ap.add_argument("--nomes", metavar="ARQUIVO", required=True,
                    help="um nome por linha ('#' comenta), ou TSV com coluna "
                         "`nome`")
    ap.add_argument("--saida", metavar="TSV", required=True,
                    help="ligantes.tsv a escrever; o manifesto sai ao lado")
    ap.add_argument("--cache", metavar="TSV",
                    help="cache nome -> estrutura; lido e reescrito. Sem ele "
                         "cada execucao paga a rede de novo")
    return ap.parse_args(argv)


def _ler_nomes(caminho) -> list[str]:
    """Um nome por linha, ou a coluna `nome` de um TSV."""
    texto = Path(caminho).read_text(encoding="utf-8-sig")
    linhas = texto.splitlines()
    # Tabulacao na primeira linha = TSV, e a coluna `nome` e lida de la. A
    # mesma farejada de formato de `entrada._e_lista_de_alvos`.
    if linhas and "\t" in linhas[0]:
        return [(l.get("nome") or "").strip() for l in ler_tsv(caminho)
                if (l.get("nome") or "").strip()]
    nomes = []
    for linha in texto.splitlines():
        linha = linha.split("#", 1)[0].strip()
        if linha:
            nomes.append(linha)
    return nomes


def _ler_cache(caminho) -> dict[str, dict]:
    if not caminho or not Path(caminho).exists():
        return {}
    return {(l.get("nome") or "").strip(): l for l in ler_tsv(caminho)
            if (l.get("nome") or "").strip()}


def _gravar_cache(caminho, cache: dict) -> None:
    if not caminho:
        return
    with EscritorTSV(caminho, CABECALHO) as escritor:
        for nome in sorted(cache):
            escritor.escrever(cache[nome])


def _caminho_do_manifesto(saida) -> Path:
    return Path(saida).with_suffix(".manifesto.json")


def main(argv=None, *, resolver=None, a_cada: int = A_CADA) -> int:
    args = analisar(argv)
    resolver = resolver or _obter_requests
    try:
        nomes = _ler_nomes(args.nomes)
    except (OSError, UnicodeDecodeError) as e:
        print(f"[ERRO] {e}", file=sys.stderr)
        return SAIDA_ERRO
    if not nomes:
        print(f"[ERRO] {args.nomes}: nenhum nome", file=sys.stderr)
        return SAIDA_ERRO

    cache = _ler_cache(args.cache)
    nao_resolvidos: list[str] = []
    novos = 0
    tmp = atomico.temporario(args.saida)
    try:
        with EscritorTSV(tmp, CABECALHO) as escritor:
            for nome in nomes:
                # Linha presente no cache E resposta, inclusive quando o SMILES
                # esta vazio: o nome foi perguntado e o PubChem nao o conhece.
                # Linha ausente e falta. A mesma regra do cache de rede.
                if nome in cache:
                    linha = cache[nome]
                else:
                    try:
                        cids, props = resolver(nome)
                    except (OSError, ValueError, KeyError) as e:
                        print(f"[aviso] {nome}: {type(e).__name__}: {e}",
                              file=sys.stderr)
                        nao_resolvidos.append(nome)
                        continue
                    novos += 1
                    smiles = escolher_smiles(props)
                    linha = {
                        "nome": nome, "smiles": smiles,
                        "inchikey": (props.get("InChIKey") or "").strip(),
                        "pubchem_cid": str(cids[0]) if cids else "",
                        "pubchem_cids_alternativos": ";".join(
                            str(c) for c in cids[1:]),
                        "nome_pubchem": (props.get("Title") or "").strip(),
                        "fonte_smiles": "PubChem" if smiles else "",
                    }
                    cache[nome] = linha
                    novos += 1
                    if novos % a_cada == 0:
                        _gravar_cache(args.cache, cache)
                    if resolver is _obter_requests:
                        time.sleep(ESPERA)
                if not (linha.get("smiles") or "").strip():
                    print(f"[aviso] {nome}: o PubChem nao devolveu estrutura; "
                          "nenhuma linha escrita", file=sys.stderr)
                    nao_resolvidos.append(nome)
                    continue
                if (linha.get("pubchem_cids_alternativos") or "").strip():
                    alternativos = linha["pubchem_cids_alternativos"].split(";")
                    print(f"[aviso] {nome}: {len(alternativos) + 1} CIDs no "
                          f"PubChem; usado {linha['pubchem_cid']}, os outros "
                          "em pubchem_cids_alternativos", file=sys.stderr)
                escritor.escrever(linha)
        tmp_manifesto = atomico.temporario(_caminho_do_manifesto(args.saida))
        parcial = bool(nao_resolvidos)
        try:
            Path(tmp_manifesto).write_text(texto_do_manifesto(
                parametros={"nomes": args.nomes,
                            "nomes_md5": md5_ou_none(args.nomes),
                            "cache": args.cache,
                            "execucao_parcial": parcial},
                versoes={"pubchem": "PUG REST (sem numero de versao)"},
                contagens={"nomes": len(nomes),
                           "resolvidos": len(nomes) - len(nao_resolvidos),
                           "nao_resolvidos": len(nao_resolvidos),
                           "consultas_novas": novos,
                           "detalhe_nao_resolvidos": nao_resolvidos}),
                encoding="utf-8")
            atomico.conferir_publicavel(
                [args.saida, str(_caminho_do_manifesto(args.saida))])
            atomico.publicar(tmp, args.saida)
            atomico.publicar(tmp_manifesto, _caminho_do_manifesto(args.saida))
        finally:
            Path(tmp_manifesto).unlink(missing_ok=True)
    finally:
        Path(tmp).unlink(missing_ok=True)
        # No `finally`: interrupcao ou falha nao pode custar a rede ja gasta.
        # O destino segue intocado -- quem guarda o progresso e o cache.
        _gravar_cache(args.cache, cache)

    print(f"{len(nomes) - len(nao_resolvidos)} de {len(nomes)} nome(s) "
          f"resolvido(s) em {args.saida}; manifesto em "
          f"{_caminho_do_manifesto(args.saida)}")
    if nao_resolvidos:
        print(f"[AVISO] execucao PARCIAL: {len(nao_resolvidos)} nome(s) sem "
              "estrutura; o manifesto os nomeia", file=sys.stderr)
        return SAIDA_PARCIAL
    return SAIDA_OK


if __name__ == "__main__":
    sys.exit(main())
