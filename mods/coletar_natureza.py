#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
coletar_natureza.py

Preenche o cache InChIKey -> natural/nao natural que a fase 3 le para publicar
`ligante_natureza`.

Esta e a UNICA peca deste caminho que toca a rede, e existe separada por isso:
a fase 3 publica a coluna lendo o arquivo, e continua sem consultar servico
nenhum -- o que e o que permite `procedencia_do_ranking` ser fixa e a repeticao
da fase conferir a entrada por MD5.

    python -m mods.coletar_natureza --entrada saida/ligantes.tsv \\
        --cache dados/natureza_por_inchikey.tsv

Consulta so as chaves que faltam. Falha num composto nao derruba os outros e
nao entra no cache: gravar `nao_natural` sobre composto que nao foi lido
afirmaria o que ninguem disse.

O manifesto conta por TOKEN, e nao so quantos entraram: um acervo que sai
inteiro `fora_do_chembl` nao respondeu a pergunta, e quem le precisa ver isso
sem abrir o cache.

Codigos de saida
----------------
0 completa; 3 PARCIAL (algum composto falhou); 2 erro (nada gravado).
"""

import argparse
import collections
import json
import sys
from pathlib import Path

from mods.evidencias import natureza
from mods.portao.esquema import ler_tsv

SAIDA_OK = 0
SAIDA_ERRO = 2
SAIDA_PARCIAL = 3

# Os tres nomes que a chave do composto tem nas saidas do pipeline. Aceitar os
# tres e o que `_ligantes_de_entrada` da fase 3 ja faz.
COLUNAS_DE_INCHIKEY = ("inchikey_parental", "ligante_inchikey_parental",
                       "inchikey")


def analisar(argv=None):
    ap = argparse.ArgumentParser(
        prog="coletar_natureza",
        description="cache InChIKey -> natural/nao natural para a coluna "
                    "ligante_natureza da fase 3")
    ap.add_argument("--entrada", metavar="TSV", action="append", required=True,
                    help="TSV com coluna inchikey_parental, "
                         "ligante_inchikey_parental ou inchikey; pode repetir")
    ap.add_argument("--cache", metavar="TSV", required=True,
                    help="arquivo do cache; e lido e reescrito")
    return ap.parse_args(argv)


def _chaves(caminhos) -> list[str]:
    vistas = []
    for caminho in caminhos:
        for linha in ler_tsv(caminho):
            for coluna in COLUNAS_DE_INCHIKEY:
                chave = (linha.get(coluna) or "").strip()
                if chave:
                    vistas.append(chave)
                    break
    return vistas


def main(argv=None, *, obter=None) -> int:
    args = analisar(argv)
    for caminho in args.entrada:
        if not Path(caminho).is_file():
            print(f"[ERRO] --entrada: arquivo nao encontrado: {caminho}",
                  file=sys.stderr)
            return SAIDA_ERRO
    try:
        chaves = _chaves(args.entrada)
        cache = natureza.ler_cache(args.cache)
    except (OSError, ValueError) as e:
        print(f"[ERRO] {e}", file=sys.stderr)
        return SAIDA_ERRO

    no_cache = len(cache)
    kwargs = {"obter": obter} if obter is not None else {}
    # Gravacao periodica, e nao so no fim: a coleta e de centenas de consultas
    # contra servico que ja ficou horas em HTTP 500, e um SIGTERM na consulta
    # 243 de 244 jogava fora tudo o que a rede custou. A escrita e atomica,
    # logo morrer no meio de uma delas nao corrompe o arquivo -- e reexecutar
    # RETOMA, porque chave no arquivo nao e reconsultada.
    novos, problemas = natureza.completar(
        cache, chaves,
        ao_gravar=lambda c: natureza.escrever_cache(args.cache, c), **kwargs)

    por_token = collections.Counter(
        (e.get("natureza") or "") for e in cache.values())
    try:
        natureza.escrever_cache(args.cache, cache)
        # Cache sem manifesto nao e citavel: de quando e o dado, quem ficou de
        # fora, e quanto do acervo o ChEMBL sequer conhece.
        destino = Path(args.cache)
        destino.with_suffix(".manifesto.json").write_text(
            json.dumps({"cache": destino.name,
                        # `ja_estavam` e o que o cache poupou de rede;
                        # `total_no_cache` descreve o arquivo publicado.
                        "contagens": {"pedidos": len(set(chaves)),
                                      "ja_estavam": no_cache,
                                      "novos": novos,
                                      "falharam": len(problemas),
                                      "total_no_cache": len(cache)},
                        "por_natureza": dict(sorted(por_token.items())),
                        "problemas": problemas},
                       ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8")
    except OSError as e:
        print(f"[ERRO] {e}", file=sys.stderr)
        return SAIDA_ERRO

    print(f"{novos} composto(s) novo(s) no cache; {no_cache} ja estavam; "
          f"{len(problemas)} falhou/falharam.")
    for token, quantos in sorted(por_token.items()):
        print(f"  {token}: {quantos}")
    if problemas:
        for texto in problemas[:10]:
            print(f"[AVISO] {texto}", file=sys.stderr)
        return SAIDA_PARCIAL
    return SAIDA_OK


if __name__ == "__main__":
    raise SystemExit(main())
