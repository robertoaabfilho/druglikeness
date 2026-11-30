#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
coletar_pdb.py

Preenche o cache UniProt -> PDB que a etapa 3 le para publicar `alvo_pdb`.

Esta e a UNICA peca deste caminho que toca a rede, e existe separada por isso:
a etapa 3 publica a coluna lendo o arquivo, e continua sem consultar servico
nenhum -- o que e o que permite `procedencia_do_ranking` ser fixa e a
repeticao da etapa conferir a entrada por MD5.

    python -m mods.coletar_pdb --entrada saida/evidencias.tsv \\
        --cache dados/pdb_por_uniprot.tsv

Consulta so os acessos que faltam. Falha num alvo nao derruba os outros e nao
entra no cache: gravar lista vazia ali afirmaria "nao tem estrutura" sobre um
alvo que nao foi lido.

Codigos de saida
----------------
0 completa; 3 PARCIAL (algum alvo falhou); 2 erro (nada gravado).
"""

import argparse
import json
import sys
from pathlib import Path

from mods.evidencias import pdb
from mods.portao.esquema import ler_tsv

SAIDA_OK = 0
SAIDA_ERRO = 2
SAIDA_PARCIAL = 3

# Os dois nomes que a coluna tem nas saidas do pipeline. Aceitar os dois e o
# que `entrada.py` ja faz com `origem`/`origem_alvo`.
COLUNAS_DE_UNIPROT = ("alvo_uniprot", "uniprot")


def analisar(argv=None):
    ap = argparse.ArgumentParser(
        prog="coletar_pdb",
        description="cache UniProt -> PDB para a coluna alvo_pdb da etapa 3")
    ap.add_argument("--entrada", metavar="TSV", action="append", required=True,
                    help="TSV com coluna alvo_uniprot ou uniprot; pode "
                         "repetir")
    ap.add_argument("--cache", metavar="TSV", required=True,
                    help="arquivo do cache; e lido e reescrito")
    return ap.parse_args(argv)


def _acessos(caminhos) -> list[str]:
    vistos = []
    for caminho in caminhos:
        for linha in ler_tsv(caminho):
            for coluna in COLUNAS_DE_UNIPROT:
                acesso = (linha.get(coluna) or "").strip()
                if acesso:
                    vistos.append(acesso)
                    break
    return vistos


def main(argv=None, *, obter=None) -> int:
    args = analisar(argv)
    for caminho in args.entrada:
        if not Path(caminho).is_file():
            print(f"[ERRO] --entrada: arquivo nao encontrado: {caminho}",
                  file=sys.stderr)
            return SAIDA_ERRO
    try:
        acessos = _acessos(args.entrada)
        cache = pdb.ler_cache(args.cache)
    except (OSError, ValueError) as e:
        print(f"[ERRO] {e}", file=sys.stderr)
        return SAIDA_ERRO

    no_cache = len(cache)
    kwargs = {"obter": obter} if obter is not None else {}
    # Grava antes do fim: a coleta passa de centenas de alvos e leva minutos de
    # rede. Interromper no meio tem de deixar no disco o que ja foi
    # consultado, porque `completar` pula o que esta no cache e a execucao
    # seguinte retoma de onde parou. A escrita e atomica, logo uma interrupcao
    # no meio dela nao destroi o arquivo anterior.
    novos, problemas = pdb.completar(
        cache, acessos,
        ao_gravar=lambda c: pdb.escrever_cache(args.cache, c), **kwargs)

    try:
        pdb.escrever_cache(args.cache, cache)
        # Cache sem manifesto nao e citavel: de quando e o dado, e quem ficou
        # de fora. Ao lado do cache, com o mesmo nome base.
        destino = Path(args.cache)
        destino.with_suffix(".manifesto.json").write_text(
            json.dumps({"cache": destino.name,
                        # `ja_estavam` e o que o cache poupou de rede;
                        # `total_no_cache` descreve o arquivo publicado. As
                        # duas, porque uma so nao responde nenhuma das duas
                        # perguntas por inteiro.
                        "contagens": {"pedidos": len(set(acessos)),
                                      "ja_estavam": no_cache,
                                      "novos": novos,
                                      "falharam": len(problemas),
                                      "total_no_cache": len(cache)},
                        "problemas": problemas},
                       ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8")
    except OSError as e:
        print(f"[ERRO] {e}", file=sys.stderr)
        return SAIDA_ERRO

    print(f"{novos} alvo(s) novo(s) no cache; {no_cache} ja estavam; "
          f"{len(problemas)} falhou/falharam.")
    if problemas:
        for texto in problemas[:10]:
            print(f"[AVISO] {texto}", file=sys.stderr)
        return SAIDA_PARCIAL
    return SAIDA_OK


if __name__ == "__main__":
    raise SystemExit(main())
