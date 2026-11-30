#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
precisao_pareada.py

Recalcula, a partir de `resultado_precisao_combinada.tsv`, os testes pareados
POR ALVO que o Adendo 9 publica -- os dois sentidos:

    ecfp      vs base   a conclusao que VALIDA a producao
    combinado vs ecfp   a conclusao que REJEITA o ChemBERTa

Existe porque a primeira versao do adendo testou so o segundo e afirmou o
primeiro com medias agregadas. Teste para o rival e nenhum para a propria
conclusao e assimetria de regua, e numero publicado sem meio de recalcular e a
mesma falha noutra forma.

O teste e o de SINAIS sobre os pares discordantes, nao o Wilcoxon: 90% a 96%
dos alvos sao empate, e dividir empates afoga o sinal (p=0,34 no k=5, onde os
sinais dao 0,031). Quem decide e o par em que a ordem muda.

    python precisao_pareada.py [--tsv resultado_precisao_combinada.tsv]
"""

import argparse
import csv
import math

KS = (5, 10, 20, 50)
COMPARACOES = (("ecfp", "base"), ("combinado", "ecfp"))


def _binomial_bilateral(acertos: int, n: int) -> float:
    """p bilateral do teste de sinais, sem depender de scipy."""
    if n == 0:
        return float("nan")
    def c(k):
        return math.comb(n, k) * 0.5 ** n
    alvo = c(acertos)
    # Soma das caudas: todo k cuja probabilidade nao excede a observada.
    return min(1.0, sum(c(k) for k in range(n + 1) if c(k) <= alvo + 1e-15))


def analisar(linhas, a: str, b: str, k: int) -> dict:
    x = [float(l[f"prec{k}_{a}"]) for l in linhas]
    y = [float(l[f"prec{k}_{b}"]) for l in linhas]
    dif = [u - v for u, v in zip(x, y)]
    melhora = sum(1 for d in dif if d > 0)
    piora = sum(1 for d in dif if d < 0)
    empate = sum(1 for d in dif if d == 0)
    m = sum(dif) / len(dif)
    s = (sum((d - m) ** 2 for d in dif) / (len(dif) - 1)) ** 0.5
    ep = s / math.sqrt(len(dif))
    return {"media_a": sum(x) / len(x), "media_b": sum(y) / len(y),
            "dif": m, "ic": (m - 1.96 * ep, m + 1.96 * ep),
            "melhora": melhora, "piora": piora, "empate": empate,
            "p": _binomial_bilateral(melhora, melhora + piora)}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="precisao_pareada")
    ap.add_argument("--tsv", default="resultado_precisao_combinada.tsv")
    args = ap.parse_args(argv)
    with open(args.tsv, encoding="utf-8") as f:
        linhas = list(csv.DictReader(f, delimiter="\t"))
    print(f"{len(linhas)} alvos de medicao em {args.tsv}\n")
    for a, b in COMPARACOES:
        print(f"=== {a} vs {b}")
        for k in KS:
            r = analisar(linhas, a, b, k)
            print(f"  prec@{k:<2}  {r['media_a']:.4f} vs {r['media_b']:.4f}  "
                  f"dif {r['dif']:+.4f} "
                  f"IC95 [{r['ic'][0]:+.4f}; {r['ic'][1]:+.4f}]  "
                  f"melhora {r['melhora']:>2} / piora {r['piora']:>2} / "
                  f"empate {r['empate']:>3}  sinais p={r['p']:.3g}")
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
