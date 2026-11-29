"""Agrega `resultado_conplex.tsv`: o ConPLex fica acima do azar, e ganha de p?

O teste primario e o SINAL ENTRE ALVOS, nao a AUROC empilhada: empilhar alvos
mistura prevalencias diferentes e um alvo grande domina o numero. Foi essa a
correcao que o painel do ChemBERTa obrigou, e vale igual aqui.
"""
import csv, math, sys
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon

ENT = Path(sys.argv[1])
KS = (5, 10, 20, 50)


def binom(k, n, q=0.5):
    if n == 0:
        return float("nan")
    f = lambda i: math.comb(n, i) * q ** i * (1 - q) ** (n - i)
    a = f(k)
    return min(1.0, sum(f(i) for i in range(n + 1) if f(i) <= a + 1e-12))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def sinal(dif, rotulo, nulo="0"):
    g = sum(1 for x in dif if x > 0); p = sum(1 for x in dif if x < 0)
    z = len(dif) - g - p
    print(f"  {rotulo}: acima em {g}, abaixo em {p}, igual em {z}"
          f"  p={binom(g, g + p):.4g}")
    return g, p


def main():
    linhas = list(csv.DictReader(open(ENT), delimiter="\t"))
    print(f"=== {len(linhas)} alvos ===")
    trunc = [l for l in linhas if l["truncado"] == "sim"]
    fora = [l for l in linhas if l["no_painel_onnx"] != "sim"]
    print(f"truncados em 1022 residuos: {len(trunc)}")
    print(f"FORA do painel de 616 do ONNX: {len(fora)}  "
          f"(onde so um modelo de sequencia pode pontuar)")
    print(f"ativos de teste: {sum(int(l['teste']) for l in linhas):,}; "
          f"decoys por alvo: {linhas[0]['decoys']}")

    a_cp = np.array([num(l["auroc_conplex"]) for l in linhas])
    print(f"\n--- 1. O ConPLex fica acima do azar? ---")
    print(f"AUROC do ConPLex: media {a_cp.mean():.4f}  mediana "
          f"{np.median(a_cp):.4f}  faixa {a_cp.min():.4f}-{a_cp.max():.4f}")
    sinal(a_cp - 0.5, "contra 0,5 (teste de sinais entre alvos)")
    z = np.array([num(l["frac_zero_conplex"]) for l in linhas])
    print(f"  fracao de pares com cosseno exatamente 0: media {z.mean():.3f}")

    for rotulo, sub in (("truncados (>1022 res)", trunc),
                        ("nao truncados", [l for l in linhas
                                           if l["truncado"] != "sim"]),
                        ("fora do painel ONNX", fora)):
        if not sub:
            continue
        v = np.array([num(l["auroc_conplex"]) for l in sub])
        print(f"  {rotulo}: n={len(sub)} media {v.mean():.4f} "
              f"mediana {np.median(v):.4f}", end="")
        g = int((v > 0.5).sum()); p = int((v < 0.5).sum())
        print(f"  acima do azar em {g}/{g+p}  p={binom(g, g+p):.4g}")

    # ---- 2. contra o escore de producao, nos MESMOS alvos e linhas --------
    pares = [l for l in linhas if l.get("auroc_p") not in (None, "", "nan")]
    if pares:
        cp = np.array([num(l["auroc_conplex"]) for l in pares])
        pp = np.array([num(l["auroc_p"]) for l in pares])
        print(f"\n--- 2. ConPLex contra o escore de producao (ONNX), "
              f"{len(pares)} alvos do painel ---")
        print(f"AUROC media: ConPLex {cp.mean():.4f}  ONNX p {pp.mean():.4f}"
              f"  diferenca {cp.mean()-pp.mean():+.4f}")
        print(f"AUROC mediana: ConPLex {np.median(cp):.4f}  "
              f"ONNX p {np.median(pp):.4f}")
        sinal(cp - pp, "ConPLex melhor que p")
        d = [float(x) for x in (cp - pp) if x != 0]
        if len(d) >= 6:
            print(f"  Wilcoxon pareado: p={wilcoxon(d, method='auto').pvalue:.4g}"
                  f"  (n={len(d)})")

        print(f"\n--- 3. Topo da lista: prec@k ---")
        print(f"{'k':>4}  {'p (producao)':>13}  {'ConPLex':>9}  {'dif':>8}"
              f"   {'melhora/piora':>14}")
        for k in KS:
            a = np.array([num(l[f"prec{k}_p"]) for l in pares])
            b = np.array([num(l[f"prec{k}_conplex"]) for l in pares])
            dif = b - a
            g = int((dif > 0).sum()); pi = int((dif < 0).sum())
            print(f"{k:>4}  {a.mean():13.4f}  {b.mean():9.4f}  "
                  f"{b.mean()-a.mean():+8.4f}   {g:>5}/{pi:<5} "
                  f"p={binom(g, g+pi):.3g}")

        # ConPLex como ZONA somada a do ECFP4 (o arranjo de producao)
        comz = [l for l in pares if l.get(f"prec20_ecfp") not in (None, "", "nan")]
        if comz:
            print(f"\n--- 4. ConPLex como ZONA de desempate somada ao ECFP4, "
                  f"{len(comz)} alvos ---")
            print(f"{'k':>4}  {'ecfp (hoje)':>12}  {'ecfp+cp':>9}  {'dif':>8}"
                  f"   {'melhora/piora':>14}")
            for k in KS:
                a = np.array([num(l[f"prec{k}_ecfp"]) for l in comz])
                b = np.array([num(l[f"prec{k}_ecfp_mais_cp"]) for l in comz])
                dif = b - a
                g = int((dif > 0).sum()); pi = int((dif < 0).sum())
                print(f"{k:>4}  {a.mean():12.4f}  {b.mean():9.4f}  "
                      f"{b.mean()-a.mean():+8.4f}   {g:>5}/{pi:<5} "
                      f"p={binom(g, g+pi):.3g}")

    print(f"\n--- 5. Os 10 alvos em que o ConPLex vai melhor ---")
    for l in sorted(linhas, key=lambda l: -num(l["auroc_conplex"]))[:10]:
        print(f"  {l['auroc_conplex']:>7}  {l['alvo']:14s} "
              f"{l['nome'][:40]:40s} res={l['n_residuos']:>5} "
              f"{'TRUNC' if l['truncado']=='sim' else '':5s} "
              f"teste={l['teste']:>4}")
    print(f"--- Os 5 piores ---")
    for l in sorted(linhas, key=lambda l: num(l["auroc_conplex"]))[:5]:
        print(f"  {l['auroc_conplex']:>7}  {l['alvo']:14s} "
              f"{l['nome'][:40]:40s} res={l['n_residuos']:>5}")


if __name__ == "__main__":
    main()
