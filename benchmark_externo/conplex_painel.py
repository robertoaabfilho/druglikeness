"""O ConPLex, como esta publicado, fica acima do azar neste corpus?

O que esta medicao decide
-------------------------
O Adendo 1 mediu que o modelo oficial do ChEMBL caiu no azar neste corpus nao
por ser inferior, mas porque o LIMIAR DE ROTULO do treino dele (quinase <= 30
nM) exclui a faixa de µM em que produto natural age. O ConPLex tem o mesmo
regime: o artigo (PNAS, 10.1073/pnas.2220778120) define positivo como
`K_D < 30` nM. Logo a arquitetura e a certa -- recebe SEQUENCIA, nao painel
fixo -- e o rotulo e o mesmo que ja falhou.

Esta e a medicao barata que decide se vale re-treinar: se o checkpoint, COMO
ESTA, ja fica acima do azar, o re-treino com limiar de µM esta justificado por
medida. Se fica no azar, o projeto inteiro esta respondido sem gastar nele.

Desenho (o MESMO do Adendo 9, para ser comparavel)
--------------------------------------------------
ativos    ChEMBL, pchembl >= 6, ensaio B ou F; ano = primeiro documento
          teste = primeiro documento >= 2022
          referencia = primeiro documento <= 2020 (so para o eixo ECFP4)
decoys    ativos de OUTROS alvos do painel (actives-as-decoys, Chen 2019),
          excluindo os que sao ativos no alvo em questao. Decoy sorteado da
          biblioteca infla AUROC a 0,96 -- medido no Adendo 5 e de novo aqui
          na primeira versao do teste do ChemBERTa.
escores   conplex  cos(projecao Morgan-2048, projecao ProtBert) -- replica
                   exata do checkpoint ConPLex_v1_BindingDB
          p        chembl_28_multitask.onnx, a coluna do alvo (so existe para
                   os 616 alvos do painel) -- o comparador de producao

Tres avisos que esta medicao carrega, e que o relatorio tem de repetir
----------------------------------------------------------------------
1. O ConPLex v1 foi treinado em BindingDB, que espelha boa parte do ChEMBL.
   Ativo de documento >= 2022 reduz a sobreposicao mas nao a elimina. O vies,
   portanto, e PRO ConPLex: um resultado negativo aqui e conclusivo, um
   positivo limitrofe nao.
2. Os ativos aqui tem pchembl >= 6, isto e <= 1 µM -- mais favoravel ao
   ConPLex do que o corpus real de produto natural, que vive acima disso.
   Falhar aqui implica falhar la; o contrario nao vale.
3. O ConPLex TRUNCA a proteina em 1022 residuos. Canal ionico e alvo grande
   passam disso, e a coluna `truncado` registra quais -- para que a conclusao
   nao seja lida como valendo igual para todos.

Desempate PESSIMISTA (decoy na frente entre iguais), como no holdout escalado.
A projecao e ReLU, logo o cosseno da MUITO empate exato em zero: sem isso o
prec@k sairia inflado pela ordem de insercao.
"""
import csv, json, math, random, sys, time
from pathlib import Path

import site
sys.path.append(site.getusersitepackages())

CACHES = [Path(c) for c in sys.argv[1].split(",")]   # cache_painel,cache_usuario
META = Path(sys.argv[2])           # alvos_meta.json
SEQS = Path(sys.argv[3])           # sequencias.json
PESOS = Path(sys.argv[4])          # ConPLex_v1_BindingDB.pt
DIR_PB = Path(sys.argv[5])         # protbert/
MODELO_DIR = Path(sys.argv[6])     # modelo_mt28/
SAIDA = Path(sys.argv[7])

N_DECOYS = 8000
SEMENTE = 20261128
ANO_REF, ANO_TESTE = 2020, 2022
CORTE_ECFP = 0.20
MIN_TESTE = 10                     # ativos de teste; o ConPLex nao usa ref
MIN_REF = 50                       # so para o eixo ECFP4
KS = (5, 10, 20, 50)
N_THREADS = 6                      # a prospecao usa a maquina: nao tomar tudo

import numpy as np
import torch
torch.set_num_threads(N_THREADS)
import onnxruntime
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog("rdApp.*")

sys.path.insert(0, str(Path(__file__).resolve().parent))
from conplex_nucleo import ConPLex, morgan2048, MAX_RESIDUOS

gen1024 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
so = onnxruntime.SessionOptions()
so.intra_op_num_threads = N_THREADS
sessao = onnxruntime.InferenceSession(
    str(MODELO_DIR / "chembl_28_multitask.onnx"), sess_options=so)
PAINEL = json.load(open(MODELO_DIR / "targets_28.json"))
COLUNA = {a: i for i, a in enumerate(PAINEL)}


def ler_alvo(arq):
    """molecule_chembl_id -> (smiles, primeiro ano). Identico ao Adendo 9."""
    por_mol = {}
    for a in json.loads(arq.read_text()):
        if a.get("assay_type") not in ("B", "F"):
            continue
        sm, mid, ano = (a.get("canonical_smiles"), a.get("molecule_chembl_id"),
                        a.get("document_year"))
        if not (sm and mid and ano):
            continue
        ano = int(ano)
        if mid not in por_mol or ano < por_mol[mid][1]:
            por_mol[mid] = (sm, ano)
    return por_mol


def auroc(escore, rotulo):
    """AUROC por postos MEDIOS: o empate conta meio, nao um.

    O cosseno do ConPLex sai de duas projecoes ReLU, logo empata exato em zero
    com frequencia. Com posto simples o empate viraria habilidade ou azar
    conforme a ordem de insercao -- que e arbitraria."""
    e = np.asarray(escore, dtype=float); r = np.asarray(rotulo)
    n1, n0 = int((r == 1).sum()), int((r == 0).sum())
    if n1 == 0 or n0 == 0:
        return float("nan")
    ordem = np.argsort(e, kind="mergesort")
    postos = np.empty(len(e), dtype=float)
    i = 0
    while i < len(e):
        j = i
        while j + 1 < len(e) and e[ordem[j + 1]] == e[ordem[i]]:
            j += 1
        postos[ordem[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return (postos[r == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0)


def precisao(p, rot, dentro, ks=KS):
    """prec@k, desempate PESSIMISTA: entre iguais o decoy vem primeiro."""
    ordem = sorted(range(len(p)),
                   key=lambda i: (0 if dentro[i] else 1, -p[i], rot[i]))
    return {k: sum(rot[i] for i in ordem[:k]) / k for k in ks}


def binom(k, n, q=0.5):
    """p bilateral exato por enumeracao: n e o numero de alvos, nao de linhas."""
    if n == 0:
        return float("nan")
    f = lambda i: math.comb(n, i) * q ** i * (1 - q) ** (n - i)
    a = f(k)
    return min(1.0, sum(f(i) for i in range(n + 1) if f(i) <= a + 1e-12))


def wilcoxon(dif):
    """Wilcoxon pareado EXATO por enumeracao de sinais. Zeros descartados."""
    d = [x for x in dif if x != 0]
    n = len(d)
    if n == 0 or n > 20:
        return float("nan"), n
    postos = {}
    emp = sorted(range(n), key=lambda i: abs(d[i]))
    i = 0
    while i < n:
        j = i
        while j + 1 < n and abs(d[emp[j + 1]]) == abs(d[emp[i]]):
            j += 1
        for k in range(i, j + 1):
            postos[emp[k]] = (i + j) / 2.0 + 1.0
        i = j + 1
    obs = sum(postos[i] for i in range(n) if d[i] > 0)
    total = sum(postos.values())
    conta = 0
    for massa in range(1 << n):
        s = sum(postos[i] for i in range(n) if massa >> i & 1)
        if abs(s - total / 2) >= abs(obs - total / 2) - 1e-9:
            conta += 1
    return conta / (1 << n), n


def pontuar_onnx(fps):
    out = np.zeros((len(fps), len(PAINEL)), dtype=np.float32)
    nome = sessao.get_inputs()[0].name
    for i, f in enumerate(fps):
        v = np.zeros(1024, dtype=np.float32)
        DataStructs.ConvertToNumpyArray(f, v)
        r = sessao.run(None, {nome: v})
        out[i] = np.array([x[0] for x in r], dtype=np.float32)
    return out


def main():
    t0 = time.time()
    meta = json.loads(META.read_text())
    seqs = json.loads(SEQS.read_text())

    # Um alvo pode estar em mais de um cache; o PRIMEIRO cache em que aparece
    # ganha, para que a ordem dos argumentos decida e nao a do sistema de
    # arquivos.
    arquivos = {}
    for c in CACHES:
        for arq in sorted(c.glob("CHEMBL*.json")):
            arquivos.setdefault(arq.stem, arq)
    por_alvo = {}
    for a, arq in sorted(arquivos.items()):
        m = meta.get(a) or {}
        acc = m.get("uniprot") or ""
        if not acc or acc not in seqs:
            continue
        por_alvo[a] = ler_alvo(arq)
    print(f"{len(por_alvo)} alvos com sequencia unica "
          f"(de {len(arquivos)} nos caches)", flush=True)

    # ---- piscina de decoys: ativos dos OUTROS alvos ---------------------
    piscina = {}
    for alvo, mols in por_alvo.items():
        for mid, (sm, _) in mols.items():
            piscina.setdefault(mid, [sm, set()])[1].add(alvo)
    rnd = random.Random(SEMENTE)
    chaves = sorted(piscina); rnd.shuffle(chaves)
    chaves = chaves[:int(N_DECOYS * 1.5)]
    ids, m2048, f1024 = [], [], []
    for mid in chaves:
        v = morgan2048(piscina[mid][0])
        mol = Chem.MolFromSmiles(piscina[mid][0])
        if v is None or mol is None:
            continue
        ids.append(mid); m2048.append(v); f1024.append(gen1024.GetFingerprint(mol))
    print(f"decoys: {len(ids):,}", flush=True)

    modelo = ConPLex(str(PESOS), str(DIR_PB))
    Pd_dec = modelo.proj_droga(np.stack(m2048))
    print(f"projecao das drogas-decoy pronta ({(time.time()-t0)/60:.1f} min)",
          flush=True)
    P_dec = pontuar_onnx(f1024)
    print(f"ONNX dos decoys pronto ({(time.time()-t0)/60:.1f} min)", flush=True)
    idx = {m: i for i, m in enumerate(ids)}

    linhas = []
    for n, alvo in enumerate(sorted(por_alvo), 1):
        mols = por_alvo[alvo]
        tes = [v[0] for v in mols.values() if v[1] >= ANO_TESTE]
        ref = [v[0] for v in mols.values() if v[1] <= ANO_REF]
        if len(tes) < MIN_TESTE:
            continue
        mt, ft = [], []
        for s in tes:
            v = morgan2048(s); mol = Chem.MolFromSmiles(s)
            if v is None or mol is None:
                continue
            mt.append(v); ft.append(gen1024.GetFingerprint(mol))
        if len(mt) < MIN_TESTE:
            continue
        dec = [m for m in ids if alvo not in piscina[m][1]][:N_DECOYS]
        jj = [idx[m] for m in dec]
        rot = np.array([1] * len(mt) + [0] * len(dec))

        seq = seqs[meta[alvo]["uniprot"]]
        pt = modelo.proj_alvo(seq)
        Pd = torch.cat([modelo.proj_droga(np.stack(mt)), Pd_dec[jj]])
        cp = modelo.escore(Pd, pt)

        linha = {"alvo": alvo, "uniprot": meta[alvo]["uniprot"],
                 "nome": meta[alvo].get("nome", ""),
                 "organismo": meta[alvo].get("organismo", ""),
                 "n_residuos": len(seq),
                 "truncado": "sim" if len(seq) > MAX_RESIDUOS else "",
                 "no_painel_onnx": "sim" if alvo in COLUNA else "",
                 "teste": len(mt), "ref": len(ref), "decoys": len(dec),
                 "auroc_conplex": round(float(auroc(cp, rot)), 4),
                 "frac_zero_conplex": round(float((cp == 0).mean()), 4)}

        if alvo in COLUNA:
            p = np.concatenate([pontuar_onnx(ft)[:, COLUNA[alvo]],
                                P_dec[jj, COLUNA[alvo]]])
            linha["auroc_p"] = round(float(auroc(p, rot)), 4)
            # ConPLex como ZONA de desempate, do mesmo jeito que o ECFP4 esta
            # em producao: nao pontua, so promove dentro da faixa.
            um = np.ones(len(p), dtype=bool)
            pr_base = precisao(p.tolist(), rot.tolist(), um.tolist())
            pr_cp = precisao(cp.tolist(), rot.tolist(), um.tolist())
            for k in KS:
                linha[f"prec{k}_p"] = round(pr_base[k], 4)
                linha[f"prec{k}_conplex"] = round(pr_cp[k], 4)
            if len(ref) >= MIN_REF:
                fr = [gen1024.GetFingerprint(m) for m in
                      (Chem.MolFromSmiles(s) for s in ref) if m is not None]
                if len(fr) >= MIN_REF:
                    ecfp = np.array([
                        float(np.mean(sorted(
                            DataStructs.BulkTanimotoSimilarity(f, fr),
                            reverse=True)[:5]))
                        for f in ft + [f1024[j] for j in jj]])
                    pr_e = precisao(p.tolist(), rot.tolist(),
                                    (ecfp >= CORTE_ECFP).tolist())
                    pr_c = precisao(p.tolist(), rot.tolist(),
                                    ((ecfp >= CORTE_ECFP)
                                     | (cp > 0)).tolist())
                    for k in KS:
                        linha[f"prec{k}_ecfp"] = round(pr_e[k], 4)
                        linha[f"prec{k}_ecfp_mais_cp"] = round(pr_c[k], 4)
        linhas.append(linha)
        print(f"  [{n}] {alvo} {linha['nome'][:34]:34s} teste={len(mt):4d} "
              f"res={len(seq):5d}{' TRUNC' if linha['truncado'] else '     '} "
              f"AUROC cp={linha['auroc_conplex']:.4f}"
              + (f" p={linha['auroc_p']:.4f}" if "auroc_p" in linha else "")
              + f"  ({(time.time()-t0)/60:.1f} min)", flush=True)

    campos = ["alvo", "uniprot", "nome", "organismo", "n_residuos", "truncado",
              "no_painel_onnx", "teste", "ref", "decoys", "auroc_conplex",
              "frac_zero_conplex", "auroc_p"] + [
        f"prec{k}_{a}" for a in ("p", "conplex", "ecfp", "ecfp_mais_cp")
        for k in KS]
    with open(SAIDA, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=campos, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader(); w.writerows(linhas)
    print(f"\n{SAIDA}  ({len(linhas)} alvos, {(time.time()-t0)/60:.1f} min)")


if __name__ == "__main__":
    main()
