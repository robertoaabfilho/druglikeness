"""A zona morta do ECFP4 e morta, ou e so o ECFP4 que nao a ve?

Versao corrigida. A primeira tentativa (`chemberta_zona_morta.py`) tinha dois
defeitos de DESENHO, nao de execucao, e por isso nao respondeu nada:

1. Decoy sorteado da biblioteca. Similaridade separa ativo de molecula
   qualquer sem precisar de habilidade: deu AUROC 0,96 nos dois eixos, o mesmo
   vies que no Adendo 5 levou o PP4CKD de 0,572 real para 0,97-1,00 aparente.
   Aqui o decoy e ATIVO DE OUTRO ALVO (actives-as-decoys, Chen et al. 2019):
   todos sao moleculas que alguem ja otimizou contra alguma coisa, logo
   "parece farmaco" deixa de ser sinal.
2. Sete alvos, 48 ativos na zona morta, 43 deles de um unico alvo com 67
   referencias. Ali "zona morta" media "alvo pobre de referencia". Aqui sao os
   alvos do holdout do Adendo 6, que no estrato de novidade somam 1.769
   ativos.

O que se mede, e o que NAO se mede
----------------------------------
Mede-se o EIXO DE DISTANCIA, nunca um preditor: nenhum modelo treinado em
ChEMBL entra aqui, logo nao ha o vazamento do Adendo 5. A referencia so olha
documento <= 2020 e o teste so documento >= 2022.

Conclusao agregada por alvo, nao por molecula empilhada: empilhar deixou um
alvo valer 90% do resultado na primeira tentativa. O teste principal e o de
SINAIS sobre os alvos -- em quantos deles o ChemBERTa bate o ECFP4 dentro da
zona morta -- porque ele nao se deixa dominar por um alvo grande. O agregado
empilhado fica como numero secundario.
"""
import csv, json, math, random, sys, time
from pathlib import Path

csv.field_size_limit(10 ** 9)
CACHE, SAIDA = Path(sys.argv[1]), Path(sys.argv[2])
N_DECOYS = 8000
SEMENTE = 20261128
ANO_REF, ANO_TESTE = 2020, 2022
CORTE_MORTO = 0.20
MIN_REF, MIN_TESTE = 50, 10
MIN_ATIVOS_MORTOS, MIN_DECOYS_MORTOS = 10, 50
LOTE = 256
MODELO = "DeepChem/ChemBERTa-77M-MTR"

import numpy as np
import torch
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator, DataStructs, inchi
RDLogger.DisableLog("rdApp.*")
from transformers import AutoModel, AutoTokenizer

gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
disp = "cuda" if torch.cuda.is_available() else "cpu"
print(f"dispositivo: {disp}", flush=True)
tok = AutoTokenizer.from_pretrained(MODELO)
rede = AutoModel.from_pretrained(MODELO).to(disp).eval()


def auroc(escores, rotulos):
    """AUC = P(ativo > inativo), empate = 0,5, por postos medios."""
    pares = sorted(zip(escores, rotulos), key=lambda p: p[0])
    n = len(pares)
    postos = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and pares[j + 1][0] == pares[i][0]:
            j += 1
        m = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            postos[k] = m
        i = j + 1
    npos = sum(1 for _, r in pares if r == 1)
    nneg = n - npos
    if not npos or not nneg:
        return float("nan")
    s = sum(p for p, (_, r) in zip(postos, pares) if r == 1)
    return (s - npos * (npos + 1) / 2.0) / (npos * nneg)


def ep_hanley(a, npos, nneg):
    q1, q2 = a / (2 - a), 2 * a * a / (1 + a)
    return math.sqrt((a * (1 - a) + (npos - 1) * (q1 - a ** 2)
                      + (nneg - 1) * (q2 - a ** 2)) / (npos * nneg))


def binomial_bilateral(k, n, p=0.5):
    """p-valor exato do teste de sinais, sem scipy."""
    if n == 0:
        return float("nan")
    def pmf(i):
        return math.comb(n, i) * p ** i * (1 - p) ** (n - i)
    alvo = pmf(k)
    return min(1.0, sum(pmf(i) for i in range(n + 1)
                        if pmf(i) <= alvo + 1e-12))


@torch.no_grad()
def embutir(smiles_lista):
    """Media dos tokens (mascarada pelo attention), normalizada em L2."""
    saida = []
    for i in range(0, len(smiles_lista), LOTE):
        x = tok(smiles_lista[i:i + LOTE], return_tensors="pt", padding=True,
                truncation=True, max_length=256).to(disp)
        h = rede(**x).last_hidden_state
        m = x["attention_mask"].unsqueeze(-1).to(h.dtype)
        v = (h * m).sum(1) / m.sum(1).clamp(min=1)
        saida.append(torch.nn.functional.normalize(v, dim=1).cpu())
    return torch.cat(saida) if saida else torch.zeros(0, 384)


def cos_top5(E, R, k=5):
    if len(R) == 0:
        return np.zeros(len(E))
    saida, Rd = [], R.to(disp)
    for i in range(0, len(E), 2048):
        s = E[i:i + 2048].to(disp) @ Rd.T
        saida.append(s.topk(min(k, s.shape[1]), dim=1).values.mean(1).cpu().numpy())
    return np.concatenate(saida)


def ler_alvo(arq):
    """{molecule_chembl_id: (smiles, primeiro ano)} do ensaio B ou F."""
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


def main():
    t0 = time.time()
    e = embutir(["CCCCO", "CCCCCO", "c1ccc2c(c1)nc(n2C)C(=O)Nc1ccccc1"])
    print(f"sanidade do embedding: cos(butanol, pentanol) = {float(e[0]@e[1]):.3f}"
          f"  cos(butanol, benzimidazol) = {float(e[0]@e[2]):.3f}", flush=True)

    arquivos = sorted(CACHE.glob("CHEMBL*.json"))
    print(f"{len(arquivos)} alvos no cache", flush=True)
    por_alvo = {a.stem: ler_alvo(a) for a in arquivos}

    # ---- piscina de decoys: ativo de OUTRO alvo -------------------------
    # Um por molecula, com o conjunto de alvos em que ela foi medida, para que
    # a exclusao por alvo seja exata e nao por InChIKey recalculado 145 vezes.
    piscina = {}
    for alvo, mols in por_alvo.items():
        for mid, (sm, _) in mols.items():
            if mid not in piscina:
                piscina[mid] = [sm, set()]
            piscina[mid][1].add(alvo)
    print(f"piscina de ativos: {len(piscina):,} moleculas", flush=True)
    rnd = random.Random(SEMENTE)
    chaves = sorted(piscina)
    rnd.shuffle(chaves)
    # Amostra maior que N_DECOYS: cada alvo descarta dela o que mediu.
    chaves = chaves[:int(N_DECOYS * 1.5)]
    fp_pool, emb_pool, ok_pool = {}, None, []
    smiles_pool = []
    for mid in chaves:
        m = Chem.MolFromSmiles(piscina[mid][0])
        if m is None:
            continue
        fp_pool[mid] = gen.GetFingerprint(m)
        ok_pool.append(mid)
        smiles_pool.append(piscina[mid][0])
    emb_pool = embutir(smiles_pool)
    indice_pool = {mid: i for i, mid in enumerate(ok_pool)}
    print(f"decoys preparados: {len(ok_pool):,}", flush=True)

    linhas = []
    emp = {"morto": {"ecfp": [], "cb": [], "r": []},
           "tudo": {"ecfp": [], "cb": [], "r": []}}
    for alvo in sorted(por_alvo):
        mols = por_alvo[alvo]
        ref = [v[0] for v in mols.values() if v[1] <= ANO_REF]
        tes = [v[0] for v in mols.values() if v[1] >= ANO_TESTE]
        if len(ref) < MIN_REF or len(tes) < MIN_TESTE:
            continue
        dec_ids = [m for m in ok_pool if alvo not in piscina[m][1]][:N_DECOYS]

        f_ref = []
        for s in ref:
            m = Chem.MolFromSmiles(s)
            if m is not None:
                f_ref.append(gen.GetFingerprint(m))
        if len(f_ref) < MIN_REF:
            continue
        f_tes, s_tes = [], []
        for s in tes:
            m = Chem.MolFromSmiles(s)
            if m is not None:
                f_tes.append(gen.GetFingerprint(m)); s_tes.append(s)
        if len(f_tes) < MIN_TESTE:
            continue

        f_con = f_tes + [fp_pool[m] for m in dec_ids]
        rot = np.array([1] * len(f_tes) + [0] * len(dec_ids))
        ecfp = np.array([
            float(np.mean(sorted(DataStructs.BulkTanimotoSimilarity(f, f_ref),
                                 reverse=True)[:5])) for f in f_con])
        R = embutir(ref)
        E = torch.cat([embutir(s_tes),
                       emb_pool[[indice_pool[m] for m in dec_ids]]])
        cb = cos_top5(E, R)

        a_t_e, a_t_c = auroc(ecfp.tolist(), rot.tolist()), auroc(cb.tolist(), rot.tolist())
        morto = ecfp < CORTE_MORTO
        na, ni = int(rot[morto].sum()), int((1 - rot[morto]).sum())
        linha = dict(alvo=alvo, ref=len(f_ref), teste=len(f_tes),
                     decoys=len(dec_ids), auroc_ecfp=round(a_t_e, 4),
                     auroc_chemberta=round(a_t_c, 4),
                     na_zona_morta=int(morto.sum()), ativos_mortos=na,
                     decoys_mortos=ni, auroc_ecfp_morto="",
                     auroc_chemberta_morto="")
        if na >= MIN_ATIVOS_MORTOS and ni >= MIN_DECOYS_MORTOS:
            a_m_e = auroc(ecfp[morto].tolist(), rot[morto].tolist())
            a_m_c = auroc(cb[morto].tolist(), rot[morto].tolist())
            linha["auroc_ecfp_morto"] = round(a_m_e, 4)
            linha["auroc_chemberta_morto"] = round(a_m_c, 4)
            emp["morto"]["ecfp"].extend(ecfp[morto].tolist())
            emp["morto"]["cb"].extend(cb[morto].tolist())
            emp["morto"]["r"].extend(rot[morto].tolist())
        emp["tudo"]["ecfp"].extend(ecfp.tolist())
        emp["tudo"]["cb"].extend(cb.tolist())
        emp["tudo"]["r"].extend(rot.tolist())
        linhas.append(linha)
        print(f"{alvo}: ref={len(f_ref)} teste={len(f_tes)} dec={len(dec_ids)}"
              f" | tudo E {a_t_e:.3f} C {a_t_c:.3f}"
              f" | morto n={int(morto.sum())} at={na}"
              f" E {linha['auroc_ecfp_morto'] or '-'}"
              f" C {linha['auroc_chemberta_morto'] or '-'}", flush=True)

    campos = ["alvo", "ref", "teste", "decoys", "auroc_ecfp", "auroc_chemberta",
              "na_zona_morta", "ativos_mortos", "decoys_mortos",
              "auroc_ecfp_morto", "auroc_chemberta_morto"]
    with open(SAIDA, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=campos, delimiter="\t")
        w.writeheader(); w.writerows(linhas)

    print(f"\n=== {len(linhas)} alvos medidos ===")

    # ---- teste principal: sinais sobre os ALVOS -------------------------
    pares = [(l["alvo"], l["auroc_ecfp_morto"], l["auroc_chemberta_morto"])
             for l in linhas if l["auroc_ecfp_morto"] != ""]
    print(f"\nZONA MORTA -- {len(pares)} alvos com ativos suficientes "
          f"(>= {MIN_ATIVOS_MORTOS} ativos, >= {MIN_DECOYS_MORTOS} decoys)")
    if pares:
        venceu = sum(1 for _, e, c in pares if c > e)
        empate = sum(1 for _, e, c in pares if c == e)
        n = len(pares) - empate
        med_e = float(np.median([e for _, e, _ in pares]))
        med_c = float(np.median([c for _, _, c in pares]))
        acima_e = sum(1 for _, e, _ in pares if e > 0.5)
        acima_c = sum(1 for _, _, c in pares if c > 0.5)
        print(f"  mediana AUROC   ECFP4 {med_e:.4f}   ChemBERTa {med_c:.4f}")
        print(f"  acima do azar   ECFP4 {acima_e}/{len(pares)}   "
              f"ChemBERTa {acima_c}/{len(pares)}")
        print(f"  teste de sinais ChemBERTa > ECFP4 em {venceu}/{n} alvos"
              f"  p={binomial_bilateral(venceu, n):.4g}"
              + (f"  ({empate} empates fora)" if empate else ""))
        print(f"  ECFP4 acima do azar: p={binomial_bilateral(acima_e, len(pares)):.4g}")
        print(f"  ChemBERTa acima do azar: p={binomial_bilateral(acima_c, len(pares)):.4g}")

    print("\n--- agregado empilhado (secundario: um alvo grande pesa mais) ---")
    for marca in ("tudo", "morto"):
        d = emp[marca]
        if sum(d["r"]) < 5:
            print(f"{marca}: ativos insuficientes"); continue
        n, npos = len(d["r"]), int(sum(d["r"]))
        print(f"\n{marca}: n={n:,} ativos={npos} taxa-base={npos/n*100:.3f}%")
        for eixo, nome in (("ecfp", "ECFP4 sim_top5"),
                           ("cb", "ChemBERTa cos_top5")):
            a = auroc(d[eixo], d["r"])
            ep = ep_hanley(a, npos, n - npos)
            print(f"  {nome:<22} AUROC {a:.4f}  EP {ep:.4f}  "
                  f"IC95% [{a-1.96*ep:.4f}, {a+1.96*ep:.4f}]  z={(a-0.5)/ep:+.2f}")
    print(f"\n{SAIDA} ({(time.time()-t0)/60:.1f} min)")


if __name__ == "__main__":
    main()
