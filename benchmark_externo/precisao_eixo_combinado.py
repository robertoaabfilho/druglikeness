"""O ChemBERTa como SEGUNDO EIXO DE DOMINIO melhora o topo do ranqueamento?

Por que esta medicao, e nao o Wilcoxon
--------------------------------------
O teste de eixo (`chemberta_painel.py`) mediu se o cosseno do ChemBERTa separa
ativo de decoy DENTRO da zona morta do ECFP4. Deu +0,09 de AUROC, p=0,090 em
18 alvos -- sugestivo e limitrofe, e limitrofe vai continuar sendo mesmo com o
painel inteiro (z cresce com raiz de n: 24 alvos dariam p~0,047).

Mas a pergunta que decide se o eixo entra em `mods/ranque/dominio.py` nao e
essa. A zona de dominio nao pontua: ela DESEMPATA dentro da faixa prevista
(`faixa.chave`). Logo o que ela tem de melhorar e o TOPO da lista. Isso se
mede direto, e nao depende de significancia num teste de 24 alvos.

Desenho
-------
modelo    chembl_28_multitask.onnx (ChEMBL 28, jan/2021) -- o mesmo do Adendo 6
ativos    ChEMBL, pchembl >= 6, ensaio B ou F
          referencia = primeiro documento <= 2020  (dentro do treino)
          teste      = primeiro documento >= 2022  (FORA do treino: sem o
                       vazamento que deu 0,97-1,00 no Adendo 5)
decoys    ativos de OUTROS alvos do painel (actives-as-decoys, Chen 2019)
escore    p do alvo na saida do modelo -- identico nos tres arranjos; o que
          muda e so a ORDEM DE DESEMPATE

Tres arranjos comparados, com o escore IGUAL nos tres:
  base       ordena por p, so
  ecfp       ordena por (zona ECFP4, p)       <- o que esta em producao hoje
  combinado  ordena por (zona ECFP4 ou ChemBERTa, p)

A zona combinada promove o composto que QUALQUER um dos dois eixos considere
dentro do dominio. E essa a hipotese de resgate: se a zona morta do ECFP4 e
artefato do fingerprint, o composto que o ChemBERTa ve perto volta ao topo.

O corte do ChemBERTa nao pode ser decretado
-------------------------------------------
0,20 no ECFP4 foi calibrado (AUROC 0,4987 abaixo contra 0,6819 acima). O
cosseno do ChemBERTa vive noutra escala. Para nao inventar constante, o corte
sai do PERCENTIL dos decoys que iguala a taxa de aprovacao do corte do ECFP4 --
e a calibracao e feita nos alvos de REFERENCIA (metade dos alvos, sorteio
fixo), nunca nos alvos em que a precisao e medida. Decidir o corte no mesmo
conjunto onde se mede seria a mesma falha que eu cometi no Adendo 8.

Empate: desempate PESSIMISTA (decoy na frente), como no holdout escalado.
"""
import csv, json, math, random, sys
import time
from pathlib import Path

# `-I` ignora o site-packages do usuario, onde o onnxruntime foi instalado.
# Aponto so esse diretorio, em vez de abrir mao do `-I`: o cache do ChEMBL e
# a pasta do modelo sao dado baixado, e `-I` e o que impede um modulo plantado
# ali de ser importado.
import site
sys.path.append(site.getusersitepackages())

CACHE, MODELO_DIR, SAIDA = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
N_DECOYS = 8000
SEMENTE = 20261128
ANO_REF, ANO_TESTE = 2020, 2022
CORTE_ECFP = 0.20
MIN_REF, MIN_TESTE = 50, 10
KS = (5, 10, 20, 50)
LOTE_CB = 256
MODELO_CB = "DeepChem/ChemBERTa-77M-MTR"

import numpy as np
import onnxruntime
import torch
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator, DataStructs
RDLogger.DisableLog("rdApp.*")
from transformers import AutoModel, AutoTokenizer

gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
disp = "cuda" if torch.cuda.is_available() else "cpu"
tok = AutoTokenizer.from_pretrained(MODELO_CB)
rede = AutoModel.from_pretrained(MODELO_CB).to(disp).eval()
sessao = onnxruntime.InferenceSession(str(MODELO_DIR / "chembl_28_multitask.onnx"))
PAINEL = json.load(open(MODELO_DIR / "targets_28.json"))
COLUNA = {a: i for i, a in enumerate(PAINEL)}


@torch.no_grad()
def embutir(lista):
    saida = []
    for i in range(0, len(lista), LOTE_CB):
        x = tok(lista[i:i + LOTE_CB], return_tensors="pt", padding=True,
                truncation=True, max_length=256).to(disp)
        h = rede(**x).last_hidden_state
        m = x["attention_mask"].unsqueeze(-1).to(h.dtype)
        v = (h * m).sum(1) / m.sum(1).clamp(min=1)
        saida.append(torch.nn.functional.normalize(v, dim=1).cpu())
    return torch.cat(saida) if saida else torch.zeros(0, 384)


def top5(E, R, k=5):
    if len(R) == 0:
        return np.zeros(len(E))
    saida, Rd = [], R.to(disp)
    for i in range(0, len(E), 2048):
        s = E[i:i + 2048].to(disp) @ Rd.T
        saida.append(s.topk(min(k, s.shape[1]), dim=1).values.mean(1).cpu().numpy())
    return np.concatenate(saida)


def pontuar(fps):
    """Matriz (molecula x 616). Uma chamada por molecula devolve os 616."""
    out = np.zeros((len(fps), len(PAINEL)), dtype=np.float32)
    nome = sessao.get_inputs()[0].name
    for i, f in enumerate(fps):
        v = np.zeros(1024, dtype=np.float32)
        DataStructs.ConvertToNumpyArray(f, v)
        r = sessao.run(None, {nome: v})
        out[i] = np.array([x[0] for x in r], dtype=np.float32)
    return out


def ler_alvo(arq):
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


def precisao(p, rot, dentro, ks=KS):
    """prec@k com desempate PESSIMISTA: entre iguais, decoy primeiro.

    `dentro` e booleano por molecula: True ordena antes. A chave e
    (-dentro, -p, rotulo) -- rotulo crescente poe o 0 na frente do 1.
    """
    ordem = sorted(range(len(p)),
                   key=lambda i: (0 if dentro[i] else 1, -p[i], rot[i]))
    return {k: sum(rot[i] for i in ordem[:k]) / k for k in ks}


def main():
    t0 = time.time()
    arquivos = sorted(CACHE.glob("CHEMBL*.json"))
    por_alvo = {a.stem: ler_alvo(a) for a in arquivos
                if a.stem in COLUNA}
    print(f"{len(por_alvo)} alvos no cache que estao no painel do modelo",
          flush=True)

    # piscina de decoys = ativos de outros alvos
    piscina = {}
    for alvo, mols in por_alvo.items():
        for mid, (sm, _) in mols.items():
            piscina.setdefault(mid, [sm, set()])[1].add(alvo)
    rnd = random.Random(SEMENTE)
    chaves = sorted(piscina); rnd.shuffle(chaves)
    chaves = chaves[:int(N_DECOYS * 1.5)]
    ids, smis, fps = [], [], []
    for mid in chaves:
        m = Chem.MolFromSmiles(piscina[mid][0])
        if m is None:
            continue
        ids.append(mid); smis.append(piscina[mid][0])
        fps.append(gen.GetFingerprint(m))
    print(f"decoys: {len(ids):,}; pontuando com o modelo...", flush=True)
    P_dec = pontuar(fps)
    E_dec = embutir(smis)
    idx = {m: i for i, m in enumerate(ids)}
    print(f"decoys prontos ({(time.time()-t0)/60:.1f} min)", flush=True)

    # metade dos alvos calibra o corte do ChemBERTa, metade mede
    alvos = sorted(por_alvo)
    rnd2 = random.Random(SEMENTE + 1)
    rnd2.shuffle(alvos)
    calib = set(alvos[:len(alvos) // 2])
    print(f"{len(calib)} alvos de calibracao, "
          f"{len(alvos)-len(calib)} de medicao", flush=True)

    dados = {}
    for alvo in sorted(por_alvo):
        mols = por_alvo[alvo]
        ref = [v[0] for v in mols.values() if v[1] <= ANO_REF]
        tes = [v[0] for v in mols.values() if v[1] >= ANO_TESTE]
        if len(ref) < MIN_REF or len(tes) < MIN_TESTE:
            continue
        f_ref, s_ref = [], []
        for s in ref:
            m = Chem.MolFromSmiles(s)
            if m is not None:
                f_ref.append(gen.GetFingerprint(m)); s_ref.append(s)
        f_tes, s_tes = [], []
        for s in tes:
            m = Chem.MolFromSmiles(s)
            if m is not None:
                f_tes.append(gen.GetFingerprint(m)); s_tes.append(s)
        if len(f_ref) < MIN_REF or len(f_tes) < MIN_TESTE:
            continue
        dec = [m for m in ids if alvo not in piscina[m][1]][:N_DECOYS]
        jj = [idx[m] for m in dec]
        col = COLUNA[alvo]

        p = np.concatenate([pontuar(f_tes)[:, col], P_dec[jj, col]])
        rot = np.array([1] * len(f_tes) + [0] * len(dec))
        ecfp = np.array([
            float(np.mean(sorted(DataStructs.BulkTanimotoSimilarity(f, f_ref),
                                 reverse=True)[:5]))
            for f in f_tes + [fps[j] for j in jj]])
        R = embutir(s_ref)
        E = torch.cat([embutir(s_tes), E_dec[jj]])
        cb = top5(E, R)
        dados[alvo] = (p, rot, ecfp, cb, len(f_ref), len(f_tes), len(dec))
        print(f"  {alvo}: ref={len(f_ref)} teste={len(f_tes)} dec={len(dec)}"
              f" ({(time.time()-t0)/60:.1f} min)", flush=True)

    # ---- corte do ChemBERTa: calibrado nos alvos de calibracao ----------
    # Alvo a alvo, o quantil do cosseno dos DECOYS que iguala a fracao de
    # decoys que o corte 0,20 do ECFP4 aprova. A mediana desses quantis vira
    # o corte unico. Decoy e nao teste porque o teste e o que se mede.
    quantis = []
    for alvo in calib:
        if alvo not in dados:
            continue
        p, rot, ecfp, cb, *_ = dados[alvo]
        d = rot == 0
        aprovados = float((ecfp[d] >= CORTE_ECFP).mean())
        if aprovados <= 0 or aprovados >= 1:
            continue
        quantis.append(float(np.quantile(cb[d], 1.0 - aprovados)))
    if not quantis:
        raise SystemExit("nenhum alvo de calibracao utilizavel")
    CORTE_CB = float(np.median(quantis))
    print(f"\ncorte do ChemBERTa calibrado em {len(quantis)} alvos: "
          f"{CORTE_CB:.4f}  (faixa {min(quantis):.4f}-{max(quantis):.4f})",
          flush=True)

    linhas = []
    agr = {a: {k: [] for k in KS} for a in ("base", "ecfp", "combinado")}
    for alvo, (p, rot, ecfp, cb, nref, ntes, ndec) in sorted(dados.items()):
        if alvo in calib:
            continue                      # medir onde se calibrou e circular
        dentro_e = ecfp >= CORTE_ECFP
        dentro_c = cb >= CORTE_CB
        arranjos = {"base": np.ones(len(p), dtype=bool),
                    "ecfp": dentro_e,
                    "combinado": dentro_e | dentro_c}
        linha = {"alvo": alvo, "ref": nref, "teste": ntes, "decoys": ndec,
                 "ativos_fora_ecfp": int(rot[~dentro_e].sum()),
                 "resgatados_cb": int(rot[(~dentro_e) & dentro_c].sum())}
        for nome, dentro in arranjos.items():
            pr = precisao(p.tolist(), rot.tolist(), dentro.tolist())
            for k, v in pr.items():
                linha[f"prec{k}_{nome}"] = round(v, 4)
                agr[nome][k].append(v)
        linhas.append(linha)

    campos = (["alvo", "ref", "teste", "decoys", "ativos_fora_ecfp",
               "resgatados_cb"]
              + [f"prec{k}_{a}" for a in ("base", "ecfp", "combinado")
                 for k in KS])
    with open(SAIDA, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=campos, delimiter="\t")
        w.writeheader(); w.writerows(linhas)

    print(f"\n=== {len(linhas)} alvos de medicao ===")
    print(f"{'k':>4}  {'base':>8}  {'ecfp':>8}  {'combinado':>10}   "
          f"{'comb - ecfp':>12}")
    for k in KS:
        b, e, c = (float(np.mean(agr[a][k])) for a in ("base", "ecfp", "combinado"))
        print(f"{k:>4}  {b:8.4f}  {e:8.4f}  {c:10.4f}   {c-e:+12.4f}")

    # teste de sinais sobre os alvos: combinado melhora prec@20?
    def binom(k, n, q=0.5):
        if n == 0:
            return float("nan")
        f = lambda i: math.comb(n, i) * q ** i * (1 - q) ** (n - i)
        a = f(k)
        return min(1.0, sum(f(i) for i in range(n + 1) if f(i) <= a + 1e-12))

    for k in KS:
        dif = [c - e for c, e in zip(agr["combinado"][k], agr["ecfp"][k])]
        g = sum(1 for x in dif if x > 0); pr = sum(1 for x in dif if x < 0)
        print(f"prec@{k}: melhora em {g} alvos, piora em {pr}, "
              f"igual em {len(dif)-g-pr}  p={binom(g, g+pr):.4g}")

    resg = sum(l["resgatados_cb"] for l in linhas)
    fora = sum(l["ativos_fora_ecfp"] for l in linhas)
    print(f"\nativos fora da zona do ECFP4: {fora}; "
          f"resgatados pelo ChemBERTa: {resg}"
          + (f" ({resg/fora*100:.1f}%)" if fora else ""))
    print(f"\n{SAIDA} ({(time.time()-t0)/60:.1f} min)")


if __name__ == "__main__":
    main()
