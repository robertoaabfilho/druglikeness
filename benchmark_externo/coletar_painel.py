"""Coleta ChEMBL (pchembl >= 6) dos alvos do holdout de 145, guardando ano.

A lista de alvos vem do RESULTADO do holdout escalado, nao de uma lista nova:
sao exatamente os alvos em que a divisao temporal ja se mostrou viavel, logo a
medicao do ChemBERTa fica comparavel ao Adendo 6 em vez de ser outro recorte.

Alvo gigante fica de fora pelo mesmo motivo do holdout: a coleta nao cabe no
tempo, e um alvo com 15 mil atividades nao muda a conclusao sobre a zona morta.
"""
import csv, json, sys, time, urllib.parse, urllib.request
from pathlib import Path

RESULTADO, SAIDA = Path(sys.argv[1]), Path(sys.argv[2])
SAIDA.mkdir(parents=True, exist_ok=True)
AGENTE = "druglikeness-benchmark/1.0 (research script)"
MAX_ATIVIDADES = 15000
CAMPOS = ("molecule_chembl_id,canonical_smiles,assay_type,document_year,"
          "pchembl_value")

alvos = []
with open(RESULTADO, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["estrato"] == "tudo" and r["alvo"] not in alvos:
            alvos.append(r["alvo"])
print(f"{len(alvos)} alvos", flush=True)

for i, alvo in enumerate(alvos, 1):
    arq = SAIDA / f"{alvo}.json"
    if arq.is_file():
        print(f"[{i}/{len(alvos)}] {alvo}: cache", flush=True); continue
    tudo, off, total = [], 0, None
    while True:
        q = urllib.parse.urlencode({"target_chembl_id": alvo,
            "pchembl_value__gte": 6.0, "only": CAMPOS,
            "limit": 1000, "offset": off})
        req = urllib.request.Request(
            f"https://www.ebi.ac.uk/chembl/api/data/activity.json?{q}",
            headers={"User-Agent": AGENTE})
        for t in range(5):
            try:
                with urllib.request.urlopen(req, timeout=120) as r:
                    d = json.loads(r.read())
                break
            except Exception as e:
                if t == 4:
                    print(f"  {alvo}: desisto ({type(e).__name__})", flush=True)
                    d = None; break
                time.sleep(3 * (t + 1))
        if d is None:
            break
        total = d["page_meta"]["total_count"]
        if total > MAX_ATIVIDADES:
            print(f"[{i}/{len(alvos)}] {alvo}: {total} atividades -- pulado",
                  flush=True)
            tudo = None; break
        lote = d.get("activities", [])
        tudo.extend(lote); off += len(lote)
        if off >= total or not lote:
            break
        time.sleep(0.4)
    if tudo:
        arq.write_text(json.dumps(tudo))
        print(f"[{i}/{len(alvos)}] {alvo}: {len(tudo)}", flush=True)
