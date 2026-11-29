"""Coleta os 9 alvos declarados pelo usuario COM `document_year`.

O `cache_alvos_dor` nao tem o ano, logo nao permite holdout temporal. Mesmos
campos e mesmo filtro (pchembl >= 6) da coleta do painel, para que os alvos do
usuario entrem na MESMA medicao, sem segundo critério.
"""
import json, sys, time, urllib.parse, urllib.request
from pathlib import Path

SAIDA = Path(sys.argv[1]); SAIDA.mkdir(parents=True, exist_ok=True)
ALVOS = sys.argv[2:]
AGENTE = "druglikeness-benchmark/1.0 (research script)"
CAMPOS = ("molecule_chembl_id,canonical_smiles,assay_type,document_year,"
          "pchembl_value")

for i, alvo in enumerate(ALVOS, 1):
    arq = SAIDA / f"{alvo}.json"
    if arq.is_file():
        print(f"[{i}/{len(ALVOS)}] {alvo}: cache", flush=True); continue
    tudo, off = [], 0
    while True:
        q = urllib.parse.urlencode({"target_chembl_id": alvo,
            "pchembl_value__gte": 6.0, "only": CAMPOS,
            "limit": 1000, "offset": off})
        req = urllib.request.Request(
            f"https://www.ebi.ac.uk/chembl/api/data/activity.json?{q}",
            headers={"User-Agent": AGENTE})
        d = None
        for t in range(6):
            try:
                with urllib.request.urlopen(req, timeout=120) as r:
                    d = json.loads(r.read()); break
            except Exception as e:
                if t == 5:
                    print(f"  {alvo}: desisto ({type(e).__name__} {e})", flush=True)
                else:
                    time.sleep(3 * (t + 1))
        if d is None:
            break
        total = d["page_meta"]["total_count"]
        lote = d.get("activities", [])
        tudo.extend(lote); off += len(lote)
        if off >= total or not lote:
            break
        time.sleep(0.4)
    if tudo:
        arq.write_text(json.dumps(tudo))
        anos = {}
        for a in tudo:
            m, y = a.get("molecule_chembl_id"), a.get("document_year")
            if m and y and a.get("canonical_smiles") and a.get("assay_type") in ("B","F"):
                anos[m] = min(anos.get(m, 9999), int(y))
        print(f"[{i}/{len(ALVOS)}] {alvo}: {len(tudo)} atividades, "
              f"{len(anos)} mols B/F; ref<=2020={sum(1 for v in anos.values() if v<=2020)}"
              f" teste>=2022={sum(1 for v in anos.values() if v>=2022)}", flush=True)
