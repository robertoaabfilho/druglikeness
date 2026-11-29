"""ChEMBL target id -> (accession unico, nome, organismo). Cache incremental."""
import json, sys, time, urllib.request, urllib.error
from pathlib import Path

CACHE = Path(sys.argv[1])          # alvos_meta.json
ALVOS = sorted(p.stem for p in Path(sys.argv[2]).glob("CHEMBL*.json"))
UA = "druglikeness-benchmark/1.0 (research script)"
meta = json.loads(CACHE.read_text()) if CACHE.exists() else {}

def pedir(url, tentativas=5):
    espera = 2.0
    for t in range(tentativas):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            if t == tentativas - 1:
                raise
            print(f"    retry {t+1}: {e}", flush=True)
            time.sleep(espera); espera *= 2
    return None

faltam = [a for a in ALVOS if a not in meta]
print(f"{len(ALVOS)} alvos, {len(faltam)} a resolver", flush=True)
for i, a in enumerate(faltam, 1):
    try:
        d = pedir(f"https://www.ebi.ac.uk/chembl/api/data/target/{a}.json")
    except Exception as e:
        print(f"  {a}: FALHOU {e}", flush=True); continue
    comps = d.get("target_components") or []
    acc = comps[0].get("accession") or "" if len(comps) == 1 else ""
    meta[a] = {"uniprot": acc, "nome": d.get("pref_name") or "",
               "organismo": d.get("organism") or "",
               "tipo": d.get("target_type") or "",
               "n_componentes": len(comps)}
    if i % 20 == 0 or i == len(faltam):
        CACHE.write_text(json.dumps(meta, indent=0, sort_keys=True))
        print(f"  {i}/{len(faltam)} ({a} -> {acc})", flush=True)
    time.sleep(0.15)
CACHE.write_text(json.dumps(meta, indent=0, sort_keys=True))
com = sum(1 for v in meta.values() if v.get("uniprot"))
print(f"pronto: {len(meta)} alvos, {com} com accession unico")
