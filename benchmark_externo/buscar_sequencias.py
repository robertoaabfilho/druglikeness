"""accession UniProt -> sequencia. Cache incremental, lotes de 100."""
import json, sys, time, urllib.request
from pathlib import Path

META, CACHE = Path(sys.argv[1]), Path(sys.argv[2])
UA = "druglikeness-benchmark/1.0 (research script)"
seqs = json.loads(CACHE.read_text()) if CACHE.exists() else {}
accs = sorted({v["uniprot"] for v in json.loads(META.read_text()).values()
               if v.get("uniprot")})
faltam = [a for a in accs if a not in seqs]
print(f"{len(accs)} accessions, {len(faltam)} a buscar", flush=True)

def pedir(url, tentativas=5):
    espera = 2.0
    for t in range(tentativas):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode()
        except Exception as e:
            if t == tentativas - 1:
                raise
            print(f"  retry {t+1}: {e}", flush=True); time.sleep(espera); espera *= 2

for i in range(0, len(faltam), 100):
    lote = faltam[i:i + 100]
    q = "+OR+".join(f"accession:{a}" for a in lote)
    texto = pedir("https://rest.uniprot.org/uniprotkb/stream"
                  f"?query={q}&format=fasta")
    atual, partes = None, []
    for linha in texto.splitlines():
        if linha.startswith(">"):
            if atual:
                seqs[atual] = "".join(partes)
            # >sp|P12345|NOME ...
            campos = linha[1:].split("|")
            atual = campos[1] if len(campos) > 2 else None
            partes = []
        elif atual:
            partes.append(linha.strip())
    if atual:
        seqs[atual] = "".join(partes)
    CACHE.write_text(json.dumps(seqs, sort_keys=True))
    print(f"  {min(i+100,len(faltam))}/{len(faltam)}; total {len(seqs)}", flush=True)
    time.sleep(0.5)

falta = [a for a in accs if a not in seqs]
print(f"pronto: {len(seqs)} sequencias; sem sequencia: {len(falta)} {falta[:10]}")
longas = sum(1 for a in accs if a in seqs and len(seqs[a]) > 1022)
print(f"sequencias > 1022 residuos (serao truncadas pelo ProtBert): {longas}")
