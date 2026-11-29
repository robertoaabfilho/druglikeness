#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
anotar_pchembl.py

Acrescenta a coluna `pchembl` a `dados/referencias_alvo.tsv`, por juncao em
(alvo, molecula). SO acrescenta coluna: nunca adiciona, remove ou reordena
linha.

    python -m mods.anotar_pchembl dados/referencias_alvo.tsv

Por que so a coluna
-------------------
`similar_pchembl` responde "o conhecido mais parecido age ali com que forca?".
O arquivo foi coletado com o filtro `pchembl >= 6` e nao guardou o valor.

Recoletar do zero mudaria o CONJUNTO de linhas -- o ChEMBL andou desde a
coleta --, e a contagem de referencias por alvo e o que decide `indeterminado`
em `dominio.MIN_REFERENCIAS`: o salto medido esta entre 373 e 1.549 e o corte
declarado e 500. Linha a mais ou a menos poderia mudar a zona de um alvo e,
por ela, a ORDEM do ranking -- de carona numa mudanca que era para ser de
coluna. Quem quiser recoletar que o faca como mudanca PROPRIA, com a contagem
na mao.

Molecula que a consulta nao encontra fica com a celula VAZIA, nunca zero: zero
afirmaria afinidade nenhuma sobre um ativo selecionado por ter pchembl >= 6.
Quando ha mais de uma medida para o mesmo par, fica a MAIOR -- o mesmo `max`
das faixas, e o mesmo criterio com que o par entrou no arquivo.

Cliente generico, sem identificar o usuario ao servico externo.
"""

import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

from mods.evidencias.atomico import escrever_texto

BASE = "https://www.ebi.ac.uk/chembl/api/data/activity.json"
AGENTE = "druglikeness-benchmark/1.0 (research script)"
CAMPOS = "molecule_chembl_id,pchembl_value,assay_type"
# Os MESMOS filtros com que o arquivo foi coletado (ver
# `dados/referencias_alvo.LEIA-ME.md`): pchembl >= 6 e ensaio dirigido (B/F).
# Outro filtro aqui traria um valor que nao corresponde a linha que existe.
PCHEMBL_MIN = 6.0
ENSAIOS = ("B", "F")
PAGINA = 1000


def _json(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": AGENTE})
    for tentativa in range(6):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.loads(r.read())
        except Exception:
            if tentativa == 5:
                raise
            time.sleep(3 * (tentativa + 1))
    raise RuntimeError("inalcancavel")


def _maior(atividades, por_molecula: dict) -> None:
    for a in atividades:
        if a.get("assay_type") not in ENSAIOS:
            continue
        molecula, valor = a.get("molecule_chembl_id"), a.get("pchembl_value")
        if not molecula or valor in (None, ""):
            continue
        valor = float(valor)
        if valor > por_molecula.get(molecula, -1.0):
            por_molecula[molecula] = valor


def _obter_rede(alvo: str) -> dict:
    """{molecula: maior pchembl} do alvo, do ChEMBL.

    `order_by` NAO e enfeite: a paginacao por offset do ChEMBL nao e estavel
    sem ordenacao, e sem ele a primeira execucao real perdeu 2.631 das 5.790
    linhas de CHEMBL233 -- pares que existiam na API saiam com celula vazia, e
    nada reclamava. Mesmo com ele, o que faltar e repescado par a par em
    `anotar`."""
    por_molecula: dict[str, float] = {}
    offset = 0
    while True:
        q = urllib.parse.urlencode({"target_chembl_id": alvo,
                                    "pchembl_value__gte": PCHEMBL_MIN,
                                    "only": CAMPOS, "limit": PAGINA,
                                    "order_by": "molecule_chembl_id",
                                    "offset": offset})
        corpo = _json(f"{BASE}?{q}")
        lote = corpo.get("activities", [])
        _maior(lote, por_molecula)
        total = (corpo.get("page_meta") or {}).get("total_count") or 0
        offset += len(lote)
        if offset >= total or not lote:
            break
        time.sleep(0.4)
    return por_molecula


def _obter_par_rede(alvo: str, molecula: str):
    """Maior pchembl do PAR, ou None. Consulta exata, sem paginacao: e a
    repescagem do que o lote nao trouxe."""
    q = urllib.parse.urlencode({"target_chembl_id": alvo,
                                "molecule_chembl_id": molecula,
                                "pchembl_value__gte": PCHEMBL_MIN,
                                "only": CAMPOS, "limit": PAGINA})
    por_molecula: dict[str, float] = {}
    _maior(_json(f"{BASE}?{q}").get("activities", []), por_molecula)
    time.sleep(0.2)
    return por_molecula.get(molecula)


def _texto(valor: float) -> str:
    """Sem zero a direita inutil: `8.9`, nao `8.90`."""
    texto = f"{valor:.2f}".rstrip("0").rstrip(".")
    return texto or "0"


def anotar(caminho, *, obter=_obter_rede,
           obter_par=_obter_par_rede) -> tuple[int, int]:
    """Acrescenta/atualiza `pchembl` no arquivo. Devolve (anotadas, sem valor)."""
    caminho = Path(caminho)
    linhas = caminho.read_text(encoding="utf-8").splitlines()
    if not linhas:
        raise ValueError(f"{caminho}: arquivo vazio")
    nomes = [c.lstrip("#").strip() for c in linhas[0].split("\t")]
    for exigida in ("alvo_chembl_id", "molecula_chembl_id"):
        if exigida not in nomes:
            raise ValueError(
                f"{caminho}: precisa da coluna {exigida}; achei {nomes}")
    i_alvo = nomes.index("alvo_chembl_id")
    i_molecula = nomes.index("molecula_chembl_id")
    # Coluna que ja exista e REUSADA, nao duplicada: rodar duas vezes nao pode
    # criar dois `pchembl`.
    tem_coluna = "pchembl" in nomes
    i_pchembl = nomes.index("pchembl") if tem_coluna else len(nomes)
    largura = len(nomes) if tem_coluna else len(nomes) + 1

    corpo = [l for l in linhas[1:] if l.strip()]
    alvos = sorted({l.split("\t")[i_alvo].strip() for l in corpo})
    por_alvo = {alvo: obter(alvo) for alvo in alvos}

    anotadas = sem_valor = 0
    saida = ["#" + "\t".join(nomes + ([] if tem_coluna else ["pchembl"]))]
    for linha in corpo:
        campos = linha.split("\t")
        campos += [""] * (largura - len(campos))
        alvo, molecula = campos[i_alvo].strip(), campos[i_molecula].strip()
        valor = por_alvo.get(alvo, {}).get(molecula)
        if valor is None and molecula:
            # Repescagem par a par: celula vazia nao reclama de nada, e o
            # arquivo sairia incompleto com `similar_pchembl` mentindo por
            # omissao. A consulta do par e exata.
            valor = obter_par(alvo, molecula)
        if valor is None:
            campos[i_pchembl] = ""
            sem_valor += 1
        else:
            campos[i_pchembl] = _texto(valor)
            anotadas += 1
        saida.append("\t".join(campos))
    # Escrita atomica: este arquivo custou 18 mil consultas e e revisado a mao.
    escrever_texto(caminho, "\n".join(saida) + "\n")
    return anotadas, sem_valor


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        print(__doc__.strip().splitlines()[4], file=sys.stderr)
        return 2
    caminho = Path(argv[0])
    if not caminho.is_file():
        print(f"[ERRO] arquivo nao encontrado: {caminho}", file=sys.stderr)
        return 2
    try:
        anotadas, sem_valor = anotar(caminho)
    except (OSError, ValueError) as e:
        print(f"[ERRO] {e}", file=sys.stderr)
        return 2
    print(f"{anotadas} linha(s) com pchembl, {sem_valor} sem.")
    return 0 if sem_valor == 0 else 3


if __name__ == "__main__":
    raise SystemExit(main())
