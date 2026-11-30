#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
coletar_chembl.py

Gera o `evidencias_chembl.csv` da etapa 1 a partir da LISTA DE LIGANTES,
consultando o ChEMBL por COMPOSTO.

    python -m mods.coletar_chembl --ligantes input/ligantes.tsv \\
        --saida input/evidencias_chembl.csv

Por que isto existe
-------------------
O arquivo sempre veio de uma COPIA MANUAL -- `input/procedencia.json` registra
a origem, um CSV de 138 MB da base de prospeccao trazido por
`mods/instantaneo.py` --, e o pipeline nunca o gerou. Duas consequencias: o
acervo nao corresponde aos alvos da execucao (175 mil linhas, a maioria de
alvo que ninguem pediu) e a VERSAO do ChEMBL nao entra em manifesto nenhum --
o MD5 de um arquivo de 138 MB era tudo que amarrava a medida.

Por que por COMPOSTO, e nao por alvo
------------------------------------
    por alvo      1 requisicao por ~1.000 ensaios do alvo. Barato com poucos
                  alvos; inviavel com os ~939 alvos humanos que o
                  enriquecimento de uma doenca produz.
    por composto  1 requisicao por composto, e cobre TODOS os alvos de uma vez.
    por par       ligantes x alvos. Inviavel sempre.

Por composto tambem e o que a pergunta pede: o acervo passa a ser "tudo o que
se mediu DESTES compostos", e a etapa 1 filtra pelos alvos que importam. O
custo e proporcional a lista de ligantes, e nao a quantidade de ensaios dos
alvos: 107.123 ligantes sao 107.123 requisicoes, com cache e retomada.

O que ele NAO faz
-----------------
Nao converte unidade nem calcula `pchembl`: copia o que a fonte traz. Quem
deriva pchembl de MIC em ug/mL e `medido.py`, na etapa 1, com a massa molar do
SMILES -- pôr a mesma conta em dois lugares e garantir que elas divirjam.

Nao inventa nome de alvo. Ensaio sem alvo nomeado sai com a celula vazia, e
`medido.py` o descarta: escrever um nome ali faria a linha casar com um alvo
que o ensaio nao mediu.

Codigos de saida
----------------
0 completa; 3 PARCIAL (algum composto falhou; a saida existe e esta
incompleta, e o manifesto registra `execucao_parcial`); 2 erro (nada gravado).
"""

import argparse
import csv
import sys
from pathlib import Path

from mods.evidencias import atomico
from mods.evidencias.chembl import erro_de_item
from mods.evidencias.entrada import ler_ligantes
from mods.evidencias.manifesto import texto_do_manifesto
from mods.evidencias.procedencia import md5_ou_none

SAIDA_OK = 0
SAIDA_ERRO = 2
SAIDA_PARCIAL = 3

# O cabecalho do acervo copiado, preservado letra por letra: e o contrato que
# `medido.validar_cabecalho` confere, e um nome diferente aqui faria toda linha
# cair como "sem alvo" -- o resultado pareceria "sem evidencia".
CABECALHO = [
    "InChIKey", "composto", "atividade", "correspondencia",
    "molecula_ensaiada", "alvo", "organismo_alvo", "descricao_ensaio",
    "tipo_ensaio", "medida", "relacao", "valor", "unidade", "pchembl",
    "comentario", "PMID", "DOI", "ano", "revista", "documento_chembl",
]

# Quantas atividades por requisicao. 1.000 e o teto da API do ChEMBL.
PAGINA = 1000

# A cada quantos COMPOSTOS o arquivo de retomada e gravado.
#
# A mesma licao de `pdb.completar`: acumular tudo e gravar so no fim faz uma
# interrupcao custar toda a rede ja gasta. MEDIDO: a coleta dos 126
# antibioticos do Orange Book levou ~8 minutos e 218.069 linhas, e com os
# 107.123 ligantes da base real seriam horas.
#
# O progresso vai para `<saida>.parcial`, e NAO para o destino. Tres garantias
# tem de valer juntas, e publicar o parcial no destino quebrava a segunda:
#
#   1. o destino nunca fica meio escrito  -> temporario e troca, como antes;
#   2. o destino ANTERIOR nunca e trocado por um parcial -> uma coleta completa
#      que estivesse ali seria destruida por uma execucao interrompida;
#   3. a rede ja gasta nunca se perde     -> o `.parcial` guarda.
#
# `.parcial` e a mesma convencao que `empacotar.py` ja usa, e e arquivo de
# RETOMADA, nao saida: ele nao tem manifesto (nao e tabela citavel) e e
# removido quando a coleta termina.
A_CADA = 25


def _texto(valor) -> str:
    return "" if valor is None else str(valor).strip()


def linhas_do_composto(ligante: dict, atividades, *, correspondencia: str):
    """Uma linha de CSV por atividade.

    `correspondencia` e "exata" ou "estereoisomero", e vem de quem resolveu o
    ligante: a InChIKey completa casa exata, a parental casa estereoisomero. O
    rotulo viaja ate `medido.py`, que mantem a linha e a marca -- um
    estereoisomero e outro composto, e a atividade medida nele nao e a do
    ligante.
    """
    chave = (ligante.get("inchikey") or ligante.get("inchikey_parental") or "")
    for a in atividades:
        medida = _texto(a.get("standard_type")) or _texto(a.get("type"))
        alvo = _texto(a.get("target_pref_name"))
        yield {
            "InChIKey": chave.strip().upper(),
            "composto": (_texto(a.get("molecule_pref_name"))
                         or _texto(a.get("molecule_chembl_id"))),
            "atividade": f"{alvo} ({medida})" if alvo or medida else "",
            "correspondencia": correspondencia,
            "molecula_ensaiada": _texto(a.get("molecule_chembl_id")),
            "alvo": alvo,
            "organismo_alvo": _texto(a.get("target_organism")),
            "descricao_ensaio": _texto(a.get("assay_description")),
            "tipo_ensaio": _texto(a.get("assay_type")),
            "medida": medida,
            "relacao": (_texto(a.get("standard_relation"))
                        or _texto(a.get("relation"))),
            "valor": _texto(a.get("standard_value")),
            "unidade": _texto(a.get("standard_units")),
            # COPIADO, nunca calculado: ver o cabecalho do modulo.
            "pchembl": _texto(a.get("pchembl_value")),
            "comentario": _texto(a.get("activity_comment")),
            "PMID": "",
            "DOI": "",
            "ano": _texto(a.get("document_year")),
            "revista": _texto(a.get("document_journal")),
            "documento_chembl": _texto(a.get("document_chembl_id")),
        }


def _obter_requests(inchikey: str, parental: str) -> tuple[list[dict], str]:
    """(atividades, correspondencia) de um ligante, pela rede.

    Tenta a InChIKey COMPLETA primeiro e cai para a parental depois, na mesma
    ordem de `chembl.resolver_ligante`: a chave exata e identidade, a parental
    e um conjunto que pode conter outros estereoisomeros.
    """
    from mods.evidencias.chembl import _moleculas, _obter_json_requests, _url

    for chave, correspondencia in ((inchikey, "exata"),
                                   (parental, "estereoisomero")):
        if not chave:
            continue
        moleculas = _moleculas("molecule_structures__standard_inchi_key",
                               chave, _obter_json_requests, 20)
        ids = [m["molecule_chembl_id"] for m in moleculas
               if m.get("molecule_chembl_id")]
        if not ids:
            continue
        atividades: list[dict] = []
        for id_molecula in ids:
            offset = 0
            while True:
                url = _url("activity.json", molecule_chembl_id=id_molecula,
                           limit=str(PAGINA), offset=str(offset))
                resposta = _obter_json_requests(url)
                pagina = resposta.get("activities") or []
                atividades.extend(pagina)
                offset += len(pagina)
                if not (resposta.get("page_meta") or {}).get("next"):
                    break
        return atividades, correspondencia
    return [], "exata"


def analisar(argv=None):
    ap = argparse.ArgumentParser(
        prog="coletar_chembl",
        description="gera evidencias_chembl.csv consultando o ChEMBL por "
                    "composto")
    ap.add_argument("--ligantes", metavar="TSV", required=True,
                    help="ligantes.tsv: exige nome e smiles, como a etapa 1")
    ap.add_argument("--saida", metavar="CSV", required=True,
                    help="evidencias_chembl.csv a escrever; o manifesto sai "
                         "ao lado, com `.manifesto.json` no lugar da extensao")
    ap.add_argument("--limite", type=int, metavar="N",
                    help="usar so os N primeiros ligantes")
    ap.add_argument("--retomar", action="store_true",
                    help="nao consulta o composto que ja esta na saida. E o "
                         "caso normal depois de uma interrupcao: a saida e "
                         "publicada a cada lote, e o que ja custou rede nao "
                         "volta a rede. Sem a flag a saida e REFEITA -- uma "
                         "coleta nova sobre a mesma lista tem de poder "
                         "substituir a antiga, senao um acervo velho "
                         "contamina o novo em silencio")
    return ap.parse_args(argv)


def _caminho_do_manifesto(saida) -> Path:
    return Path(saida).with_suffix(".manifesto.json")


def caminho_parcial(saida) -> Path:
    return Path(str(Path(saida).expanduser()) + ".parcial")


def _ler_csv(caminho) -> list[dict]:
    arquivo = Path(caminho).expanduser()
    if not arquivo.is_file():
        return []
    with open(arquivo, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def linhas_para_retomar(saida) -> list[dict]:
    """As linhas ja coletadas: do `.parcial` quando ha, senao do destino.

    O `.parcial` vem primeiro porque ele e mais novo por construcao -- ele so
    existe quando uma coleta foi interrompida depois da ultima publicacao.
    """
    return _ler_csv(caminho_parcial(saida)) or _ler_csv(saida)


def chaves_de(linhas) -> set:
    return {(l.get("InChIKey") or "").strip().upper() for l in linhas
            if (l.get("InChIKey") or "").strip()}


def main(argv=None, *, obter=None, versao_chembl=None,
         a_cada: int = A_CADA) -> int:
    args = analisar(argv)
    obter = obter or _obter_requests
    try:
        ligantes, problemas_entrada = ler_ligantes(args.ligantes, args.limite)
    except (OSError, ValueError) as e:
        print(f"[ERRO] {e}", file=sys.stderr)
        return SAIDA_ERRO
    for p in problemas_entrada:
        print(f"[{p.gravidade}] ligantes, linha {p.linha}, {p.campo}: "
              f"{p.mensagem}", file=sys.stderr)
    if not ligantes:
        print(f"[ERRO] {args.ligantes}: nenhum ligante legivel", file=sys.stderr)
        return SAIDA_ERRO

    if versao_chembl is None:
        # Versao indeterminada PARA a coleta, como na etapa 1: um acervo sem
        # versao e exatamente o que a copia manual era, e e o defeito que este
        # modulo existe para corrigir.
        from mods.evidencias.cache import URL_CHEMBL_STATUS
        from mods.evidencias.chembl import _obter_json_requests
        try:
            versao_chembl = _obter_json_requests(
                URL_CHEMBL_STATUS)["chembl_db_version"]
        except (OSError, KeyError, TypeError) as e:
            print(f"[ERRO] versao do ChEMBL indeterminada: {e}",
                  file=sys.stderr)
            return SAIDA_ERRO

    problemas: list[str] = []
    n_linhas = 0
    # `--retomar` le a propria saida: ela e o registro do que ja foi coletado,
    # e nao ha segundo arquivo de estado para divergir dela.
    coletadas = linhas_para_retomar(args.saida) if args.retomar else []
    ja_feitas = chaves_de(coletadas)
    n_linhas = len(coletadas)
    if ja_feitas:
        print(f"[info] --retomar: {len(ja_feitas)} composto(s) ja coletado(s); "
              "nao voltam a rede", file=sys.stderr)

    def _escrever(destino, linhas) -> None:
        tmp = atomico.temporario(destino)
        try:
            with open(tmp, "w", encoding="utf-8", newline="") as f:
                escritor = csv.DictWriter(f, fieldnames=CABECALHO,
                                          lineterminator="\n")
                escritor.writeheader()
                for linha in linhas:
                    escritor.writerow({c: linha.get(c, "") for c in CABECALHO})
            atomico.publicar(tmp, destino)
        finally:
            Path(tmp).unlink(missing_ok=True)

    def gravar_retomada() -> None:
        """So o `.parcial`: sem manifesto, porque nao e tabela citavel."""
        _escrever(caminho_parcial(args.saida), coletadas)

    try:
        novos = 0
        for i, ligante in enumerate(ligantes, 1):
            nome = ligante.get("nome", "")
            chave = ((ligante.get("inchikey") or "").strip().upper()
                     or (ligante.get("inchikey_parental") or "").strip().upper())
            if chave and chave in ja_feitas:
                continue
            try:
                atividades, correspondencia = obter(
                    (ligante.get("inchikey") or "").strip(),
                    (ligante.get("inchikey_parental") or "").strip())
            except Exception as e:                  # noqa: BLE001
                if not erro_de_item(e) and not isinstance(e, OSError):
                    raise
                # Falha de item: uma lista de 107 mil compostos nao pode
                # perder tudo por uma requisicao.
                problemas.append(f"{nome}: {type(e).__name__}: {e}")
                print(f"[aviso] {nome}: {e}", file=sys.stderr)
                continue
            coletadas.extend(linhas_do_composto(
                ligante, atividades, correspondencia=correspondencia))
            n_linhas = len(coletadas)
            novos += 1
            if novos % a_cada == 0:
                gravar_retomada()
            if i % 50 == 0:
                print(f"[info] {i}/{len(ligantes)} compostos, "
                      f"{n_linhas} linhas", file=sys.stderr)
    except BaseException:
        # Interrupcao ou falha: guarda o que a rede JA custou e deixa a
        # excecao subir. O DESTINO nao e tocado.
        gravar_retomada()
        raise

    # Fim: saida e manifesto em temporarios, trocados juntos -- tabela sem
    # manifesto nao e citavel.
    tmp = atomico.temporario(args.saida)
    tmp_manifesto = atomico.temporario(_caminho_do_manifesto(args.saida))
    parcial = bool(problemas)
    try:
        with open(tmp, "w", encoding="utf-8", newline="") as f:
            escritor = csv.DictWriter(f, fieldnames=CABECALHO,
                                      lineterminator="\n")
            escritor.writeheader()
            for linha in coletadas:
                escritor.writerow({c: linha.get(c, "") for c in CABECALHO})
        Path(tmp_manifesto).write_text(texto_do_manifesto(
            parametros={"ligantes": args.ligantes,
                        "ligantes_md5": md5_ou_none(args.ligantes),
                        "limite": args.limite,
                        "retomar": bool(args.retomar),
                        "por": "composto",
                        "execucao_parcial": parcial},
            versoes={"chembl": versao_chembl},
            contagens={"compostos_consultados": len(ligantes),
                       "linhas": len(coletadas),
                       "problemas": len(problemas),
                       "detalhe_problemas": problemas}), encoding="utf-8")
        atomico.conferir_publicavel(
            [args.saida, str(_caminho_do_manifesto(args.saida))])
        atomico.publicar(tmp, args.saida)
        atomico.publicar(tmp_manifesto, _caminho_do_manifesto(args.saida))
    finally:
        Path(tmp).unlink(missing_ok=True)
        Path(tmp_manifesto).unlink(missing_ok=True)
    # O `.parcial` e de retomada: deixa-lo para tras faria a proxima execucao
    # com --retomar pular compostos por causa de uma coleta ja concluida.
    caminho_parcial(args.saida).unlink(missing_ok=True)

    print(f"{n_linhas} linha(s) de {len(ligantes)} composto(s) em "
          f"{args.saida}; manifesto em {_caminho_do_manifesto(args.saida)}")
    if problemas:
        print(f"[AVISO] execucao PARCIAL: {len(problemas)} composto(s) nao "
              "consultado(s); o manifesto registra", file=sys.stderr)
        return SAIDA_PARCIAL
    return SAIDA_OK


if __name__ == "__main__":
    sys.exit(main())
