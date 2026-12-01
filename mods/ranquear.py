#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ranquear.py

Etapa 3: ordena compostos pela evidencia de alvo da etapa 1, em faixas
lexicograficas, e publica `ranking.tsv`, `nao_ranqueados.tsv` e o
`manifesto.json` dentro de `--saida`.

Desenho: `docs/superpowers/specs/2026-11-26-fase3-ranqueamento-design.md`.

Por que a ordem nao sai de semelhanca quimica
---------------------------------------------
Ordenar por semelhanca fisico-quimica com as drogas de referencia do sintoma e
a abordagem obvia -- e e cega a alvo. Medido no controle de 12 farmacos: os dois QED mais altos sao ciprofloxacino (0,893) e
linezolida (0,892), AMBOS do grupo que CAUSA dor neuropatica, enquanto os que
tratam ficam entre 0,539 e 0,814. Nenhum ajuste de peso corrige isso, porque a
informacao que separa os dois grupos -- em que alvo o composto age -- nao
entrava na conta.

As faixas, e por que nao ha constante nenhuma aqui
--------------------------------------------------
    1a  MEDIDA em alvo do usuario          -> max pchembl
    1b  MEDIDA em alvo do enriquecimento   -> max pchembl
    2a  so PREVISTA, alvo do usuario       -> max p x (1 - p_negativo)
    2b  so PREVISTA, alvo do enriquecimento
    3   nenhuma evidencia afirmativa       -> NAO ranqueia

A procedencia e sub-faixa em vez de peso, e a classe de evidencia e a chave
externa: evidencia MEDIDA num alvo que o pesquisador nao listou e uma
descoberta, e rebaixa-la sob a previsao do alvo ja conhecido esconderia o unico
resultado que o enriquecimento tem para dar.

Codigos de saida
----------------
0 completa; 3 PARCIAL; 1 nenhum composto utilizavel; 2 erro (nada publicado).
"""

import argparse
import math
import sys
from pathlib import Path
from typing import Callable, NamedTuple

# Permite `python mods/ranquear.py`: a raiz do repositorio entra no caminho.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from mods.evidencias import atomico, procedencia
from mods.evidencias.manifesto import (hashes_de_entrada_ausentes,
                                       ler_manifesto, texto_do_manifesto,
                                       verificar_manifesto)
from mods.evidencias.esquema import TIPO_PREDITO, numero_para_celula
from mods.evidencias.resumo import MINIMO_TREINO
from mods.quimica import forma_parental, inchikey_de, molecula
from mods.portao.esquema import EscritorTSV, ler_tsv
from mods.evidencias import pdb as mod_pdb
from mods.ranque import dominio, esquema, negativo
from mods.ranque.faixa import (CORTE_FAIXA, ORIGENS_DO_USUARIO, chave,
                               classificar,
                               ORIGENS_DE_ENRIQUECIMENTO)

SAIDA_OK = 0
SAIDA_SEM_ENTRADA = 1
SAIDA_ERRO = 2
SAIDA_PARCIAL = 3

NOME_RANKING = "ranking.tsv"
NOME_LISTA = "lista.tsv"
NOME_NAO_RANQUEADOS = "nao_ranqueados.tsv"
NOME_MANIFESTO = "manifesto.json"


INDETERMINADO = "indeterminado"
LOTE = 512
NOME_MANIFESTO_REPETICAO = "manifesto_repeticao.json"

# Chaves que, se mudarem, fazem a repeticao dar outro arquivo. As da etapa 1
# nao servem: esta etapa nao consulta servico nenhum, e depende do PP4CKD, que
# a etapa 2 nao conhece.
VERSOES_DA_REPETICAO = ("rdkit", "torch", "pp4ckd_md5", "rotulos_md5",
                        "evidencias_md5", "portao_md5", "alvos_md5", "pdb_md5",
                        "ligantes_md5")
# `rotulos_md5` entra porque o `target_labels.tsv` decide organismo, `n_ativos`
# e `pref_name` -- a mascara do canal negativo inteira. Sem ele, repetir com
# outro espaco de alvos era ACEITO e publicava outro escore como se fosse o
# mesmo. A etapa 1 ja listava `rotulos_md5` entre as chaves dela.
# `dispositivo` NAO entra: ele so e conhecido depois de abrir o modelo, e a
# verificacao tem de recusar antes de escrever qualquer coisa. Divergencia de
# dispositivo AVISA, como na etapa 2, onde repetir uma execucao de GPU avisa em
# vez de prometer igualdade bit a bit.
PARAMETROS_DA_REPETICAO = ("canal_negativo", "minimo_treino", "lote",
                           "limite", "portao", "corte_faixa",
                           "antialvo_nao_humano", "antialvo_humano")
# MD5 que o manifesto TEM de trazer para a repeticao poder conferir a entrada.
ENTRADAS_HASHEADAS = ("evidencias_md5",)
# As condicionais sao lidas dos PARAMETROS do manifesto anterior (e o que
# `hashes_de_entrada_ausentes` compara), por isso a chave e o nome do
# parametro registrado, nao o da flag.
CONDICIONAIS = (("portao", "portao_md5"), ("alvos", "alvos_md5"),
                ("pdb", "pdb_md5"),
                ("canal_negativo", "pp4ckd_md5"),
                ("canal_negativo", "rotulos_md5"),
                ("canal_negativo", "ligantes_md5"))


class Modelo(NamedTuple):
    """O PP4CKD como esta etapa o usa, com a costura que os testes substituem.

    `prever` recebe uma lista de fingerprints e devolve a matriz de
    probabilidades (um composto por linha, um alvo por coluna). A rede fica
    atras dela para que o canal possa ser testado sem o checkpoint real, que
    nao esta no repositorio."""
    rotulos: list[dict]
    cfg: dict
    dispositivo: str
    prever: Callable
    checkpoint: str


def _inteiro_positivo(texto: str) -> int:
    valor = int(texto)
    if valor <= 0:
        raise argparse.ArgumentTypeError("tem de ser maior que zero")
    return valor


def analisar(argv=None):
    ap = argparse.ArgumentParser(
        prog="ranquear.py",
        description="Etapa 3: ordena compostos pela evidencia de alvo.")
    ap.add_argument("--evidencias", required=True, metavar="TSV",
                    help="evidencias.tsv da etapa 1")
    ap.add_argument("--saida", required=True, metavar="DIR",
                    help="DIRETORIO que recebe as tabelas e o manifesto")
    ap.add_argument("--portao", metavar="TSV",
                    help="portao.tsv da etapa 2. Reprovado nao ranqueia, mas "
                         "sai em " + NOME_NAO_RANQUEADOS + " com o criterio. "
                         "Sem isto, a coluna diz 'nao consultado' -- nunca "
                         "'aprovado' por omissao")
    ap.add_argument("--alvos", metavar="TSV",
                    help="alvos_enriquecidos.tsv da etapa 1")
    ap.add_argument("--pdb", metavar="TSV",
                    help="cache UniProt->PDB de `mods/coletar_pdb.py`. Sem "
                         "isto a coluna alvo_pdb sai vazia -- esta etapa nao "
                         "consulta servico nenhum")
    ap.add_argument("--limite", type=_inteiro_positivo, metavar="N",
                    help="usar so os N primeiros compostos")
    ap.add_argument("--ligantes", metavar="TSV",
                    help="ligantes.tsv da etapa 1. O canal negativo precisa do "
                         "SMILES, que `evidencias.tsv` nao traz -- sem isto o "
                         "canal nao roda")
    ap.add_argument("--checkpoint", metavar="PT",
                    help="pesos do PP4CKD. Sem eles nao ha canal negativo, e o "
                         "manifesto registra `canal_negativo: false`")
    ap.add_argument("--rotulos", metavar="TSV",
                    help="target_labels.tsv do PP4CKD: diz quais alvos existem "
                         "e quantas moleculas treinaram cada um")
    ap.add_argument("--manifesto-etapa1", metavar="JSON",
                    help="manifesto.json da etapa 1. RECUSA rodar se o MD5 do "
                         "--checkpoint diferir do que ele registra: os dois "
                         "lados de `p x (1 - p_negativo)` tem de vir do mesmo "
                         "modelo, senao a ordem depende de quais arquivos "
                         "estavam em disco")
    ap.add_argument("--com-antialvo-humano", action="store_true",
                    help="poe no canal negativo tambem o alvo HUMANO que nao "
                         "e afirmativo (nao foi pedido nem veio do "
                         "enriquecimento). DESLIGADO por padrao porque "
                         "contradiz medicao: no controle de 12 a AUC cai de "
                         "0,8056 para 0,7778 com ele, e so com ele da 0,6944 "
                         "-- pior que nao ter canal. Atividade humana nao "
                         "pedida esta associada a TRATAR (amitriptilina, "
                         "0,910)")
    ap.add_argument("--sem-antialvo-nao-humano", action="store_true",
                    help="tira do canal negativo o lado NAO humano, deixando "
                         "so o que --com-antialvo-humano puser. Serve para "
                         "medir uma parte sem a outra; com as duas desligadas "
                         "o canal fica vazio e p_negativo sai indeterminado")
    ap.add_argument("--corte-faixa", type=float, default=CORTE_FAIXA,
                    metavar="P",
                    help=f"piso de probabilidade para uma previsao QUALIFICAR "
                         f"a faixa prevista (padrao {CORTE_FAIXA}: toda "
                         "previsao publicada qualifica). Nao filtra a saida: a "
                         "previsao abaixo do piso continua publicada em "
                         "p_afirmativo, com o alvo que a produziu, e so deixa "
                         "de ORDENAR. Antes nao existia e quem decidia a faixa "
                         "era o --corte da ETAPA 1, de outra etapa e com outro "
                         "proposito (tamanho de arquivo). Acima de zero ele "
                         "invalida as duas AUC medidas do projeto, que foram "
                         "feitas com toda previsao qualificando")
    ap.add_argument("--minimo-treino", type=_inteiro_positivo,
                    default=MINIMO_TREINO, metavar="N",
                    help=f"alvo com menos de N moleculas ativas nao entra no "
                         f"canal negativo (padrao {MINIMO_TREINO}). Requisito "
                         "1: esparso e ausencia de evidencia, nao evidencia de "
                         "atividade")
    ap.add_argument("--lote", type=_inteiro_positivo, default=LOTE,
                    metavar="N",
                    help=f"compostos por lote no forward (padrao {LOTE}). A "
                         "matriz completa seriam 3,3 GB; so o agregado por "
                         "composto e guardado")
    ap.add_argument("--gpu", action="store_true",
                    help="roda o PP4CKD na GPU. O padrao e CPU porque a GPU "
                         "nao reproduz -- medido na etapa 2: 36 de 312 colunas "
                         "diferem entre duas execucoes de GPU, e 0 de 312 na CPU")
    ap.add_argument("--manifesto", metavar="JSON",
                    help="MODO DE REPETICAO: manifesto.json de uma execucao "
                         "anterior. RECUSA rodar se um MD5 de entrada, a "
                         "versao do RDKit ou do PP4CKD, ou um parametro que "
                         "muda a saida diferirem do registrado. O manifesto "
                         f"novo sai como {NOME_MANIFESTO_REPETICAO} e nunca "
                         "sobrescreve o original")
    ap.add_argument("--referencias-de-alvo", metavar="TSV",
                    help="TSV com os ativos ja conhecidos de cada alvo "
                         "(dados/referencias_alvo.tsv). Habilita a zona de "
                         "confiabilidade: na faixa prevista, previsao longe "
                         "do conhecido ordena abaixo de previsao perto, "
                         "porque foi la que o modelo mediu habilidade "
                         "(AUROC 0,682 contra 0,499). Sem isto a zona fica "
                         "'indeterminado' e a ordem nao muda -- nunca "
                         "'confiavel' por omissao")
    ap.add_argument("--sem-canal-negativo", action="store_true",
                    help="desliga o canal negativo; a faixa prevista ordena "
                         "pelo p sozinho. Medido, o canal leva a AUC de 0,750 "
                         "para 0,806 no controle de 12 -- mas n = 12 e os seis "
                         "causadores sao todos antibioticos, entao a regra e "
                         "desligavel de proposito")
    return ap.parse_args(argv)


def _erro_de_checkpoint(checkpoint, manifesto_etapa1) -> str | None:
    """Mensagem quando o checkpoint nao e o que a etapa 1 usou, ou None.

    `p_afirmativo` vem de `evidencias.tsv`, publicado pela etapa 1; o
    `p_negativo` vem do forward desta etapa. Se sairem de checkpoints
    diferentes, a multiplicacao combina dois modelos num numero so, e a ordem
    passa a depender de qual par de arquivos estava em disco."""
    if not (checkpoint and manifesto_etapa1):
        return None
    # A existencia do checkpoint e conferida AQUI, e nao na varredura geral de
    # arquivos, porque so este guarda precisa ler o arquivo. Sem o guarda, quem
    # reporta um checkpoint ausente e o carregador, com a mensagem dele.
    if not Path(checkpoint).is_file():
        return f"--checkpoint: arquivo nao encontrado: {checkpoint}"
    try:
        registrado = (ler_manifesto(manifesto_etapa1)
                      .get("versoes", {}).get("checkpoint_md5"))
    except (OSError, ValueError) as e:
        return f"--manifesto-etapa1 nao pode ser lido: {e}"
    if not registrado:
        return ("--manifesto-etapa1 nao registra `checkpoint_md5`; so "
                "manifestos de execucoes que usaram os pesos podem servir de "
                "referencia para o canal negativo")
    atual = procedencia.md5(str(checkpoint))
    if atual != registrado:
        return ("o --checkpoint nao e o que a etapa 1 usou: md5 atual "
                f"{atual}, md5 registrado {registrado}. Os dois lados de "
                "`p x (1 - p_negativo)` tem de vir do mesmo modelo")
    return None


def _validar(args) -> str | None:
    """Mensagem de erro, ou None. Roda ANTES de abrir qualquer saida."""
    quer_canal = bool(args.checkpoint) and not args.sem_canal_negativo
    if quer_canal and not args.ligantes:
        return ("--checkpoint pede o canal negativo, que precisa do SMILES: "
                "informe --ligantes (o evidencias.tsv nao traz essa coluna)")
    if quer_canal and not args.rotulos:
        return "--checkpoint sem --rotulos: nao se sabe quais alvos existem"
    if quer_canal and not args.manifesto_etapa1:
        return ("--checkpoint sem --manifesto-etapa1: sem ele nao ha como "
                "conferir que `p_afirmativo` (da etapa 1) e `p_negativo` "
                "(desta etapa) vem do MESMO modelo, e a ordem passaria a "
                "depender de quais arquivos estavam em disco")
    erro = _erro_de_checkpoint(args.checkpoint, args.manifesto_etapa1)
    if erro:
        return erro
    for rotulo, caminho in (("--evidencias", args.evidencias),
                            ("--portao", args.portao),
                            ("--ligantes", args.ligantes),
                            ("--rotulos", args.rotulos),
                            ("--manifesto-etapa1", args.manifesto_etapa1),
                            ("--manifesto", args.manifesto),
                            ("--alvos", args.alvos),
                            ("--pdb", args.pdb)):
        if caminho and not Path(caminho).is_file():
            return f"{rotulo}: arquivo nao encontrado: {caminho}"
    destino = Path(args.saida)
    if destino.exists() and not destino.is_dir():
        return (f"--saida tem de ser um diretorio; {args.saida} e um arquivo "
                "que existe")
    # Por NOME de saida, e nao por diretorio: o manifesto da etapa 1 chama-se
    # `manifesto.json`, que e exatamente um dos arquivos que esta etapa publica,
    # e ele e a chave de repeticao DELA.
    publicados = {(destino / n).resolve()
                  for n in (NOME_RANKING, NOME_NAO_RANQUEADOS,
                            NOME_MANIFESTO_REPETICAO if args.manifesto
                            else NOME_MANIFESTO)}
    for rotulo, caminho in (("--evidencias", args.evidencias),
                            ("--portao", args.portao),
                            ("--alvos", args.alvos),
                            ("--pdb", args.pdb),
                            ("--ligantes", args.ligantes),
                            ("--manifesto-etapa1", args.manifesto_etapa1),
                            ("--manifesto", args.manifesto)):
        if caminho and Path(caminho).resolve() in publicados:
            return (f"{rotulo} aponta para um arquivo que esta execucao "
                    f"publicaria ({Path(caminho).name}); a entrada seria "
                    "sobrescrita")
    return None


def _por_composto(caminho, limite=None):
    """({inchikey: (nome, [linhas])}, linhas descartadas).

    A contagem de descartadas e devolvida, nao impressa: descartar linha em
    silencio com codigo 0 e o defeito que o codigo 3 existe para evitar --
    automacao nao le `stderr`."""
    compostos: dict[str, tuple[str, list[dict]]] = {}
    descartadas = 0
    for linha in ler_tsv(caminho):
        chave_composto = (linha.get("ligante_inchikey_parental") or "").strip()
        nome = (linha.get("ligante") or "").strip()
        if not chave_composto:
            # Sem a forma parental nao ha chave de juncao: a linha nao tem a
            # quem pertencer.
            descartadas += 1
            continue
        if chave_composto not in compostos:
            if limite is not None and len(compostos) >= limite:
                continue
            compostos[chave_composto] = (nome, [])
        compostos[chave_composto][1].append(linha)
    return compostos, descartadas


def _portao(caminho):
    """{inchikey: (aprovado, motivos)} de `portao.tsv`, ou None sem o arquivo."""
    if not caminho:
        return None
    por_composto = {}
    for linha in ler_tsv(caminho):
        chave_composto = (linha.get("ligante_inchikey_parental") or "").strip()
        if chave_composto:
            por_composto[chave_composto] = (
                (linha.get("aprovado") or "").strip(),
                (linha.get("motivos") or "").strip())
    return por_composto


def _versao_do_torch(args) -> str | None:
    """A versao do torch, ou None quando esta execucao nao usa o modelo.

    Ela muda o forward, logo muda a saida, e `versoes_do_ambiente()` registra
    so python e rdkit. Importada aqui dentro para que quem roda com
    `--sem-canal-negativo` nao pague o import."""
    if args.sem_canal_negativo or not args.checkpoint:
        return None
    try:
        import torch
        return torch.__version__
    except ImportError:
        return None


def _erro_de_largura(saidas_do_checkpoint: int, n_rotulos: int) -> str | None:
    """Mensagem quando a largura do checkpoint nao e o numero de rotulos.

    A coluna *i* de um nao e o alvo *i* do outro: pontuar assim atribuiria a
    probabilidade de um alvo ao nome de outro, e o canal negativo mascararia
    as colunas erradas. A etapa 1 ja aplica este guarda
    (`predito.py`); o tarball do Zenodo esta truncado na origem, entao o par
    divergente e o caso ESPERADO, nao a excecao."""
    if saidas_do_checkpoint == n_rotulos:
        return None
    return (f"o --checkpoint tem {saidas_do_checkpoint} saidas e os --rotulos "
            f"tem {n_rotulos} alvos: a coluna i de um nao e o alvo i do outro. "
            "Troque os dois juntos")


def _parametros(args, canal_negativo, dispositivo) -> dict:
    """Os parametros que mudam o CONTEUDO da saida. Caminhos de saida nao
    entram: repetir para outra pasta e repetir."""
    p = {"canal_negativo": canal_negativo,
         "dispositivo": dispositivo,
         "alvos": bool(args.alvos),
         "pdb": bool(args.pdb),
         "minimo_treino": args.minimo_treino,
         "lote": args.lote,
         "limite": args.limite,
         "portao": bool(args.portao),
         "corte_faixa": args.corte_faixa,
         "antialvo_nao_humano": not args.sem_antialvo_nao_humano,
         "antialvo_humano": args.com_antialvo_humano,
         "zona_dominio": bool(args.referencias_de_alvo)}
    if args.referencias_de_alvo:
        # Os limites entram no manifesto porque MUDAM a ordem da saida.
        p["dominio"] = dominio.parametros()
    return p


VEREDITO_REPROVADO = "reprovado_no_portao"


def _aplicar_veredito_do_portao(resultado: dict, aprovado: str,
                                motivos: str) -> None:
    """O portao SOBREPOE o veredito de evidencia, no lugar.

    O portao so reprova por duas coisas: SMILES que o RDKit nao le e alerta
    forte de bula. As duas dizem "nao aplique", logo elas mandam, por forte
    que seja a evidencia -- o ciprofloxacino com `pchembl` alto continua sendo
    um composto que CAUSA a condicao.

    A evidencia nao desaparece: `pchembl` e `p_afirmativo` continuam na linha.
    O que muda e so o veredito, e o motivo preserva o criterio que decidiu --
    "nada desaparece em silencio" vale aqui tambem.
    """
    if aprovado != "nao":
        return
    resultado["veredito"] = VEREDITO_REPROVADO
    resultado["veredito_motivo"] = (f"reprovado no portao ({motivos})"
                                    if motivos else "reprovado no portao")


def _motivo_do_portao(aprovado: str, motivos: str) -> list[str]:
    """O motivo da reprovacao do portao, ou lista vazia.

    Uma funcao, e nao duas escritas no lugar, porque o motivo nao pode depender
    do CAMINHO pelo qual o composto saiu: quem nao tem evidencia e foi
    reprovado tem de dizer as duas coisas, igual a quem tem evidencia em alvo
    nao afirmativo."""
    if aprovado != "nao":
        return []
    return [f"reprovado no portao ({motivos})" if motivos
            else "reprovado no portao"]


def _recusar(problemas: list[str]) -> None:
    print("[ERRO] a repeticao foi recusada; nada foi escrito:",
          file=sys.stderr)
    for problema in problemas:
        print(f"  - {problema}", file=sys.stderr)


def _abrir_modelo(args) -> Modelo | None:
    """O PP4CKD, ou None quando esta execucao nao tem canal negativo.

    O import de `torch` fica aqui dentro: uma execucao com
    `--sem-canal-negativo` nao paga por ele, e os testes substituem esta
    funcao em vez de montar um checkpoint de 27 MB."""
    if args.sem_canal_negativo or not args.checkpoint:
        return None
    import torch

    from mods.modelo import carregar_modelo, carregar_rotulos

    rotulos = carregar_rotulos(args.rotulos)
    dispositivo = "cuda" if args.gpu else "cpu"
    rede, cfg, dispositivo, nome = carregar_modelo(
        None, "ECFP4", dispositivo, checkpoint=args.checkpoint)
    saidas = next((m.out_features for m in reversed(list(rede.modules()))
                   if hasattr(m, "out_features")), len(rotulos))
    erro = _erro_de_largura(saidas, len(rotulos))
    if erro:
        raise ValueError(erro)

    def prever(fingerprints):
        import numpy as np
        lote = torch.tensor(np.array(fingerprints), dtype=torch.float32)
        with torch.no_grad():
            return torch.sigmoid(rede(lote.to(dispositivo))).cpu().numpy()

    return Modelo(rotulos=rotulos, cfg=cfg, dispositivo=dispositivo,
                  prever=prever, checkpoint=nome)


def _ligantes_de_entrada(caminho) -> dict[str, tuple[str, str]]:
    """{inchikey parental: (nome, smiles)} de `ligantes.tsv`.

    Serve a dois propositos: o SMILES alimenta o canal negativo, e a lista de
    chaves e a unica forma de saber quem a etapa 1 conhecia e `evidencias.tsv`
    nao menciona.

    A chave vem da COLUNA quando ela existe, e e DERIVADA do SMILES quando
    nao -- a etapa 1 exige so `nome` e `smiles` e deriva o resto, e uma
    entrada que ela aceita nao pode degradar aqui. Degradava em silencio:
    sem a coluna o mapa saia vazio, `lista.tsv` perdia quem nao tem linha de
    evidencia, a coluna `smiles` saia vazia e o canal negativo ficava
    indeterminado em todos -- relatado como "composto(s) sem fingerprint",
    que culpa o RDKit por SMILES que ele le.

    A coluna PREVALECE sobre a derivacao, e nao o contrario: `evidencias.tsv`
    foi escrito com a chave que a etapa 1 gravou, e recalcular por cima
    descasaria o join se as duas execucoes tiverem RDKit de versoes
    diferentes. Derivar e o caminho de falta."""
    if not caminho:
        return {}
    por_composto: dict[str, tuple[str, str]] = {}
    for linha in ler_tsv(caminho):
        smiles_da_linha = (linha.get("smiles") or "").strip()
        chave_composto = (linha.get("inchikey_parental")
                          or linha.get("ligante_inchikey_parental") or "").strip()
        if not chave_composto and smiles_da_linha:
            # O MESMO caminho da etapa 1 (`entrada.ler_ligantes`): molecula ->
            # forma parental -> InChIKey. SMILES ilegivel nao gera chave, e a
            # linha fica fora -- chave vazia colidiria com toda outra ilegivel.
            chave_composto = inchikey_de(forma_parental(molecula(smiles_da_linha)))
        if chave_composto and chave_composto not in por_composto:
            por_composto[chave_composto] = (
                (linha.get("nome") or linha.get("ligante") or "").strip(),
                (linha.get("smiles") or "").strip())
    return por_composto


def _alvos_afirmativos(args) -> tuple[set[str], set[str]]:
    """(IDs, nomes) dos alvos AFIRMATIVOS desta execucao.

    Lidos da LISTA DECLARADA -- `--alvos` quando ha, e o `evidencias.tsv`
    INTEIRO, sem o corte de `--limite`.

    Antes isto saia do conjunto de compostos ja truncado, e o efeito era a
    inversao que o requisito 2 proibe: o alvo que o usuario PEDIU virava
    antialvo assim que nenhum composto incluido tivesse linha nele, e a
    atividade no alvo pretendido passava a penalizar o composto. O
    `evidencias.tsv` tambem ja vem filtrado pelo `--corte` da etapa 1, entao
    deduzir a declaracao do subproduto nunca foi seguro.
    """
    afirmativas = set(ORIGENS_DO_USUARIO) | set(ORIGENS_DE_ENRIQUECIMENTO)
    ids: set[str] = set()
    nomes: set[str] = set()

    def juntar(linha, coluna_origem):
        if (linha.get(coluna_origem) or "").strip() not in afirmativas:
            return
        id_alvo = (linha.get("alvo_chembl_id") or "").strip().upper()
        if id_alvo:
            ids.add(id_alvo)
        nome = (linha.get("alvo") or "").strip().casefold()
        if nome:
            nomes.add(nome)

    if args.alvos:
        for linha in ler_tsv(args.alvos):
            # A lista enriquecida chama a coluna `origem`; a de evidencias,
            # `origem_alvo`. Aceitar as duas e o que `entrada.py` ja faz.
            juntar(linha, "origem" if "origem" in linha else "origem_alvo")
    for linha in ler_tsv(args.evidencias):
        juntar(linha, "origem_alvo")
    return ids, nomes


def _indices_afirmativos(ids: set[str], nomes: set[str], rotulos) -> list[int]:
    """Indices, no modelo, dos alvos afirmativos."""
    indices = []
    for i, r in enumerate(rotulos):
        if (r.get("chembl_id") or "").strip().upper() in ids:
            indices.append(i)
        elif (r.get("nome") or "").strip().casefold() in nomes:
            indices.append(i)
    return indices


def _canal_por_composto(modelo, compostos, smiles_por_composto,
                        afirmativos: list[int], minimo_treino: int, lote: int,
                        *, com_nao_humano: bool = True,
                        com_humano: bool = False):
    """{inchikey: (p_negativo ou None, nome do alvo)}.

    So o agregado por composto e guardado: a matriz inteira seriam
    108.935 x 7.676 (~3,3 GB em float32), e ela nao e necessaria."""
    from mods.modelo import fingerprint_de

    # Os organismos DECLARADOS saem dos proprios rotulos dos alvos
    # afirmativos: e a fonte que o canal ja usa para ler organismo, e nao
    # exige abrir outro arquivo. Alvo fora do modelo nao precisa de protecao
    # -- ele nao tem coluna no forward, logo nao pode estar no canal.
    #
    # A lista inclui os organismos dos alvos vindos do ENRIQUECIMENTO, e isso
    # nao muda nada: o enriquecimento e alvo-doenca humana, e o lado humano do
    # canal e decidido antes da guarda de especie.
    organismos = sorted({(modelo.rotulos[i].get("organismo") or "").strip()
                         for i in afirmativos})
    mascara = negativo.mascara(modelo.rotulos, afirmativos,
                               minimo_treino=minimo_treino,
                               organismos_declarados=organismos,
                               com_nao_humano=com_nao_humano,
                               com_humano=com_humano)
    resultado: dict[str, tuple[float | None, str]] = {}
    sem_fingerprint = 0
    pendentes: list[tuple[str, object]] = []

    def despachar():
        if not pendentes:
            return
        matriz = modelo.prever([fp for _, fp in pendentes])
        for (inchikey, _), linha in zip(pendentes, matriz):
            resultado[inchikey] = (
                negativo.agregar(linha, mascara),
                negativo.alvo_do_maximo(modelo.rotulos, linha, mascara))
        pendentes.clear()

    for inchikey in compostos:
        fp = fingerprint_de(smiles_por_composto.get(inchikey, ""), modelo.cfg)
        if fp is None:
            # Sem fingerprint nao ha forward. `indeterminado`, nunca zero:
            # zero afirmaria "nenhuma atividade indesejada". E conta como falha
            # de item: o canal foi PEDIDO e nao aconteceu para este composto.
            resultado[inchikey] = (None, "")
            sem_fingerprint += 1
            continue
        pendentes.append((inchikey, fp))
        if len(pendentes) >= lote:
            despachar()
    despachar()
    return resultado, sem_fingerprint


def _chaves_incompativeis(chaves_de_referencia: set, chaves_das_linhas: set) -> bool:
    """As duas tabelas estao indexadas por identidades que nao se cruzam?

    A zona de dominio e um JOIN entre `referencias_alvo.tsv` e as linhas
    previstas de `evidencias.tsv`, e desde que a identidade do alvo virou o
    UniProt as duas pontas tem de concordar sobre a chave. Quando nao
    concordam, o join nao levanta excecao: ele nao casa nada, toda zona sai
    `indeterminado`, `dominio.ordem` trata indeterminado como neutro e o
    ranking sai igual ao de antes da zona existir. O resultado parece uma
    execucao sem medida de dominio, que e um estado LEGITIMO -- e por isso
    nada reclama sozinho.

    O caso concreto: `evidencias.tsv` gerado antes da coluna `alvo_uniprot`
    existir, lido junto com um `referencias_alvo.tsv` que ja traz `uniprot`.
    Os dois arquivos sao versionados em lugares diferentes, logo o
    descasamento e esperavel.

    Vazio de qualquer lado NAO e incompatibilidade: sem referencia a zona nem
    e calculada, e sem linha prevista nao ha nada a casar.
    """
    if not chaves_de_referencia or not chaves_das_linhas:
        return False
    return not (chaves_de_referencia & chaves_das_linhas)


def _analise_por_composto(compostos, smiles_por_composto, referencias):
    """{inchikey: {chave do alvo: analise}}, onde a analise traz a `zona` E o
    lado do ligante (`sim_top5`, vizinho mais proximo, a forca dele). A chave
    e a de `dominio._ler_referencias`: UniProt quando havia, ID quando nao.

    Um passe so: a zona e o vizinho saem do MESMO `sim_top5`, e calcular duas
    vezes 18 mil similaridades por composto para depois poder discordar de si
    mesmo seria o pior dos dois mundos.

    So para composto que TEM linha prevista: a faixa medida nao olha o
    dominio, e calcular a similaridade dela seria trabalho jogado fora --
    sao 18 mil referencias por composto.

    SMILES ilegivel nao vira zona nenhuma, logo o composto sai como
    `indeterminado` em `classificar`. Nunca `fora`: nao ler a molecula nao e
    afirmar que ela esta longe do conhecido.
    """
    from mods.ranque import dominio as dom

    gen = dom.gerador()
    zonas = {}
    sem_fingerprint = 0
    for inchikey, (_nome, linhas) in compostos.items():
        if not any((l.get("tipo_evidencia") or "").strip() == TIPO_PREDITO
                   for l in linhas):
            continue
        smiles = smiles_por_composto.get(inchikey, "")
        fp = dom.fingerprint(smiles, gen)
        if fp is None:
            sem_fingerprint += 1
            continue
        zonas[inchikey] = dom.analise_do_composto(
            fp, dom.tamanho_de(smiles), referencias)
    return zonas, sem_fingerprint


def _zonas(analises: dict, inchikey: str) -> dict:
    """{chave do alvo: zona} do composto, a projecao que ORDENA.

    Separada do mapa do vizinho porque e so ela que entra em `faixa.chave`:
    passar a analise inteira onde se espera a zona faria a ordem depender, em
    silencio, de campos que nao foram calibrados para ordenar."""
    return {alvo: a["zona"] for alvo, a in (analises.get(inchikey) or {}).items()}


def _associacao_por_alvo(caminho) -> dict:
    """{chave do alvo: {"escore", "sintoma"}} de `alvos_enriquecidos.tsv`.

    A etapa 1 ja calculava o `escore_associacao` do Open Targets -- o numero
    mais proximo da pergunta do usuario (este alvo esta ligado a esta doenca?)
    -- e nenhuma saida da etapa 3 o publicava: este arquivo era lido so para
    saber QUAIS alvos sao afirmativos.

    Cada alvo entra sob TODAS as chaves que a linha permite (ID do ChEMBL e
    nome+organismo; UniProt se o arquivo um dia tiver a coluna), porque a
    linha de evidencia pode trazer uma identidade mais especifica do que este
    arquivo tem. Quem procura e `faixa._chaves_do_alvo`, da mais especifica
    para a menos.

    Alvo associado a VARIAS doencas da lista guarda o MAIOR escore, com o
    sintoma dele: a media diluiria a associacao forte, e somar escores de
    doencas diferentes somaria grandezas que nao se somam -- o mesmo motivo do
    `max` das faixas.
    """
    por_alvo: dict = {}
    if not caminho:
        return por_alvo
    for linha in ler_tsv(caminho):
        texto = (linha.get("escore_associacao") or "").strip()
        try:
            escore = float(texto)
        except ValueError:
            continue
        if not math.isfinite(escore):
            continue
        achado = {"escore": texto, "sintoma": (linha.get("sintoma") or "").strip(),
                  "_n": escore}
        chaves = []
        uniprot = ((linha.get("alvo_uniprot") or linha.get("uniprot") or "")
                   .strip())
        if uniprot:
            chaves.append(("uniprot", uniprot))
        id_alvo = (linha.get("alvo_chembl_id") or "").strip()
        if id_alvo:
            chaves.append(("id", id_alvo))
        nome = (linha.get("alvo") or "").strip().casefold()
        if nome:
            chaves.append(("nome", nome,
                           (linha.get("organismo") or "").strip().casefold()))
        for chave_alvo in chaves:
            anterior = por_alvo.get(chave_alvo)
            if anterior is None or escore > anterior["_n"]:
                por_alvo[chave_alvo] = achado
    return por_alvo


def _rastro_por_alvo(caminho) -> dict:
    """{chave do alvo: {"via_origem", "alvo_semente"}} de `alvos_enriquecidos.tsv`.

    POR ONDE o alvo entrou. As duas colunas existiam nesse arquivo e nao
    atravessavam para o produto: quem lia `lista.tsv` via `alvo_procedencia =
    via` e `pchembl = 6,75` e tinha de abrir outro arquivo e casar a mao para
    saber de qual semente e por qual via do Reactome o alvo foi alcancado.

    Mesma indexacao de `_associacao_por_alvo` -- todas as chaves que a linha
    permite, da mais especifica para a menos -- porque a linha de evidencia
    pode trazer identidade mais especifica do que este arquivo tem, e o
    contrario tambem.

    Alvo sem via nem semente nao entra: alvo DECLARADO nao veio de via nenhuma,
    e uma chave a menos e uma leitura a menos.
    """
    por_alvo: dict = {}
    if not caminho:
        return por_alvo
    for linha in ler_tsv(caminho):
        via = (linha.get("via_origem") or "").strip()
        semente = (linha.get("alvo_semente") or "").strip()
        if not via and not semente:
            continue
        achado = {"via_origem": via, "alvo_semente": semente}
        uniprot = ((linha.get("alvo_uniprot") or linha.get("uniprot") or "")
                   .strip())
        if uniprot:
            por_alvo.setdefault(("uniprot", uniprot), achado)
        id_alvo = (linha.get("alvo_chembl_id") or "").strip()
        if id_alvo:
            por_alvo.setdefault(("id", id_alvo), achado)
        nome = (linha.get("alvo") or "").strip().casefold()
        if nome:
            por_alvo.setdefault(
                ("nome", nome, (linha.get("organismo") or "").strip().casefold()),
                achado)
    return por_alvo


def _veredito(portao, inchikey) -> tuple[str, str]:
    if portao is None:
        return esquema.PORTAO_NAO_CONSULTADO, ""
    if inchikey not in portao:
        return esquema.AUSENTE_DO_PORTAO, ""
    return portao[inchikey]


def _texto(valor) -> str:
    """Numero numa celula, sem zeros a direita inuteis.

    Delega a `evidencias.esquema.numero_para_celula`, que e a MESMA regra que a
    etapa 1 usa: seis digitos SIGNIFICATIVOS, e nao seis casas fixas. Duas
    formatacoes da mesma grandeza divergem na primeira vez que uma delas muda,
    e o mesmo `p` apareceria diferente em duas tabelas da mesma execucao."""
    return numero_para_celula(valor)


def main(argv=None) -> int:
    args = analisar(argv)
    erro = _validar(args)
    if erro:
        print(f"[ERRO] {erro}", file=sys.stderr)
        return SAIDA_ERRO

    try:
        compostos, linhas_descartadas = _por_composto(
            args.evidencias, args.limite)
        portao = _portao(args.portao)
    except (OSError, ValueError) as e:
        print(f"[ERRO] {e}", file=sys.stderr)
        return SAIDA_ERRO

    if not compostos:
        print("[ERRO] nenhum composto utilizavel em " + args.evidencias,
              file=sys.stderr)
        return SAIDA_SEM_ENTRADA

    versoes = procedencia.versoes_do_ambiente() | {
        "pipeline_commit": procedencia.commit_do_pipeline(),
        "evidencias_md5": procedencia.md5(args.evidencias),
        "portao_md5": procedencia.md5_ou_none(args.portao),
        "alvos_md5": procedencia.md5_ou_none(args.alvos),
        "pdb_md5": procedencia.md5_ou_none(args.pdb),
        "ligantes_md5": procedencia.md5_ou_none(args.ligantes),
        "rotulos_md5": procedencia.md5_ou_none(args.rotulos),
        "pp4ckd_md5": procedencia.md5_ou_none(args.checkpoint),
        "torch": _versao_do_torch(args)}

    anterior = None
    if args.manifesto:
        try:
            anterior = ler_manifesto(args.manifesto)
        except (OSError, ValueError) as e:
            print(f"[ERRO] --manifesto nao pode ser lido: {e}",
                  file=sys.stderr)
            return SAIDA_ERRO
        # `verificar_manifesto` so compara chaves PRESENTES no anterior, entao
        # um manifesto truncado ou editado a mao "repetiria" sem conferir nada.
        ausentes = hashes_de_entrada_ausentes(
            anterior, entradas=ENTRADAS_HASHEADAS, condicionais=CONDICIONAIS)
        if ausentes:
            _recusar([f"o manifesto nao registra {c}; ele nao pode servir de "
                      "referencia para a repeticao" for c in ausentes])
            return SAIDA_ERRO
        # Primeira passada: tudo o que NAO depende do modelo. Assim um MD5 que
        # mudou recusa antes de pagar o carregamento dos pesos -- a licao da
        # etapa 2, onde a validacao rodava depois de carregar dez modelos.
        problemas = verificar_manifesto(
            anterior, {"versoes": versoes,
                       "parametros": _parametros(args, None, None)},
            versoes=VERSOES_DA_REPETICAO,
            parametros=tuple(c for c in PARAMETROS_DA_REPETICAO
                             if c != "canal_negativo"))
        if problemas:
            _recusar(problemas)
            return SAIDA_ERRO

    try:
        modelo = (None if args.sem_canal_negativo or not args.checkpoint
                  else _abrir_modelo(args))
        if anterior is not None:
            problemas = verificar_manifesto(
                anterior,
                {"parametros": _parametros(args, modelo is not None, None)},
                versoes=(), parametros=("canal_negativo",))
            if problemas:
                _recusar(problemas)
                return SAIDA_ERRO
            antes = (anterior.get("parametros") or {}).get("dispositivo")
            agora = modelo.dispositivo if modelo else None
            if antes != agora:
                print(f"[AVISO] a execucao original rodou em {antes!r} e esta "
                      f"roda em {agora!r}: a igualdade bit a bit nao e "
                      "prometida entre dispositivos", file=sys.stderr)
        ligantes_de_entrada = _ligantes_de_entrada(args.ligantes)
        # O SMILES publicado sai de `ligantes.tsv`, que e a entrada do
        # usuario, e nao de `evidencias.tsv`: a etapa 1 escreve uma linha por
        # EVIDENCIA, e o mesmo composto apareceria com o SMILES repetido em
        # cada uma. Sem `--ligantes` o mapa fica vazio e a coluna sai vazia --
        # inventar o SMILES seria pior que nao te-lo.
        smiles_por_inchikey = {k: smiles
                               for k, (_, smiles) in ligantes_de_entrada.items()}
        canal = {}
        # `analises` traz, por composto e por alvo, a zona E o lado do
        # ligante. As duas projecoes que `classificar` recebe saem dela, do
        # mesmo `sim_top5`.
        analises = {}
        sem_fingerprint = 0
        sem_fingerprint_dominio = 0
        if args.referencias_de_alvo:
            # Leitura DETALHADA: o vizinho mais proximo precisa ser NOMEADO, e
            # a forca dele (`pchembl`) sai da mesma linha do arquivo. A
            # projecao de SMILES continua existindo para o eixo de dominio.
            por_alvo = dominio.carregar_referencias_detalhadas(
                args.referencias_de_alvo)
            referencias = dominio.preparar_referencias(por_alvo)
            analises, sem_fingerprint_dominio = _analise_por_composto(
                compostos,
                {k: smiles for k, (_, smiles) in ligantes_de_entrada.items()},
                referencias)
            # Ver `_chaves_incompativeis`: o descasamento de chave nao levanta
            # excecao, so apaga a zona em silencio. Entao ele e dito aqui.
            chaves_das_linhas = {
                ((l.get("alvo_uniprot") or "").strip()
                 or (l.get("alvo_chembl_id") or "").strip())
                for _, linhas in compostos.values() for l in linhas
                if (l.get("tipo_evidencia") or "").strip() == TIPO_PREDITO}
            chaves_das_linhas.discard("")
            if _chaves_incompativeis(set(por_alvo), chaves_das_linhas):
                print(
                    "[AVISO] a zona de dominio nao casou NENHUM alvo: "
                    f"{args.referencias_de_alvo} esta indexado por "
                    f"{sorted(por_alvo)[:3]}... e as linhas previstas de "
                    f"evidencias.tsv por {sorted(chaves_das_linhas)[:3]}.... "
                    "Toda zona sai 'indeterminado' e o ranking fica igual ao "
                    "de uma execucao sem --referencias-de-alvo. A coluna "
                    "alvo_uniprot das linhas previstas esta vazia; as duas "
                    "causas sao a etapa 1 rodada com --sem-rede (o UniProt "
                    "exige rede) e alvo declarado por nome sem ID. Regere a "
                    "etapa 1 com rede, ou indexe as referencias pelo ID do "
                    "ChEMBL.",
                    file=sys.stderr)
        if modelo is not None:
            ids, nomes = _alvos_afirmativos(args)
            canal, sem_fingerprint = _canal_por_composto(
                modelo, compostos,
                {k: smiles for k, (_, smiles) in ligantes_de_entrada.items()},
                _indices_afirmativos(ids, nomes, modelo.rotulos),
                args.minimo_treino, args.lote,
                com_nao_humano=not args.sem_antialvo_nao_humano,
                com_humano=args.com_antialvo_humano)
    except (OSError, ValueError, RuntimeError) as e:
        print(f"[ERRO] {e}", file=sys.stderr)
        return SAIDA_ERRO

    try:
        associacao = _associacao_por_alvo(args.alvos)
        rastro = _rastro_por_alvo(args.alvos)
        # So LEITURA de arquivo: o PDB vem do cache que `mods/coletar_pdb.py`
        # gravou, e nunca da rede. Esta etapa nao consulta servico nenhum, e e
        # isso que faz `procedencia_do_ranking` poder ser fixa.
        pdb_por_uniprot = {k: v["pdb"] for k, v in
                           mod_pdb.ler_cache(args.pdb).items()} if args.pdb \
            else {}
    except (OSError, ValueError) as e:
        print(f"[ERRO] {e}", file=sys.stderr)
        return SAIDA_ERRO

    ranqueados = []
    fora = []
    # `todos` alimenta `lista.tsv`, o produto. Ele acumula TODO composto, com o
    # mesmo `resultado` que `ranqueados` usa -- o mesmo objeto, nao uma copia --
    # para que as duas saidas nao possam divergir.
    todos = []
    # Ligante que a etapa 1 conhece e `evidencias.tsv` nao menciona: a etapa 1
    # so escreve LINHAS DE EVIDENCIA, entao quem nao tem evidencia alguma nao
    # aparece la. Sem isto ele sumia -- nem ranqueado nem listado --, que e o
    # caso mais extremo de faixa 3. Sem `--ligantes` nao ha como sabe-lo, e
    # inventar a contagem seria pior que nao te-la.
    for inchikey, (nome_de_entrada, _) in ligantes_de_entrada.items():
        if inchikey in compostos:
            continue
        aprovado, motivos = _veredito(portao, inchikey)
        fora.append({"ligante": nome_de_entrada,
                     "ligante_inchikey_parental": inchikey,
                     "motivo": "; ".join(
                         _motivo_do_portao(aprovado, motivos)
                         + ["sem evidencia na etapa 1"]),
                     "faixa": "3", "portao_aprovado": aprovado,
                     "portao_motivos": motivos,
                     "procedencia": procedencia_do_ranking()})
        # Para `lista.tsv`: sem nenhuma linha de evidencia, a faixa e o
        # veredito saem de `classificar` sobre a lista VAZIA, e nao de
        # literais escritos aqui -- uma segunda definicao de "faixa 3"
        # divergiria da primeira no dia em que uma delas mudasse.
        resultado = classificar([], p_negativo=None,
                                associacao_por_alvo=associacao,
                                rastro_por_alvo=rastro,
                                corte_faixa=args.corte_faixa)
        _aplicar_veredito_do_portao(resultado, aprovado, motivos)
        todos.append((chave(resultado, inchikey), nome_de_entrada, inchikey,
                      resultado, aprovado, motivos, None, ""))

    for inchikey, (nome, linhas) in compostos.items():
        p_negativo, alvo_negativo = canal.get(inchikey, (None, ""))
        resultado = classificar(linhas, p_negativo=p_negativo,
                                zona_por_alvo=_zonas(analises, inchikey),
                                associacao_por_alvo=associacao,
                                vizinho_por_alvo=analises.get(inchikey),
                                rastro_por_alvo=rastro,
                                corte_faixa=args.corte_faixa)
        aprovado, motivos = _veredito(portao, inchikey)
        _aplicar_veredito_do_portao(resultado, aprovado, motivos)
        todos.append((chave(resultado, inchikey), nome, inchikey, resultado,
                      aprovado, motivos, p_negativo, alvo_negativo))
        motivos_de_fora = _motivo_do_portao(aprovado, motivos)
        if resultado["faixa"] == "3":
            motivos_de_fora.append(esquema.MOTIVO_FAIXA_3)
        if motivos_de_fora:
            fora.append({"ligante": nome,
                         "ligante_inchikey_parental": inchikey,
                         "motivo": "; ".join(motivos_de_fora),
                         "faixa": resultado["faixa"],
                         "portao_aprovado": aprovado,
                         "portao_motivos": motivos,
                         "procedencia": procedencia_do_ranking()})
            continue
        ranqueados.append((chave(resultado, inchikey), nome, inchikey,
                           resultado, aprovado, motivos,
                           p_negativo, alvo_negativo))

    ranqueados.sort(key=lambda item: item[0])
    todos.sort(key=lambda item: item[0])

    destino = Path(args.saida)
    try:
        destino.mkdir(parents=True, exist_ok=True)
    except OSError as e:
        # Codigo 2, nao 1: 1 significa "nenhuma entrada utilizavel", e uma
        # automacao leria a causa errada.
        print(f"[ERRO] --saida nao pode ser criada: {e}", file=sys.stderr)
        return SAIDA_ERRO
    parcial = bool(linhas_descartadas or sem_fingerprint)
    nome_do_manifesto = (NOME_MANIFESTO_REPETICAO if args.manifesto
                         else NOME_MANIFESTO)
    caminhos = {nome: destino / nome
                for nome in (NOME_RANKING, NOME_LISTA, NOME_NAO_RANQUEADOS,
                             nome_do_manifesto)}
    temporarios = {nome: atomico.temporario(c) for nome, c in caminhos.items()}
    try:
        def _linha(posicao, nome, inchikey, resultado, aprovado, motivos,
                   p_negativo, alvo_negativo) -> dict:
            """A linha publicada, num lugar so.

            `ranking.tsv` e `lista.tsv` tem as mesmas colunas e a mesma
            semantica; duas montagens separadas divergiriam na primeira coluna
            nova que entrasse em uma e nao na outra."""
            return {
                    "posicao": posicao, "ligante": nome,
                    "smiles": smiles_por_inchikey.get(inchikey, ""),
                    "ligante_inchikey_parental": inchikey,
                    "alvo_uniprot": resultado["alvo_uniprot"],
                    # O PDB descreve o alvo que DECIDIU a faixa, como
                    # `alvo_uniprot` e `alvo_procedencia`: ele e derivado do
                    # UniProt, logo quem quiser as estruturas do outro canal
                    # as procura no cache pelo UniProt daquele canal.
                    "alvo_pdb": mod_pdb.celula(
                        pdb_por_uniprot.get(resultado["alvo_uniprot"], [])),
                    "alvo_procedencia": resultado["alvo_procedencia"],
                    "alvo_escore_associacao":
                        resultado["alvo_escore_associacao"],
                    "alvo_via_origem": resultado["alvo_via_origem"],
                    "alvo_semente": resultado["alvo_semente"],
                    "faixa": resultado["faixa"],
                    "valor": _texto(resultado["valor"]),
                    "alvo": resultado["alvo"],
                    "veredito": resultado["veredito"],
                    "veredito_motivo": resultado["veredito_motivo"],
                    "alvo_medido": resultado["alvo_medido"],
                    "alvo_medido_uniprot": resultado["alvo_medido_uniprot"],
                    "alvo_medido_procedencia":
                        resultado["alvo_medido_procedencia"],
                    "alvo_medido_escore_associacao":
                        resultado["alvo_medido_escore_associacao"],
                    "alvo_medido_sintoma": resultado["alvo_medido_sintoma"],
                    "alvo_previsto": resultado["alvo_previsto"],
                    "alvo_previsto_uniprot": resultado["alvo_previsto_uniprot"],
                    "alvo_previsto_procedencia":
                        resultado["alvo_previsto_procedencia"],
                    "alvo_previsto_escore_associacao":
                        resultado["alvo_previsto_escore_associacao"],
                    "alvo_previsto_sintoma":
                        resultado["alvo_previsto_sintoma"],
                    "p_afirmativo": _texto(resultado["p_afirmativo"]),
                    "valor_previsto": _texto(resultado["valor_previsto"]),
                    "pchembl": _texto(resultado["pchembl"]),
                    "medida_pchembl_origem":
                        resultado["medida_pchembl_origem"],
                    "medida_agregacao": resultado["medida_agregacao"],
                    "medida_triagem_hts": resultado["medida_triagem_hts"],
                    "medida_pchembl_min":
                        _texto(resultado["medida_pchembl_min"]),
                    "medida_pchembl_q1": _texto(resultado["medida_pchembl_q1"]),
                    "medida_pchembl_q3": _texto(resultado["medida_pchembl_q3"]),
                    "medida_pchembl_max":
                        _texto(resultado["medida_pchembl_max"]),
                    "medida_n_comparaveis": resultado["medida_n_comparaveis"],
                    "medida_relacao": resultado["medida_relacao"],
                    "medida_relatada": resultado["medida_relatada"],
                    "medida_n_ensaios": resultado["medida_n_ensaios"],
                    "medida_documento": resultado["medida_documento"],
                    "medida_ano": resultado["medida_ano"],
                    "p_negativo": (INDETERMINADO if p_negativo is None
                                   else _texto(p_negativo)),
                    "alvo_negativo": alvo_negativo,
                    "medida_sem_pchembl": resultado["medida_sem_pchembl"],
                    "zona_dominio": resultado["zona_dominio"],
                    "previsto_auroc_da_zona":
                        _texto(resultado["previsto_auroc_da_zona"]),
                    "sim_top5": _texto(resultado["sim_top5"]),
                    "similar_mais_proximo": resultado["similar_mais_proximo"],
                    "similar_sim": _texto(resultado["similar_sim"]),
                    "similar_pchembl": _texto(resultado["similar_pchembl"]),
                    "portao_aprovado": aprovado, "portao_motivos": motivos,
                    "observacao": resultado["observacao"],
                    "procedencia": procedencia_do_ranking()}

        with EscritorTSV(temporarios[NOME_RANKING],
                         esquema.COLUNAS_RANKING) as esc:
            for posicao, registro in enumerate(ranqueados, start=1):
                esc.escrever(_linha(posicao, *registro[1:]))
        with EscritorTSV(temporarios[NOME_LISTA],
                         esquema.COLUNAS_LISTA) as esc:
            for posicao, registro in enumerate(todos, start=1):
                esc.escrever(_linha(posicao, *registro[1:]))
        with EscritorTSV(temporarios[NOME_NAO_RANQUEADOS],
                         esquema.COLUNAS_NAO_RANQUEADOS) as esc:
            for linha in fora:
                esc.escrever(linha)
        # Escrita direta no temporario: a publicacao atomica das tres saidas
        # juntas e feita abaixo, e `atomico.escrever_texto` faria um segundo
        # temporario para um arquivo que ainda nem e o destino.
        Path(temporarios[nome_do_manifesto]).write_text(texto_do_manifesto(
            parametros=_parametros(
                args, modelo is not None,
                modelo.dispositivo if modelo else None) | {
                    "execucao_parcial": parcial},
            versoes=versoes,
            contagens={"compostos": len(compostos),
                       "ranqueados": len(ranqueados),
                       "nao_ranqueados": len(fora),
                       # `na_lista` e a uniao dos dois: e o tamanho do produto,
                       # e bater com `ranqueados + nao_ranqueados` e o que
                       # prova que `lista.tsv` nao perdeu nem duplicou ninguem.
                       "na_lista": len(todos),
                       "linhas_sem_forma_parental": linhas_descartadas,
                       "sem_fingerprint": sem_fingerprint}), encoding="utf-8")
        # Confere TODOS os destinos antes de trocar QUALQUER um: um
        # travamento no meio do laco deixaria tabela sem manifesto.
        atomico.conferir_publicavel(
            [caminhos[nome] for nome in temporarios])
        for nome, tmp in temporarios.items():
            atomico.publicar(tmp, caminhos[nome])
    except BaseException:
        for tmp in temporarios.values():
            Path(tmp).unlink(missing_ok=True)
        raise

    print(f"\n{len(compostos)} composto(s): {len(ranqueados)} ranqueado(s), "
          f"{len(fora)} fora.")
    if parcial:
        # Codigo 3 e nao 0: automacao nao le `stderr`, e uma execucao que
        # perdeu linhas era indistinguivel de uma completa.
        print(f"[AVISO] execucao PARCIAL: {linhas_descartadas} linha(s) sem "
              f"forma parental, {sem_fingerprint} composto(s) sem fingerprint "
              "(canal negativo indeterminado neles)", file=sys.stderr)
    print(f"Saidas em {destino}")
    return SAIDA_PARCIAL if parcial else SAIDA_OK


def procedencia_do_ranking() -> str:
    """Quem produziu a linha. Fixo: esta etapa nao consulta servico nenhum --
    ela ordena o que a etapa 1 mediu e previu."""
    return "etapa3/ranquear.py"


if __name__ == "__main__":
    sys.exit(main())
