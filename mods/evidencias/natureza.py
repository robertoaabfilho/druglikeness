# -*- coding: utf-8 -*-
"""
natureza.py

InChIKey -> natural ou nao natural, com cache em arquivo proprio.

Por que a coluna existe
-----------------------
A lista de ligantes e do USUARIO e pode ser toda natural, toda sintetica ou
mista. Nada no pipeline sabia disso, e o projeto ja errou duas vezes por supor
o acervo inteiro natural -- o enquadramento de "produto natural age em uM" era
espinha de afirmacoes que nao se sustentaram. A coluna responde a pergunta por
COMPOSTO, em vez de supor pelo acervo.

A FONTE ESTA REJEITADA (medido em 2026-11-29)
---------------------------------------------
NAO use este modulo com a flag `natural_product` do ChEMBL. Medido em 29
farmacos de esqueleto inequivocamente sintetico (nem produto natural nem
derivado), 23 -- 79% -- voltam com `natural_product = 1`: ibuprofeno,
naproxeno, diclofenaco, omeprazol, sertralina, diazepam, clorpromazina,
losartana, anlodipino, sildenafila, fenitoina, carbamazepina, cetamina,
propofol, sulfametoxazol, imatinibe, lamotrigina, aripiprazol, ranitidina,
furosemida, hidroclorotiazida, clopidogrel e olanzapina. So 6 vieram com 0
(gefitinibe, atorvastatina, fluoxetina, haloperidol, celecoxibe,
ciprofloxacino).

A flag nao separa natural de sintetico, e a consequencia e que o 87% de
`natural` medido na base de validacao NAO e sinal: uma flag que marca 79% dos
sinteticos produziria ~87% em qualquer acervo.

O erro de metodo foi escolher a fonte citando UM caso favoravel (o gefitinibe
vem 0) e so medir depois. O mesmo defeito que levou a rejeitar o LOTUS existe
aqui, maior -- e a rejeicao do LOTUS continua valendo pelo gefitinibe/
Streptomyces, que e artefato daquela base, nao por este numero.

O esqueleto do modulo (cache proprio, tokens que nao fingem, conferencia do
InChIKey devolvido, gravacao retomavel) nao depende da fonte e serve a
qualquer outra. Falta a fonte.

Por que a flag CURADA do ChEMBL, e nao ocorrencia em taxon
----------------------------------------------------------
LOTUS/Wikidata da a ocorrencia em organismo (P703), que parece a fonte natural
obvia. Medido em 2026-11-29: o gefitinibe, sintetico puro, aparece com 2 taxons
(Streptomyces), e a aspirina com 1 (liquorice) -- enquanto cafeina tem 72 e
nicotina 90. Rotular por "tem taxon" marcaria sintetico como natural, e cortar
no numero de taxons exigiria uma constante que o dado nao calibra. A flag do
ChEMBL e curada e diz 0 para o gefitinibe.

O preco disso e a cobertura: acervo vindo de COCONUT/LOTUS cai em grande parte
fora do ChEMBL. Esse caso tem token PROPRIO, e nao e confundido com sintetico.

O vocabulario nao finge
-----------------------
`natural`                -- o ChEMBL AFIRMA que e produto natural.
`nao_natural`            -- o ChEMBL tem a molecula e NAO a marca.
`indeterminado_no_chembl`-- molecula presente, flag nao decidida (o -1).
`fora_do_chembl`         -- InChIKey que o ChEMBL nao tem: ausencia de
                            RESPOSTA, nao resposta negativa.
Celula VAZIA             -- nunca consultado (fase 3 sem `--natureza`).

Sem essa separacao, `nao_natural` absorveria tres estados, e o mais comum
deles -- fora do ChEMBL -- e justamente o do acervo natural do usuario.

Por que o cache e um arquivo proprio
------------------------------------
O mesmo motivo de `pdb.py`: o cache de `cache.py` invalida por pasta de versao,
e aqui o que envelhece e a curadoria de uma molecula, nao a consulta de um
alvo. Cada linha guarda a data. A resposta do ChEMBL nao traz a release no
cabecalho -- ao contrario do `x-uniprot-release` --, logo so a data fica; o
vies do envelhecimento e conhecido e assimetrico: a curadoria de produto
natural quase so CRESCE, logo cache velho subestima `natural`.

Linha presente com qualquer token e resposta; chave AUSENTE do arquivo e que
significa "nunca perguntado". Falha de rede NAO entra no cache: gravar
`nao_natural` sobre composto que nao foi lido afirmaria o que ninguem disse.
"""

from pathlib import Path
from typing import Callable
from urllib.parse import quote

from mods.evidencias.atomico import escrever_texto
from mods.evidencias.esquema import escapar
from mods.portao.esquema import ler_tsv

URL = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json"
       "?molecule_structures__standard_inchi_key={chave}"
       "&only=molecule_chembl_id,natural_product,molecule_structures"
       "&limit=20")

NATURAL = "natural"
NAO_NATURAL = "nao_natural"
INDETERMINADO = "indeterminado_no_chembl"
FORA_DO_CHEMBL = "fora_do_chembl"

COLUNAS_CACHE = ["inchikey", "natureza", "chembl_id", "consultado_em"]


def _obter_requests(url: str) -> dict:
    """Cliente generico: nenhum dado do usuario vai no cabecalho."""
    import requests
    resposta = requests.get(
        url, timeout=60,
        headers={"User-Agent": "druglikeness-benchmark/1.0 (research script)"})
    resposta.raise_for_status()
    return resposta.json()


def _e_da_chave(molecula, chave: str) -> bool:
    """A molecula devolvida e mesmo a da chave pedida?

    Defesa contra filtro ignorado pelo servidor: se o ChEMBL devolvesse a
    pagina inteira em vez da molecula filtrada, o rotulo sairia errado em
    SILENCIO, que e a unica falha inaceitavel aqui. Sem correspondencia, a
    resposta vira `fora_do_chembl`, que o manifesto conta por token.

    Resposta SEM o bloco de estrutura e aceita: nao se confere o que o
    servidor nao mandou, e recusar transformaria o acervo inteiro em
    `fora_do_chembl` por uma mudanca de formato do `only`. A defesa continua
    valendo onde importa, porque filtro ignorado devolve estrutura."""
    estruturas = molecula.get("molecule_structures") or {}
    devolvida = (estruturas.get("standard_inchi_key") or "").strip()
    if not devolvida:
        return True
    return devolvida.casefold() == chave.strip().casefold()


def _rotulo(flag) -> str:
    if flag == 1:
        return NATURAL
    if flag == 0:
        return NAO_NATURAL
    return INDETERMINADO


def natureza_de_inchikey(chave: str, *,
                         obter: Callable[[str], dict] = _obter_requests
                         ) -> tuple[str, str]:
    """(token, molecule_chembl_id). Ver o vocabulario no cabecalho.

    Com mais de uma molecula para a mesma estrutura, a AFIRMACAO de que e
    natural vence a ausencia de flag na outra, e o ID publicado e o que
    afirmou. Sem afirmacao nenhuma, o ID e o menor, para que duas execucoes
    sobre o mesmo dado deem o mesmo arquivo."""
    corpo = obter(URL.format(chave=quote(chave)))
    moleculas = [m for m in (corpo.get("molecules") or [])
                 if _e_da_chave(m, chave)]
    if not moleculas:
        return FORA_DO_CHEMBL, ""
    por_id = sorted(
        ((m.get("molecule_chembl_id") or "").strip(),
         _rotulo(m.get("natural_product"))) for m in moleculas)
    for id_chembl, rotulo in por_id:
        if rotulo == NATURAL:
            return NATURAL, id_chembl
    return por_id[0][1], por_id[0][0]


def ler_cache(caminho) -> dict:
    """{inchikey: {"natureza", "chembl_id", "consultado_em"}}.

    Arquivo inexistente le como vazio: a primeira execucao nao e erro."""
    caminho = Path(caminho)
    if not caminho.exists():
        return {}
    cache = {}
    for linha in ler_tsv(caminho):
        chave = (linha.get("inchikey") or "").strip()
        if not chave:
            continue
        cache[chave] = {
            "natureza": (linha.get("natureza") or "").strip(),
            "chembl_id": (linha.get("chembl_id") or "").strip(),
            "consultado_em": (linha.get("consultado_em") or "").strip()}
    return cache


def texto_do_cache(cache: dict) -> str:
    linhas = ["#" + "\t".join(COLUNAS_CACHE)]
    for chave in sorted(cache):
        entrada = cache[chave]
        linhas.append("\t".join(escapar(v) for v in (
            chave, entrada.get("natureza", ""), entrada.get("chembl_id", ""),
            entrada.get("consultado_em", ""))))
    return "\n".join(linhas) + "\n"


def escrever_cache(caminho, cache: dict) -> None:
    """Escrita atomica: falha no meio nao destroi o cache ja pago."""
    escrever_texto(caminho, texto_do_cache(cache))


A_CADA = 25


def completar(cache: dict, chaves, *,
              obter: Callable[[str], dict] = _obter_requests,
              hoje: str | None = None,
              ao_gravar: Callable[[dict], None] | None = None,
              a_cada: int = A_CADA) -> tuple[int, list[str]]:
    """Consulta so as chaves que FALTAM no cache; altera `cache` no lugar.

    Devolve (quantas entraram, problemas). Falha num composto nao derruba os
    outros e nao entra no cache: ver o cabecalho do modulo.

    `ao_gravar` e chamado a cada `a_cada` entradas novas, e uma vez no fim se
    houver entrada ainda nao gravada. Sem isso a coleta inteira vive em
    memoria e so vai a disco no fim, e um SIGTERM na consulta 243 de 244 joga
    fora tudo o que a rede ja custou -- medido em 2026-11-29, foi o que
    aconteceu. Com a gravacao periodica, reexecutar RETOMA, porque chave no
    arquivo nao e reconsultada.

    Falha da gravacao nao derruba a coleta: o cache em memoria vale mais do
    que a gravacao parcial. Ela entra em `problemas` e a coleta segue."""
    if hoje is None:
        from datetime import date
        hoje = date.today().isoformat()
    novos = 0
    gravados = 0
    problemas: list[str] = []
    vistos = set()

    def _gravar():
        nonlocal gravados
        if ao_gravar is None or novos == gravados:
            return
        try:
            ao_gravar(cache)
        except Exception as erro:            # noqa: BLE001 -- registra e segue
            problemas.append(f"gravacao parcial: {erro}")
        gravados = novos

    for chave in chaves:
        chave = (chave or "").strip()
        if not chave or chave in vistos or chave in cache:
            continue
        vistos.add(chave)
        try:
            rotulo, id_chembl = natureza_de_inchikey(chave, obter=obter)
        except Exception as erro:            # noqa: BLE001 -- registra e segue
            problemas.append(f"{chave}: {erro}")
            continue
        cache[chave] = {"natureza": rotulo, "chembl_id": id_chembl,
                        "consultado_em": hoje}
        novos += 1
        if a_cada > 0 and novos % a_cada == 0:
            _gravar()
    _gravar()
    return novos, problemas
