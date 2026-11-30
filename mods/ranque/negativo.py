# -*- coding: utf-8 -*-
"""
negativo.py

O canal negativo DEDUZIDO: atividade em alvo que ninguem pediu.

    negativo = alvo NAO afirmativo
             & organismo preenchido E != "homo sapiens"
             & n_moleculas_treino >= MINIMO_TREINO
             & pref_name != pref_name de qualquer alvo afirmativo

Medido no controle de 12 (adendo de 2026-11-26 aos requisitos da etapa 3,
ECFP4, `ecfp4_fold_4.pt`, varrendo os 7.676 alvos do modelo):

| canal negativo | AUC (trata > causa) |
|---|---|
| nenhum -- so os 9 alvos pedidos | 0,750 |
| **nao pedido + NAO HUMANO** (1.169 brutos; 1.129 no canal final) | **0,806** |
| nao pedido + humano (2.376 alvos) | 0,694 -- PIORA |
| contagem de promiscuidade | 0,583 -- PIORA, e zera a amitriptilina |
| painel curado de seguranca | 0,750 -- nada |

0,806 e exatamente o que o alvo do patogeno DECLARADO dava: deduzir empata com
declarar. O lado humano fica fora porque, sozinho e invertido, ele da AUC
0,389 -- atividade humana nao pedida esta associada a TRATAR, e o motivo tem
nome: amitriptilina, 0,910. Punir isso repetiria o erro do PAINS na etapa 2,
apagando o positivo de referencia.

Nao e a regra "nao humano = negativo" que os requisitos derrubaram: o filtro de
PROCEDENCIA vem primeiro. No caso do *C. jejuni*, as enzimas que o usuario
listou sao pedidas, logo saem do canal antes do filtro de organismo.

A exclusao de ortologo custa 9 alvos dos 1.169 e nao muda a AUC: e rede de
seguranca de graca que cobre o CHEMBL304 (NET de rato), que e nao humano e
AFIRMATIVO quando o NET humano foi pedido.

Ressalva de validade: n = 12 e os seis causadores do controle sao todos
antibioticos, logo a atividade nao humana os separa por construcao do
conjunto. Daqui nao sai regra geral, e o canal e desligavel.
"""

import numpy as np

from mods.evidencias.resumo import MINIMO_TREINO

HUMANO = "homo sapiens"      # comparado em casefold: ver `mascara`


def mesma_especie(organismo_do_modelo: str, organismo_declarado: str) -> bool:
    """Os dois rotulos designam a MESMA especie (ou um contem o outro).

    Contencao nos dois sentidos, porque o ChEMBL rotula o mesmo organismo em
    tres granularidades:

        "Streptococcus"                                      genero
        "Streptococcus agalactiae"                           especie
        "Streptococcus agalactiae serotype V (strain ...)"   cepa

    Um taxon que CONTEM a especie declarada nao e "outra especie": um ensaio de
    celula inteira rotulado so com o genero pode ter sido feito na propria
    especie declarada, e punir o composto por ele e punir o efeito pretendido.
    A cepa, pelo mesmo motivo, e a especie declarada.

    Isto e LEITURA de nome, nao taxonomia: nao ha arvore taxonomica neste
    projeto, e o prefixo e o que os rotulos do ChEMBL oferecem. Vale para
    nomenclatura binomial; nao resolve sinonimo nem renomeacao de genero.
    """
    a = (organismo_do_modelo or "").strip().casefold()
    b = (organismo_declarado or "").strip().casefold()
    if not a or not b:
        return False
    return a == b or a.startswith(b + " ") or b.startswith(a + " ")


def mascara(rotulos: list[dict], idx_afirmativos: list[int], *,
            minimo_treino: int = MINIMO_TREINO,
            organismos_declarados=(),
            com_nao_humano: bool = True,
            com_humano: bool = False) -> np.ndarray:
    """Quais alvos do modelo entram no canal negativo, como vetor de bool.

    `rotulos` e o que `mods.modelo.carregar_rotulos` devolve, indexado por
    `target_idx` -- a mesma indexacao da saida da rede, para que a mascara
    possa ser aplicada direto ao vetor de probabilidades.

    O canal tem DUAS partes, desligaveis em separado:

    * `com_nao_humano` (ligada): alvo nao humano de ESPECIE DIFERENTE de toda
      especie em `organismos_declarados`. Sem essa lista, so a guarda de nome
      de alvo vale -- e e assim que uma execucao que nao declara organismo
      nenhum mantem o comportamento antigo.
    * `com_humano` (DESLIGADA): alvo humano que nao e afirmativo, isto e, que
      nao foi pedido nem veio do enriquecimento. Desligada porque CONTRADIZ
      medicao: no controle de 12, o lado humano deu AUC 0,694 contra 0,750 sem
      canal nenhum, e sozinho e invertido da 0,389 -- atividade humana nao
      pedida esta associada a TRATAR, e o caso tem nome (amitriptilina, 0,910).
      Punir isso repetiria o erro do PAINS na etapa 2. Quem quiser a regra
      liga, e o manifesto registra.

    As duas partes passam pelos mesmos tres filtros de sempre: nao ser alvo
    afirmativo, ter organismo preenchido e ter `minimo_treino` moleculas
    ativas.
    """
    afirmativos = set(idx_afirmativos)
    nomes_afirmativos = {(rotulos[i].get("nome") or "").strip().casefold()
                         for i in afirmativos}
    nomes_afirmativos.discard("")
    declarados = [d for d in (organismos_declarados or ()) if (d or "").strip()]

    def entra(i: int, r: dict) -> bool:
        if i in afirmativos:
            return False
        # Organismo vazio NAO entra: ausencia de dado nao e evidencia de "nao
        # humano". O caso real e `CHEMBL612545 "Unchecked"`, o balde do ChEMBL
        # para ensaios nao curados -- organismo vazio e 217.067 moleculas
        # ativas, o alvo mais treinado do modelo, que liderava o canal de
        # quase todo composto. Medido: excluir os 31 alvos sem organismo
        # mantem a AUC em 0,806 e o maximo passa a ser patogeno de verdade
        # (S. aureus, E. coli, M. tuberculosis).
        organismo = (r.get("organismo") or "").strip()
        if not organismo:
            return False
        if int(r.get("n_ativos") or 0) < minimo_treino:
            return False
        # Guarda de ortologo, por NOME de alvo: cobre o CHEMBL304 (NET de
        # rato), que e nao humano e seria antialvo quando o NET humano foi
        # pedido. Ela compara nome EXATO, e foi por isso que o alvo de
        # organismo `Streptococcus` passou num painel que pediu
        # `Streptococcus agalactiae` -- quem resolve esse caso e
        # `mesma_especie`, abaixo.
        if (r.get("nome") or "").strip().casefold() in nomes_afirmativos:
            return False
        # casefold, como `predito.py` e `medido.py` ja fazem: um
        # `target_labels.tsv` com "homo sapiens" jogaria alvos HUMANOS para
        # dentro da parte errada.
        if organismo.casefold() == HUMANO:
            return com_humano
        if not com_nao_humano:
            return False
        return not any(mesma_especie(organismo, d) for d in declarados)

    return np.array([entra(i, r) for i, r in enumerate(rotulos)], dtype=bool)


def agregar(probabilidades, mascara_do_canal) -> float | None:
    """`max` das probabilidades dentro da mascara, ou None se ela for vazia.

    None, e nunca 0.0: zero afirmaria "nenhuma atividade indesejada", e
    mascara vazia significa que nao havia o que olhar. Ausencia de dado nao e
    evidencia -- a mesma regra do `indeterminado` do portao da etapa 2."""
    p = np.asarray(probabilidades)
    m = np.asarray(mascara_do_canal, dtype=bool)
    if not m.any():
        return None
    return float(p[m].max())


def alvo_do_maximo(rotulos: list[dict], probabilidades,
                   mascara_do_canal) -> str:
    """Nome do alvo que produziu o maximo do canal, ou "" se a mascara e vazia.

    Existe para que a penalidade seja auditavel: um composto punido sem dizer
    por qual alvo nao e um resultado que alguem possa conferir."""
    p = np.asarray(probabilidades)
    m = np.asarray(mascara_do_canal, dtype=bool)
    if not m.any():
        return ""
    indices = np.flatnonzero(m)
    i = int(indices[int(p[indices].argmax())])
    r = rotulos[i]
    partes = [x for x in ((r.get("chembl_id") or "").strip(),
                          (r.get("nome") or "").strip()) if x]
    organismo = (r.get("organismo") or "").strip()
    texto = " ".join(partes)
    return f"{texto} ({organismo})" if organismo else texto
