# -*- coding: utf-8 -*-
"""
esquema.py

Esquema de `evidencias.tsv`: cada linha e UMA evidencia sobre um par
ligante/alvo, medida (ChEMBL) ou prevista (modelo).

Regras do formato
-----------------
* TSV, nunca CSV: 42,8% dos nomes de produto natural tem virgula.
* Separador decimal e o ponto em toda coluna legivel por maquina. A virgula
  so pode aparecer no texto de exibicao de `atividade_relatada`.
* Escrita em fluxo: cada linha vai direto ao disco, nada fica em memoria
  (a base real tem milhoes de linhas).
* Procedencia nunca se mistura: `pchembl` so recebe medida; probabilidade
  de modelo nao tem coluna aqui.
* `pchembl_origem` diz de onde o numero da coluna `pchembl` veio: `fonte`
  quando o arquivo de ensaios o trouxe, `derivado_de_concentracao_massica`
  quando ele foi convertido de MIC em ug/mL pela massa molar, e vazio quando
  nao ha pchembl. A derivacao existe porque o ChEMBL nao converte unidade de
  massa (mede o MESMO MIC e atribui pchembl quando a unidade e nM), e sem ela
  um painel antibacteriano inteiro fica sem valor comparavel; a coluna existe
  porque um numero derivado nao pode ser indistinguivel de um numero curado.

Escape (reversivel)
-------------------
Barra invertida como caractere de escape, como no formato TSV do MySQL:
    \\ -> \\\\     tabulacao -> \\t     quebra de linha -> \\n
    retorno de carro -> \\r
Na leitura a sequencia e revertida em uma unica passada, entao o texto
original volta exato, inclusive se ele ja continha "\\t" literal.
"""

import re
from pathlib import Path

# O vocabulario de `tipo_evidencia`, numa fonte so. Ele era literal em cada
# modulo, e a etapa 3 escreveu "previsto" onde a etapa 1 escreve "predito": o
# caminho previsto inteiro ficou morto em producao -- nenhuma linha prevista
# era reconhecida, as faixas previstas eram inalcancaveis, e compostos com
# previsao saiam publicados como "sem evidencia". Uma letra, invisivel para a
# suite porque as fixtures repetiam o token errado.
TIPO_MEDIDO = "medido"
TIPO_PREDITO = "predito"
TIPOS_DE_EVIDENCIA = (TIPO_MEDIDO, TIPO_PREDITO)

COLUNAS_EVIDENCIA = [
    "ligante", "ligante_inchikey_parental", "ligante_chembl_id",
    "correspondencia_ligante", "alvo_chembl_id", "alvo_uniprot", "alvo",
    "organismo", "tipo_alvo", "origem_alvo",
    "tipo_evidencia", "fonte", "atividade_relatada", "medida", "relacao",
    "valor", "unidade", "pchembl", "pchembl_origem",
    "tipo_ensaio", "ensaio_descricao",
    "triagem_hts", "confianca_ensaio", "n_moleculas_treino", "documento",
    "pmid", "ano", "procedencia",
]

_ESCAPE = {"\\": "\\\\", "\t": "\\t", "\n": "\\n", "\r": "\\r"}
_RE_ESCAPAR = re.compile(r"[\\\t\n\r]")
_DESESCAPE = {"\\": "\\", "t": "\t", "n": "\n", "r": "\r"}
_RE_DESESCAPAR = re.compile(r"\\(.)", re.DOTALL)


def escapar(valor) -> str:
    """Normaliza um campo para TSV; None vira vazio. Reversivel."""
    if valor is None:
        return ""
    return _RE_ESCAPAR.sub(lambda m: _ESCAPE[m.group()], str(valor))


def desescapar(texto: str) -> str:
    # Sequencia desconhecida (arquivo escrito por outra ferramenta) fica como esta.
    return _RE_DESESCAPAR.sub(
        lambda m: _DESESCAPE.get(m.group(1), m.group()), texto)


def numero_para_celula(valor) -> str:
    """Numero numa celula de tabela, sem zeros a direita inuteis.

    Seis digitos SIGNIFICATIVOS, e nao seis casas fixas. Casas fixas achatam
    para `0` tudo abaixo de 5e-7, e zero e uma AFIRMACAO -- "nenhuma
    atividade" --, que o modelo nao fez: ele disse um numero pequeno. MEDIDO no
    painel de 20 antibioticos contra GBS, depois que a etapa 1 passou a
    publicar todo par: a vancomicina e a daptomicina sairam com `valor = 0` nos
    dois alvos. Com o corte em 0,1 a faixa era inalcancavel.

    A notacao exponencial aparece so quando ela e necessaria para nao mentir
    sobre o valor. `0.0` exato continua `0`: ai a afirmacao e verdadeira.

    UMA fonte para as duas etapas: `mods/ranquear.py:_texto` delega aqui. Duas
    formatacoes da mesma grandeza divergem na primeira vez que uma delas muda,
    e o mesmo `p` apareceria diferente em duas tabelas da mesma execucao.
    """
    if valor is None or valor == "":
        return ""
    numero = float(valor)
    if numero == 0.0:
        return "0"
    texto = f"{numero:.6g}"
    return (texto.rstrip("0").rstrip(".")
            if "." in texto and "e" not in texto else texto)


def formatar_atividade(medida: str, relacao: str, valor, unidade: str) -> str:
    """Texto de exibicao, ex. `IC50 = 120 nM`. O chamador deve passar `valor`
    como numero (nao texto ja formatado); assim o decimal sai com ponto."""
    if isinstance(valor, float) and valor.is_integer():
        valor = int(valor)
    partes = [medida, relacao, valor, unidade]
    return " ".join(str(p) for p in partes if p not in (None, ""))


class EscritorEvidencias:
    """Gerenciador de contexto que grava linhas uma a uma, sem acumular."""

    def __init__(self, caminho):
        self.caminho = Path(caminho)
        self._arq = None

    def __enter__(self):
        self._arq = open(self.caminho, "w", encoding="utf-8", newline="\n")
        self._arq.write("#" + "\t".join(COLUNAS_EVIDENCIA) + "\n")
        return self

    def __exit__(self, *exc):
        self._arq.close()
        self._arq = None
        return False

    def escrever(self, linha: dict) -> None:
        desconhecidas = set(linha) - set(COLUNAS_EVIDENCIA)
        if desconhecidas:
            raise ValueError(f"colunas fora do esquema: {sorted(desconhecidas)}")
        self._arq.write(
            "\t".join(escapar(linha.get(c)) for c in COLUNAS_EVIDENCIA) + "\n")


def ler_evidencias(caminho):
    """Gera um dict por linha de dados, lendo em fluxo."""
    with open(caminho, encoding="utf-8", newline="\n") as arq:
        colunas = None
        for numero, bruta in enumerate(arq, start=1):
            texto = bruta.rstrip("\n")
            if colunas is None:
                if not texto.startswith("#"):
                    raise ValueError("cabecalho '#...' ausente em " + str(caminho))
                colunas = texto[1:].split("\t")
                continue
            if not texto:
                continue
            campos = texto.split("\t")
            if len(campos) != len(colunas):
                raise ValueError(
                    f"linha {numero} de {caminho}: {len(campos)} campos "
                    f"encontrados, {len(colunas)} esperados")
            yield {c: desescapar(v) for c, v in zip(colunas, campos)}


def acrescentar_observacao(atual, texto: str) -> str:
    """Acrescenta sem apagar o que ja estava: a observacao e acumulativa, e e
    nela que o rastro de cada decisao sobre o alvo fica."""
    atual = (atual or "").strip()
    return f"{atual}; {texto}" if atual else texto
