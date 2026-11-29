# -*- coding: utf-8 -*-
"""
esquema.py

As colunas das saidas da fase 3. O `EscritorTSV` de `mods/portao/esquema.py` e
o `ler_tsv` dele servem esta fase sem alteracao -- o `#` do cabecalho e do
escritor, nao do nome da coluna, por isso nenhum nome aqui comeca com ele.
"""

COLUNAS_RANKING = [
    "posicao", "ligante", "smiles", "ligante_inchikey_parental",
    "alvo_uniprot", "alvo", "alvo_procedencia", "faixa", "valor",
    "veredito", "veredito_motivo",
    "alvo_medido", "alvo_medido_uniprot", "alvo_medido_procedencia",
    "pchembl",
    "alvo_previsto", "alvo_previsto_uniprot", "alvo_previsto_procedencia",
    "p_afirmativo", "valor_previsto", "p_negativo", "alvo_negativo",
    "medida_sem_pchembl", "zona_dominio", "portao_aprovado",
    "portao_motivos", "observacao", "procedencia",
]
# Cada canal leva o PROPRIO UniProt e a PROPRIA procedencia, porque a medida
# pode estar num alvo e a previsao noutro -- na morfina, medida no OPRM1
# (P35372, da lista) e previsao no SERT (P31645, vindo da doenca). Com um bloco
# de alvo so, o UniProt do alvo previsto nao aparecia em coluna nenhuma: vinha
# apenas dentro do texto de `alvo_previsto`, e uma lista lida por UniProt
# perdia metade da informacao. `alvo_uniprot` e `alvo_procedencia` repetem o
# canal que DECIDIU a faixa, para quem le so o bloco do decisor.
# `p_afirmativo` e `pchembl` saem SEPARADAS, e cada uma recebe so a propria
# procedencia: `pchembl` so medida, `p_afirmativo` so previsao. Uma coluna
# "valor_bruto" unica poria as duas grandezas no mesmo lugar, que e exatamente
# o que a etapa 1 proibe.
#
# As DUAS podem estar preenchidas na mesma linha, e e de proposito: a pergunta
# tem duas metades (o que se mede e o que se preve para quem nao se mede), e o
# produto pede as duas analises lado a lado. Isso nao mistura procedencia --
# colunas separadas com grandezas separadas --, e nao muda a ordem: `valor` e
# `posicao` vem do canal medido sempre que ele existe, e a faixa diz qual
# canal decidiu. Ordenar a tabela por `p_afirmativo` atravessaria as faixas, e
# e por isso que `valor` existe como coluna propria.
#
# `alvo_medido` e `alvo_previsto` saem separados porque podem ser alvos
# DIFERENTES -- a medida pode estar num alvo e a previsao noutro --, e um
# escore sem o alvo responsavel nao e auditavel. `alvo` repete o que decidiu a
# faixa, para quem le so uma coluna.
#
# `zona_dominio` sai porque ela MUDA A ORDEM dentro da faixa prevista: sem a
# coluna, duas linhas vizinhas com `p_afirmativo` em ordem invertida
# pareceriam defeito. Ela qualifica a PREVISAO, logo sai sempre que houver
# previsao publicada -- inclusive em linha de faixa medida, onde nao mexe na
# ordem (`faixa.chave` so a consulta nas faixas previstas).

COLUNAS_NAO_RANQUEADOS = [
    "ligante", "ligante_inchikey_parental", "motivo", "faixa",
    "portao_aprovado", "portao_motivos", "procedencia",
]
# Sem `posicao`: quem nao ranqueia nao tem posicao, e uma coluna vazia
# convidaria a ordenar esta tabela como se fosse ranking.

AUSENTE_DO_PORTAO = "ausente"
PORTAO_NAO_CONSULTADO = "nao consultado"
MOTIVO_FAIXA_3 = "sem evidencia em alvo afirmativo"
