"""Replica EXATA da inferencia do ConPLex, sem instalar o pacote.

O checkpoint tem 4 tensores so: duas camadas lineares. Confirmado em
`architectures.py`: `SimpleCoembeddingNoSigmoid = SimpleCoembedding`, com
`latent_activation="ReLU"` e `latent_distance="Cosine"`. Logo

    escore(d, t) = cos( ReLU(W_d . morgan2048(d) + b_d),
                        ReLU(W_t . protbert(t)   + b_t) )

Ambas as projecoes sao saidas de ReLU, logo nao-negativas, e o cosseno cai em
[0, 1]. Reimplementar em vez de instalar evita a arvore de dependencias
(omegaconf, dscript) sem mudar uma unica operacao.

Featurizacao, copiada de `featurizer/molecule.py` e `featurizer/protein.py`:
  droga    canonicaliza o SMILES (MolToSmiles isomerico) e depois
           GetMorganFingerprintAsBitVect(raio=2, nBits=2048)
  proteina Rostlab/prot_bert; a sequencia e TRUNCADA em 1022 residuos, depois
           espacada caractere a caractere; toma last_hidden_state[1:len+1] e
           tira a media -- CLS e SEP ficam fora.
"""
from pathlib import Path

import numpy as np
import torch
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")

MAX_RESIDUOS = 1022      # 1024 do ProtBert menos CLS e SEP


def morgan2048(smiles):
    """Vetor 2048 do ConPLex, ou None se o RDKit nao ler o SMILES."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    # o ConPLex canonicaliza antes; o fingerprint de Morgan e invariante a
    # isso, mas replico para nao divergir do codigo publicado.
    m = Chem.MolFromSmiles(Chem.MolToSmiles(m, isomericSmiles=True))
    if m is None:
        return None
    bv = AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048)
    v = np.zeros((2048,), dtype=np.float32)
    DataStructs.ConvertToNumpyArray(bv, v)
    return v


class ConPLex:
    def __init__(self, caminho_pesos, dir_protbert, disp="cpu"):
        self.disp = disp
        sd = torch.load(caminho_pesos, map_location="cpu", weights_only=True)
        esperado = {"drug_projector.0.weight": (1024, 2048),
                    "drug_projector.0.bias": (1024,),
                    "target_projector.0.weight": (1024, 1024),
                    "target_projector.0.bias": (1024,)}
        achado = {k: tuple(v.shape) for k, v in sd.items()}
        if achado != esperado:
            raise SystemExit(f"checkpoint inesperado: {achado}")
        self.Wd, self.bd = sd["drug_projector.0.weight"], sd["drug_projector.0.bias"]
        self.Wt, self.bt = sd["target_projector.0.weight"], sd["target_projector.0.bias"]
        # Tokenizer proprio em vez do AutoTokenizer: o `transformers` 5.x nao
        # converte mais o tokenizer lento do prot_bert sem o sentencepiece, e
        # o vocabulario tem 30 tokens -- um por residuo, mais os 5 especiais.
        # WordPiece sobre uma sequencia espacada e, aqui, identidade: cada
        # token e um caractere que esta no vocabulario, ou [UNK].
        linhas = (Path(dir_protbert) / "vocab.txt").read_text().split("\n")
        self.vocab = {t: i for i, t in enumerate(l.strip() for l in linhas) if t}
        for especial in ("[PAD]", "[UNK]", "[CLS]", "[SEP]"):
            if especial not in self.vocab:
                raise SystemExit(f"vocabulario sem {especial}")
        # `BertModel` explicito, e nao `AutoModel`: o config.json do prot_bert e
        # antigo e nao tem a chave `model_type`, que o `AutoModel` de hoje
        # exige. O `architectures` diz `BertForMaskedLM`, logo o encoder e o
        # BertModel -- a mesma classe que o `AutoModel` escolhia.
        from transformers import BertConfig, BertModel
        cfg = BertConfig.from_pretrained(dir_protbert)
        self.plm, info = BertModel.from_pretrained(
            dir_protbert, config=cfg, add_pooling_layer=False,
            output_loading_info=True)
        faltando = [k for k in info.get("missing_keys", [])]
        if faltando:
            raise SystemExit(f"pesos do ProtBert faltando: {faltando[:8]}")
        self.plm = self.plm.to(disp).eval()

    @torch.no_grad()
    def protbert(self, seq):
        seq = seq[:MAX_RESIDUOS]
        unk = self.vocab["[UNK]"]
        ids = ([self.vocab["[CLS]"]]
               + [self.vocab.get(c, unk) for c in seq.upper()]
               + [self.vocab["[SEP]"]])
        x = torch.tensor([ids], device=self.disp)
        m = torch.ones_like(x)
        h = self.plm(input_ids=x, attention_mask=m).last_hidden_state[0]
        return h[1:len(seq) + 1].mean(0).float().cpu()   # sem CLS e sem SEP

    def proj_alvo(self, seq):
        v = torch.relu(self.protbert(seq) @ self.Wt.T + self.bt)
        return v

    def proj_droga(self, M):
        """M: (n, 2048) numpy -> (n, 1024) torch, ja com ReLU."""
        X = torch.from_numpy(np.ascontiguousarray(M, dtype=np.float32))
        return torch.relu(X @ self.Wd.T + self.bd)

    @staticmethod
    def escore(Pd, pt):
        """cos(projecao da droga, projecao do alvo). Pd (n,1024), pt (1024,)."""
        a = Pd / Pd.norm(dim=1, keepdim=True).clamp(min=1e-12)
        b = pt / pt.norm().clamp(min=1e-12)
        return (a @ b).numpy()
