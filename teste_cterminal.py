"""Teste de hipotese: nas PLA2-K49, a regiao C-terminal miototica discrimina melhor que a
cadeia inteira a cobertura pelo soro antibotropico.

Resultado esperado DECLARADO ANTES DE RODAR (ver README): B. brazili e B. asper sobem no
ranking de divergencia e B. atrox desce. Caso contrario, a hipotese falha.

Nao altera bothrops.py nem o resto do pipeline; so le o modulo e usa um cache proprio.

Uso:  py teste_cterminal.py
"""

import csv
import re
import urllib.parse
import urllib.request
from collections import defaultdict

import pandas as pd

import bothrops as bt

CAMPOS = "accession,protein_name,protein_families,organism_name,fragment,ft_chain,ft_region,sequence"
QUERY = '(taxonomy_id:8721) AND (reviewed:true) AND (family:"phospholipase A2")'
NOTA = "Important for membrane-damaging activities"
ARQUIVO = "pla2_k49_regiao.tsv"


def baixar():
    destino = bt.DADOS / ARQUIVO
    if not destino.exists():
        bt.DADOS.mkdir(exist_ok=True)
        url = "https://rest.uniprot.org/uniprotkb/stream?" + urllib.parse.urlencode(
            {"query": QUERY, "format": "tsv", "fields": CAMPOS}
        )
        print(f"baixando {ARQUIVO} ...")
        urllib.request.urlretrieve(url, destino)
    return destino


def regiao_cterminal(reg):
    """Devolve (sequencia_da_regiao, origem). None se a entrada nao servir.

    Criterio: REGION do UniProt. As 13 entradas anotadas caem todas em 105..117 (cadeia
    madura de 121 aa) ou 105..118 (122 aa) -- inicio fixo, fim 4 residuos antes do
    C-terminal. Para a unica sem anotacao (P82114) aplico essa mesma regra; a sequencia
    resultante e o motivo canonico, entao e derivacao verificavel, nao chute.
    """
    cadeia = re.search(r"CHAIN (\d+)\.\.(\d+)", reg["Chain"])
    if not cadeia:
        return None
    ini, fim = int(cadeia.group(1)), int(cadeia.group(2))
    madura = reg["Sequence"][ini - 1 : fim]
    anot = re.search(r"REGION (\d+)\.\.(\d+); /note=\"" + NOTA, reg["Region"] or "")
    if anot:
        a, b = int(anot.group(1)) - ini + 1, int(anot.group(2)) - ini + 1
        origem = "UniProt REGION"
    else:
        a, b = 105, len(madura) - 4
        origem = "derivada (105..fim-4)"
    return madura[a - 1 : b], origem


def autoteste():
    falso = {
        "Chain": "CHAIN 1..121",
        "Region": 'REGION 105..117; /note="' + NOTA + ' in eukaryotes"',
        "Sequence": "X" * 104 + "KKYRYYLKPLCKK" + "ABCD",
    }
    assert regiao_cterminal(falso) == ("KKYRYYLKPLCKK", "UniProt REGION")
    falso_sem = dict(falso, Region="")
    assert regiao_cterminal(falso_sem) == ("KKYRYYLKPLCKK", "derivada (105..fim-4)")
    # Deslocamento de cadeia: REGION em coordenadas da sequencia completa.
    deslocado = {
        "Chain": "CHAIN 17..137",
        "Region": 'REGION 121..133; /note="' + NOTA + ' in eukaryotes"',
        "Sequence": "Z" * 16 + "X" * 104 + "KKYRYYLKPLCKK" + "ABCD",
    }
    assert regiao_cterminal(deslocado)[0] == "KKYRYYLKPLCKK"


def construir():
    ambiguas = {
        r["Organism"].split(" (")[0]
        for r in bt.ler(bt.baixar(bt.Q_NEUWIEDI, "neuwiedi_group.tsv"))
    }
    itens = []
    for reg in bt.ler(baixar()):
        if "K49" not in (reg["Protein families"] or "") or reg["Fragment"].strip():
            continue
        achado = regiao_cterminal(reg)
        if not achado:
            continue
        seq, origem = achado
        assert 13 <= len(seq) <= 14 and seq.startswith("K"), (reg["Entry"], seq)
        especie = reg["Organism"].split(" (")[0]
        itens.append(
            {
                "accession": reg["Entry"],
                "proteina": re.split(r" [(\[]", reg["Protein names"])[0],
                "especie": especie,
                "rotulo": (
                    "no_pool"
                    if " ".join(especie.split()[:2]) in bt.PESOS_POOL
                    else "taxonomia_ambigua" if especie in ambiguas else "fora"
                ),
                "seq": seq,
                "origem_limites": origem,
            }
        )
    return itens


def tabela(itens):
    pool = [i for i in itens if i["rotulo"] == "no_pool"]
    alvos = [i for i in itens if i["rotulo"] != "no_pool"]
    n_por_especie = defaultdict(int)
    for i in itens:
        n_por_especie[i["especie"]] += 1
    linhas = []
    for alvo in alvos:
        pares = [(bt.identidade(alvo["seq"], p["seq"]), p) for p in pool]
        melhor_id, melhor = max(pares, key=lambda t: t[0])
        linhas.append(
            {
                "especie": alvo["especie"],
                "rotulo": alvo["rotulo"],
                "subfamilia": "PLA2-K49-cterminal",
                "accession": alvo["accession"],
                "proteina": alvo["proteina"],
                "regiao": alvo["seq"],
                "origem_limites": alvo["origem_limites"],
                "melhor_match_no_pool": melhor["accession"],
                "especie_do_match": melhor["especie"],
                "identidade": round(melhor_id, 1),
                "n_sequencias_da_especie_nessa_subfamilia": n_por_especie[alvo["especie"]],
            }
        )
    return pd.DataFrame(linhas).sort_values("identidade").reset_index(drop=True)


def comparar(novo):
    """Posicao de cada proteina nos dois rankings. 1 = mais divergente."""
    antigo = pd.read_csv(bt.SAIDA / "tabela_direcional.csv")
    antigo = antigo[antigo.subfamilia == "PLA2-K49"].copy()
    antigo["posto_cadeia_inteira"] = antigo["identidade"].rank(method="min").astype(int)
    novo = novo.copy()
    novo["posto_cterminal"] = novo["identidade"].rank(method="min").astype(int)
    junto = antigo.merge(
        novo[["accession", "identidade", "posto_cterminal", "regiao"]],
        on="accession", suffixes=("_cadeia", "_cterm"),
    )
    junto["delta_posto"] = junto["posto_cadeia_inteira"] - junto["posto_cterminal"]
    return junto.sort_values("posto_cterminal")


def main():
    autoteste()
    itens = construir()
    derivadas = [i["accession"] for i in itens if i["origem_limites"] != "UniProt REGION"]
    print(f"{len(itens)} sequencias K49; limites derivados (sem REGION): {derivadas or 'nenhuma'}")
    print(f"comprimento da regiao: {sorted({len(i['seq']) for i in itens})} aa "
          f"-> cada residuo vale ~{100/13:.1f}% de identidade\n")

    tab = tabela(itens)
    tab.to_csv(bt.SAIDA / "tabela_direcional_K49_cterminal.csv", index=False, encoding="utf-8")

    cmp = comparar(tab)
    cols = ["especie", "accession", "regiao", "identidade_cadeia", "posto_cadeia_inteira",
            "identidade_cterm", "posto_cterminal", "delta_posto",
            "n_sequencias_da_especie_nessa_subfamilia"]
    print(cmp[cols].to_string(index=False))

    print("\nPREVISAO: brazili e asper SOBEM (posto menor), atrox DESCE (posto maior)")
    for especie, esperado in [("Bothrops brazili", "subir"), ("Bothrops asper", "subir"),
                              ("Bothrops atrox", "descer")]:
        sub = cmp[cmp.especie == especie]
        # Melhor caso da especie = a proteina mais divergente dela (menor posto).
        a = int(sub["posto_cadeia_inteira"].min())
        d = int(sub["posto_cterminal"].min())
        houve = "subiu" if d < a else ("desceu" if d > a else "nao mudou")
        ok = "OK " if houve == {"subir": "subiu", "descer": "desceu"}[esperado] else "NAO"
        print(f"  [{ok}] {especie:22} posto {a} -> {d}  ({houve}; esperado: {esperado})")
    return cmp


if __name__ == "__main__":
    main()
