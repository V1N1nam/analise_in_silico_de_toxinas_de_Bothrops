"""Cobertura do soro antibotropico: divergencia das toxinas de Bothrops vs. o pool de imunizacao.

Saida principal: saida/tabela_direcional.csv  (uma linha por proteina fora do pool)
Saida secundaria (exploratoria): saida/identidade_<grupo>.png / .csv
Analise de sensibilidade: saida/sensibilidade_ponderacao.csv

Uso:  py bothrops.py
"""

import csv
import itertools
import pathlib
import re
import statistics
import urllib.parse
import urllib.request
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from Bio.Align import PairwiseAligner, substitution_matrices

AQUI = pathlib.Path(__file__).parent
DADOS = AQUI / "dados"
SAIDA = AQUI / "saida"

CAMPOS = (
    "accession,protein_name,protein_families,organism_name,"
    "fragment,length,ft_chain,ft_domain,sequence"
)
# taxid 8721 = genero Bothrops; o UniProt ja remapeou Bothropoides/Rhinocerophis para ca.
Q_GENERO = "(taxonomy_id:8721) AND (reviewed:true)"
# taxid 1441633 = clado "Bothrops neuwiedi group" (as ex-subespecies de B. neuwiedi).
Q_NEUWIEDI = "(taxonomy_id:1441633) AND (reviewed:true)"

# As 4 especies inequivocas do pool, com a fracao do veneno de imunizacao.
# B. neuwiedi (os 12,5% restantes) nao entra: ver "taxonomia_ambigua" no README.
PESOS_POOL = {
    "Bothrops jararaca": 0.500,
    "Bothrops jararacussu": 0.125,
    "Bothrops moojeni": 0.125,
    "Bothrops alternatus": 0.125,
}

# Tolerancia do corte de comprimento. A dispersao real dentro de cada grupo e <=5% da
# mediana, entao 10% cai numa faixa vazia da distribuicao: e rede de seguranca para
# entradas truncadas que o UniProt nao marcou como Fragment, nao o filtro principal.
TOLERANCIA = 0.9

CORES = {"no_pool": "#1b7837", "taxonomia_ambigua": "#d95f02", "fora": "#555555"}
ORDEM = {"no_pool": 0, "taxonomia_ambigua": 1, "fora": 2}


# --------------------------------------------------------------------------- download

def baixar(query, nome):
    """Baixa um TSV do UniProt, ou devolve o cache em disco se ja existir."""
    destino = DADOS / nome
    if destino.exists():
        return destino
    DADOS.mkdir(exist_ok=True)
    url = "https://rest.uniprot.org/uniprotkb/stream?" + urllib.parse.urlencode(
        {"query": query, "format": "tsv", "fields": CAMPOS}
    )
    print(f"baixando {nome} ...")
    urllib.request.urlretrieve(url, destino)
    return destino


def ler(caminho):
    csv.field_size_limit(10**7)
    with open(caminho, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ------------------------------------------------------------------------- extracao

def feicoes(texto, tipo):
    """Extrai features posicionais do UniProt: [(inicio, fim, nota), ...]."""
    padrao = tipo + r' (\d+)\.\.(\d+); /note="([^"]*)"'
    return [(int(a), int(b), nota) for a, b, nota in re.findall(padrao, texto)]


def maior(feats):
    return max(feats, key=lambda t: t[1] - t[0])


def extrair(reg):
    """Devolve [(grupo, inicio, fim)] para uma entrada. Agrupa por PRODUTO PROTEICO.

    Nao basta agrupar por subfamilia: uma P-II e clivada em metaloprotease (~200 aa) e
    disintegrina (~72 aa), e o UniProt deposita ora o precursor, ora so a disintegrina.
    Agrupar por entrada misturaria os dois dominios, que nao sao homologos entre si.
    """
    fam = reg["Protein families"] or ""
    cadeias = feicoes(reg["Chain"], "CHAIN")
    dominios = feicoes(reg["Domain [FT]"], "DOMAIN")
    svmp = "Venom metalloproteinase" in fam
    subfam = next((s for s in ("P-III", "P-II", "P-I") if s + " subfamily" in fam), None)
    achados = []

    if "Phospholipase A2 family, Group II" in fam and cadeias:
        grupo = "PLA2-D49" if "D49" in fam else ("PLA2-K49" if "K49" in fam else None)
        if grupo:
            a, b, _ = maior(cadeias)
            achados.append((grupo, a, b))

    elif "Peptidase S1 family, Snake venom" in fam and cadeias:
        a, b, _ = maior(cadeias)
        achados.append(("SVSP", a, b))

    elif svmp:
        # Dominio catalitico: identico em P-I/P-II/P-III (DOMAIN "Peptidase M12B", ~197 aa).
        m12b = [t for t in dominios if "M12B" in t[2]]
        if m12b:
            achados.append(("SVMP-MP-domain", m12b[0][0], m12b[0][1]))
        if subfam == "P-III":
            # shortcut: o dominio rico em cisteina nao tem feature propria no UniProt;
            # derivo como "do fim do dominio disintegrina ate o fim da cadeia madura".
            # Se o UniProt passar a anotar CYS-RICH, trocar por leitura direta.
            disint = [t for t in dominios if t[2] == "Disintegrin"]
            if disint and cadeias:
                fim_cadeia = maior(cadeias)[1]
                if fim_cadeia - disint[0][1] > 50:
                    achados.append(("SVMP-PIII-cys-rich", disint[0][1] + 1, fim_cadeia))
        if subfam == "P-II":
            # Disintegrinas liberadas por clivagem, ou depositadas isoladas.
            soltas = [c for c in cadeias if "isintegrin" in c[2].lower()]
            if soltas:
                a, b, _ = maior(soltas)
                achados.append(("Disintegrina", a, b))

    return achados


# ------------------------------------------------------------------------ alinhamento

_aligner = PairwiseAligner(
    mode="global",
    substitution_matrix=substitution_matrices.load("BLOSUM62"),
    open_gap_score=-11,
    extend_gap_score=-1,
)
_alfabeto = set(_aligner.substitution_matrix.alphabet)


def identidade(a, b):
    """% de identidade = residuos iguais / colunas do alinhamento global (gaps incluidos)."""
    a = "".join(c if c in _alfabeto else "X" for c in a)
    b = "".join(c if c in _alfabeto else "X" for c in b)
    aln = _aligner.align(a, b)[0]
    la, lb = aln[0], aln[1]
    iguais = sum(1 for x, y in zip(la, lb) if x == y and x != "-")
    return 100.0 * iguais / len(la)


def autoteste():
    seq = "GIVEQCCTSICSLYQLENYCN"
    assert identidade(seq, seq) == 100.0
    assert 0 < identidade(seq, "GIVEQCCASVCSLYQLENYCN") < 100
    assert identidade("AAAAAAAAAA", "AAAAA") == 50.0  # gaps contam no denominador

    p2 = {
        "Protein families": "Venom metalloproteinase (M12B) family, P-II subfamily",
        "Chain": 'CHAIN 191..394; /note="Snake venom metalloproteinase"; '
                 'CHAIN 405..477; /note="Disintegrin bothrasperin"',
        "Domain [FT]": 'DOMAIN 198..394; /note="Peptidase M12B"',
    }
    assert extrair(p2) == [("SVMP-MP-domain", 198, 394), ("Disintegrina", 405, 477)]

    p3 = {
        "Protein families": "Venom metalloproteinase (M12B) family, P-III subfamily",
        "Chain": 'CHAIN 190..610; /note="Zinc metalloproteinase-disintegrin-like"',
        "Domain [FT]": 'DOMAIN 198..394; /note="Peptidase M12B"; '
                       'DOMAIN 402..488; /note="Disintegrin"',
    }
    assert extrair(p3) == [("SVMP-MP-domain", 198, 394), ("SVMP-PIII-cys-rich", 489, 610)]
    # "P-II" nao pode casar com "P-III": checa que a P-III nao gerou disintegrina solta.
    assert all(g != "Disintegrina" for g, _, _ in extrair(p3))


# ------------------------------------------------------------------------ construcao

def subfamilia_uniprot(fam):
    """Rotulo da subfamilia como o UniProt anota. None = fora do escopo desta analise."""
    if "Phospholipase A2 family, Group II" in fam:
        return "PLA2-D49" if "D49" in fam else ("PLA2-K49" if "K49" in fam else "PLA2-outra")
    if "Peptidase S1 family, Snake venom" in fam:
        return "SVSP"
    if "Venom metalloproteinase" in fam:
        sub = next((s for s in ("P-III", "P-II", "P-I") if s + " subfamily" in fam), "outra")
        return "SVMP-" + sub
    return None


def montar(regs, ambiguas):
    """Devolve {grupo: [registro, ...]} ja sem fragmentos nem sequencias curtas."""
    bruto = defaultdict(list)
    caidos = defaultdict(lambda: defaultdict(int))
    contas = defaultdict(lambda: defaultdict(int))
    for reg in regs:
        origem = subfamilia_uniprot(reg["Protein families"] or "")
        if origem is None:
            continue
        contas[origem]["entradas"] += 1
        if reg["Fragment"].strip():
            contas[origem]["fragmento"] += 1
            continue
        achados = extrair(reg)
        if not achados:
            contas[origem]["sem_anotacao"] += 1
            continue
        contas[origem]["usadas"] += 1
        contas[origem]["dominios"] += len(achados)
        especie = reg["Organism"].split(" (")[0]
        if " ".join(especie.split()[:2]) in PESOS_POOL:
            rotulo = "no_pool"
        elif especie in ambiguas:
            rotulo = "taxonomia_ambigua"
        else:
            rotulo = "fora"
        for grupo, ini, fim in achados:
            bruto[grupo].append(
                {
                    "grupo": grupo,
                    "accession": reg["Entry"],
                    "nome": re.split(r" [(\[]", reg["Protein names"])[0],
                    "especie": especie,
                    "rotulo": rotulo,
                    "seq": reg["Sequence"][ini - 1 : fim],
                }
            )

    grupos = {}
    for grupo, itens in bruto.items():
        corte = TOLERANCIA * statistics.median(len(i["seq"]) for i in itens)
        mantidos = [i for i in itens if len(i["seq"]) >= corte]
        caidos[grupo]["curta"] = len(itens) - len(mantidos)
        caidos[grupo]["corte_aa"] = round(corte)
        if len(mantidos) >= 2:
            grupos[grupo] = mantidos
    return grupos, caidos, contas


def identidades(itens):
    """Matriz de identidade sequencia x sequencia, indexada por accession+indice."""
    ident = {}
    for (i, a), (j, b) in itertools.combinations(enumerate(itens), 2):
        ident[(i, j)] = ident[(j, i)] = identidade(a["seq"], b["seq"])
    for i in range(len(itens)):
        ident[(i, i)] = 100.0
    return ident


# -------------------------------------------------------------------- saida principal

def tabela_direcional(grupos):
    """Uma linha por proteina fora do pool: quao perto ela esta do que o soro contem."""
    linhas = []
    for grupo, itens in sorted(grupos.items()):
        ident = identidades(itens)
        alvos = [i for i, it in enumerate(itens) if it["rotulo"] != "no_pool"]
        pool = [i for i, it in enumerate(itens) if it["rotulo"] == "no_pool"]
        if not pool:
            continue
        n_por_especie = defaultdict(int)
        for it in itens:
            n_por_especie[it["especie"]] += 1

        # Peso renormalizado sobre as especies do pool presentes NESTE grupo.
        presentes = {itens[i]["especie"] for i in pool}
        total = sum(PESOS_POOL[" ".join(s.split()[:2])] for s in presentes)

        for i in alvos:
            melhor = max(pool, key=lambda j: ident[(i, j)])
            # Ponderada: media das melhores identidades por especie do pool, pesada pela
            # fracao no veneno de imunizacao. So analise de sensibilidade (ver README).
            ponderada = sum(
                PESOS_POOL[" ".join(sp.split()[:2])]
                * max(ident[(i, j)] for j in pool if itens[j]["especie"] == sp)
                for sp in presentes
            ) / total
            linhas.append(
                {
                    "especie": itens[i]["especie"],
                    "rotulo": itens[i]["rotulo"],
                    "subfamilia": grupo,
                    "accession": itens[i]["accession"],
                    "proteina": itens[i]["nome"],
                    "melhor_match_no_pool": itens[melhor]["accession"],
                    "especie_do_match": itens[melhor]["especie"],
                    "identidade": round(ident[(i, melhor)], 1),
                    "n_sequencias_da_especie_nessa_subfamilia": n_por_especie[
                        itens[i]["especie"]
                    ],
                    "_identidade_ponderada": round(ponderada, 1),
                }
            )
    tab = pd.DataFrame(linhas).sort_values("identidade").reset_index(drop=True)
    return tab


def sensibilidade(tab):
    """Compara o ranking sem e com ponderacao pelas proporcoes do pool."""
    sem = tab["identidade"].rank()
    com = tab["_identidade_ponderada"].rank()
    rho = sem.corr(com)  # Spearman = Pearson sobre os postos
    n = max(10, len(tab) // 10)
    topo_sem = set(tab.nsmallest(n, "identidade")["accession"])
    topo_com = set(tab.nsmallest(n, "_identidade_ponderada")["accession"])
    return rho, n, len(topo_sem & topo_com)


# ------------------------------------------------------------------- saida secundaria

def heatmap(grupo, itens):
    ident = identidades(itens)
    por_especie = defaultdict(list)
    for i, it in enumerate(itens):
        por_especie[it["especie"]].append(i)
    rotulo = {it["especie"]: it["rotulo"] for it in itens}
    especies = sorted(por_especie, key=lambda s: (ORDEM[rotulo[s]], s))
    if len(especies) < 2:
        return

    mat = pd.DataFrame(index=especies, columns=especies, dtype=float)
    for sa in especies:
        for sb in especies:
            mat.loc[sa, sb] = (
                100.0
                if sa == sb
                else max(ident[(i, j)] for i in por_especie[sa] for j in por_especie[sb])
            )

    curto = [s.replace("Bothrops ", "B. ") for s in especies]
    lado = max(5.5, 0.72 * len(especies))
    fig, eixo = plt.subplots(figsize=(lado + 1.5, lado))
    sns.heatmap(
        mat.values, ax=eixo, cmap="viridis", vmin=40, vmax=100, annot=True, fmt=".0f",
        annot_kws={"size": 7}, xticklabels=curto, yticklabels=curto,
        cbar_kws={"label": "% identidade (melhor par de paralogos)"},
    )
    for ticks in (eixo.get_xticklabels(), eixo.get_yticklabels()):
        for tick, sp in zip(ticks, especies):
            tick.set_color(CORES[rotulo[sp]])
    eixo.set_title(
        f"{grupo} - EXPLORATORIO, nao ler linha contra linha ({len(especies)} esp., "
        f"{len(itens)} seqs)\nverde = pool | laranja = taxonomia ambigua | cinza = fora",
        fontsize=10,
    )
    plt.setp(eixo.get_xticklabels(), rotation=45, ha="right")
    fig.tight_layout()
    fig.savefig(SAIDA / f"identidade_{grupo}.png", dpi=150)
    plt.close(fig)
    mat.round(1).to_csv(SAIDA / f"identidade_{grupo}.csv")


# ------------------------------------------------------------------------------ main

def main():
    autoteste()
    SAIDA.mkdir(exist_ok=True)
    regs = ler(baixar(Q_GENERO, "bothrops_swissprot.tsv"))
    ambiguas = {r["Organism"].split(" (")[0] for r in ler(baixar(Q_NEUWIEDI, "neuwiedi_group.tsv"))}
    grupos, caidos, contas = montar(regs, ambiguas)

    print(f"{len(regs)} entradas Swiss-Prot revisadas\n")
    print("ENTRADAS DESCARTADAS, por subfamilia do UniProt")
    print(f"{'subfamilia UniProt':20} {'entradas':>8} {'-fragmento':>11} {'-sem anot.':>11} {'usadas':>7} {'dominios':>9}")
    for origem in sorted(contas):
        c = contas[origem]
        print(f"{origem:20} {c['entradas']:8d} {c['fragmento']:11d} {c['sem_anotacao']:11d} "
              f"{c['usadas']:7d} {c['dominios']:9d}")

    print("\nGRUPOS DE ANALISE (por produto proteico)")
    print(f"{'grupo':20} {'seqs':>5} {'-curta':>7} {'corte':>7} {'esp':>4} {'pool':>5}")
    for grupo in sorted(grupos):
        itens = grupos[grupo]
        esp = {i["especie"] for i in itens}
        pool = {i["especie"] for i in itens if i["rotulo"] == "no_pool"}
        c = caidos[grupo]
        print(f"{grupo:20} {len(itens):5d} {c['curta']:7d} {c['corte_aa']:5d}aa "
              f"{len(esp):4d} {len(pool):5d}")

    tab = tabela_direcional(grupos)
    rho, n, sobrep = sensibilidade(tab)
    tab.drop(columns="_identidade_ponderada").to_csv(
        SAIDA / "tabela_direcional.csv", index=False, encoding="utf-8"
    )
    tab.to_csv(SAIDA / "sensibilidade_ponderacao.csv", index=False, encoding="utf-8")
    for grupo, itens in sorted(grupos.items()):
        heatmap(grupo, itens)

    print(f"\ntabela direcional: {len(tab)} linhas")
    print(f"sensibilidade a ponderacao: Spearman rho={rho:.4f}; "
          f"top-{n} mais divergentes: {sobrep}/{n} em comum")
    print(f"\nsaida em {SAIDA}")
    return tab


if __name__ == "__main__":
    main()
