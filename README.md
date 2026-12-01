# Cobertura do soro antibotrópico: divergência das toxinas de *Bothrops*

Hipótese do projeto: quanto mais divergentes as toxinas de uma espécie em relação às usadas na
produção do soro, maior a chance de neutralização ruim.

**Esta etapa não testa a hipótese** — ela produz a medida de divergência. Ver
"O que isto NÃO permite concluir".

```
py -m pip install biopython        # única dep extra; pandas/matplotlib/seaborn já instalados
py bothrops.py
```

| Saída | O que é |
|---|---|
| `saida/tabela_direcional.csv` | **principal** — uma linha por proteína fora do pool |
| `saida/identidade_<grupo>.png` / `.csv` | secundária, **exploratória** — ver aviso abaixo |
| `saida/sensibilidade_ponderacao.csv` | a mesma tabela com a coluna ponderada, para auditoria |

Download fica em cache em `dados/`; apague a pasta pra forçar nova busca no UniProt.
Se mudar `CAMPOS`, apague o cache — o arquivo salvo não tem as colunas novas.

---

## As espécies do soro

O soro antibotrópico (pentavalente) do Instituto Butantan é produzido em cavalos imunizados com
uma mistura de venenos de cinco espécies:

| Espécie | % do pool |
|---|---|
| *Bothrops jararaca* | 50% |
| *Bothrops neuwiedi* | 12,5% |
| *Bothrops alternatus* (citada como *Rhinocerophis alternatus*) | 12,5% |
| *Bothrops moojeni* | 12,5% |
| *Bothrops jararacussu* | 12,5% |

Fonte: Sousa LF *et al.* (2013) *PLoS Negl Trop Dis* 7(9):e2442,
<https://pmc.ncbi.nlm.nih.gov/articles/PMC3772048>. A bula oficial do Butantan traz a mesma lista,
mas o PDF bloqueia acesso automatizado (HTTP 403), então **a fonte primária não foi lida
diretamente**. A composição pode ter mudado desde 2013.

## Os três rótulos

- **`no_pool`** — as 4 espécies inequívocas: *jararaca*, *jararacussu*, *moojeni*, *alternatus*.
  São a **referência**: a tabela direcional mede distância até elas.
- **`taxonomia_ambigua`** — as 7 espécies do clado *"Bothrops neuwiedi group"* do UniProt
  (taxid 1441633): *neuwiedi*, *neuwiedi urutu*, *pauloensis*, *diporus*, *mattogrossensis*,
  *erythromelas*, *lutzi*. Entram como **alvo**, não como referência, e levam o rótulo.
- **`fora`** — o resto do gênero. Alvo.

### Por que "taxonomia_ambigua" e não "pool_ambiguo"

O nome importa porque descreve o tipo de incerteza. "Cobertura ambígua" seria uma **afirmação
biológica** — diria que não se sabe se o soro neutraliza essas espécies, o que é uma conclusão que
estes dados não sustentam. O que existe de fato é **incerteza sobre qual táxon entrou na produção**.

Não há dúvida sobre o que foi injetado no cavalo: foram serpentes reais, com veneno real, e esse
veneno entrou no pool. O que mudou foi o *nome*. Quando o pool de referência foi estabelecido,
"*Bothrops neuwiedi*" era uma espécie única com várias subespécies. Entre 2007 e 2011 revisões
taxonômicas elevaram essas subespécies a espécies plenas. Uma cobra rotulada
"*B. neuwiedi pauloensis*" na produção é hoje "*B. pauloensis*" — uma espécie que, lendo a bula ao
pé da letra, "não está no soro".

Consequência prática: para essas 7 espécies **não dá pra afirmar nem que estão nem que não estão
representadas no pool**, sem registros de procedência dos animais doadores do Butantan. Se uma
delas aparecer no topo da tabela direcional, isso pode ser artefato de nomenclatura e não biologia.

A referência cobre, portanto, 87,5% do pool declarado. Os 12,5% de *B. neuwiedi* ficam de fora
(limitação 7 abaixo).

(Mesma história, sentido inverso, com os gêneros: *Bothropoides* e *Rhinocerophis* foram criados em
2009 e depois majoritariamente revertidos. O UniProt já consolidou tudo de volta sob *Bothrops*
(taxid 8721), então uma consulta por gênero pega tudo, independente de como foi anotado na época.)

---

## Saída principal: tabela direcional

Uma linha por proteína de espécie fora da referência, ordenada por identidade crescente — o topo
são as proteínas **sem correspondente próximo no pool**.

| coluna | significado |
|---|---|
| `especie`, `rotulo` | espécie alvo e sua classificação |
| `subfamilia` | grupo de análise (ver abaixo) |
| `accession`, `proteina` | a proteína alvo |
| `melhor_match_no_pool`, `especie_do_match` | a proteína do pool mais parecida com ela |
| `identidade` | maior identidade contra **qualquer** proteína do pool, no mesmo grupo |
| `n_sequencias_da_especie_nessa_subfamilia` | **leia sempre junto com a identidade** |

### Por que direcional e não matriz espécie × espécie

A matriz com agregação por máximo não é uma métrica consistente: cada célula compara um par de
parálogos diferente, então as células não são comensuráveis entre si e aparecem relações
impossíveis (A≈B, B≈C, A≠C).

O caso concreto nestes dados, em `SVMP-PIII-cys-rich`: *B. atrox* tem duas proteínas. A
batroxrhagin dá **98,4%** contra o pool; a batroxstatin-1 dá **61,0%**. A matriz por máximo
reportaria *B. atrox* como 98% e **esconderia completamente** a proteína mal coberta — que é
exatamente o que a hipótese procura.

A pergunta real é direcional e por proteína: *"esta toxina específica tem correspondente próximo no
que o cavalo viu?"*. Uma espécie não é bem ou mal coberta em bloco; cada toxina dela é.

### A coluna `n` não é decorativa

Espécie com 1 sequência depositada parece divergente por falta de dado, não por biologia: o
parálogo que casaria bem pode simplesmente nunca ter sido sequenciado. *B. jararaca* tem 63
entradas no Swiss-Prot; *B. ammodytoides* tem 1. **Nenhuma linha da tabela deve ser lida sem olhar
o `n`.**

## Saída secundária: heatmaps — EXPLORATÓRIOS

Os PNGs continuam sendo gerados, mas servem só pra ter uma noção visual da estrutura de cada grupo.

> **Não leia os heatmaps linha contra linha.** Cada célula agrega parálogos pelo máximo, e células
> diferentes comparam proteínas diferentes. Valores de células distintas não são comparáveis entre
> si, e relações aparentemente contraditórias entre três espécies são esperadas, não um bug. Para
> qualquer leitura quantitativa, use `tabela_direcional.csv`.

---

## Decisões (opções consideradas e por quê)

### 1. Filtro de download: Swiss-Prot, gênero inteiro
Opções: (a) só revisadas (Swiss-Prot, 269 entradas); (b) revisadas + TrEMBL (773).
**Escolhido: (a).** TrEMBL triplica o volume mas inclui predições automáticas sem curadoria de
função nem anotação de cadeia e domínio — que é justamente o que esta análise usa. Mudar é trocar
`reviewed:true` nas duas consultas.

### 2. Agrupamento por **produto proteico**, não por entrada nem por subfamília

Este é o ponto que corrigiu o bug dos 7–13% de identidade em SVMP-P-II. A causa **não eram
fragmentos**: uma SVMP P-II é um precursor clivado em dois produtos — o domínio metaloprotease
(~200 aa) e uma **disintegrina** (~72 aa) liberada. O UniProt deposita ora o precursor com as duas
cadeias anotadas, ora só a disintegrina isolada (Moojecin, DisBa-01, batroxostatin, cotiarin,
jararacin — proteínas maduras completas, não fragmentos). Pegar "a cadeia mais longa" de cada
entrada rendia metaloprotease numas e disintegrina noutras, e alinhava as duas: metaloprotease de
zinco contra disintegrina é o mesmo erro de "não comparar entre famílias", acontecendo *dentro* de
uma subfamília.

Grupos de análise, cada um um produto proteico homólogo e de comprimento comparável:

| Grupo | Origem | n | espécies | do pool |
|---|---|---|---|---|
| `PLA2-D49` | cadeia madura, PLA2 grupo II Asp49 (catalítica) | 19 | 14 | 4 |
| `PLA2-K49` | cadeia madura, PLA2 grupo II Lys49 (miotóxica, sem catálise) | 14 | 9 | 3 |
| `SVSP` | cadeia madura, serinoprotease (dobra quimotripsina) | 15 | 8 | 3 |
| `SVMP-MP-domain` | `DOMAIN Peptidase M12B` de P-I + P-II + P-III | 18 | 9 | 2 |
| `SVMP-PIII-cys-rich` | domínio rico em cisteína da P-III (derivado) | 6 | 4 | 1 |
| `Disintegrina` | disintegrinas liberadas / depositadas isoladas | 8 | 7 | 3 |

**D49 e K49 separadas:** divergiram antes da especiação das serpentes atuais. Juntas, a matriz
mostraria o bloco D49-vs-K49 e esconderia o sinal entre espécies.

**Os três domínios catalíticos fundidos:** P-I, P-II e P-III têm o mesmo domínio M12B homólogo,
anotado com o mesmo comprimento (195–205 aa, mediana 197). Separá-los deixava cada grupo com uma
única espécie do pool como referência. A P-II é literalmente a P-I mais uma disintegrina no
precursor — a diferença é de arquitetura do precursor, não do domínio comparado.

**Cys-rich em grupo próprio:** o domínio rico em cisteína só existe na P-III, é grande (~122 aa) e
fica exposto na superfície, então é alvo de anticorpo relevante por si. Analisá-lo diluído no
domínio catalítico perderia essa informação.

**Não analisado:** o domínio disintegrin-*like* da P-III (87 aa). É homólogo às disintegrinas
liberadas, mas não é clivado, tem motivo diferente (D/ECD em vez de RGD) e tamanho diferente —
juntá-las no grupo `Disintegrina` repetiria o erro original em escala menor.

### 3. Por que não se compara entre grupos
PLA2, SVMP e SVSP **não são homólogas** — não descendem de um ancestral comum enquanto proteínas.
São dobras diferentes (PLA2: ~122 aa, 7 pontes dissulfeto; SVMP: metaloprotease de zinco, dobra
reprolisina; SVSP: dobra quimotripsina). Identidade entre proteínas não-homólogas é ruído: o
alinhador devolve sempre algum número (tipicamente 5–20%), mas ele mede o acaso, não parentesco.
O mesmo vale entre domínios de uma mesma SVMP: catalítico, disintegrina e cys-rich não são
homólogos entre si.

Biologicamente o argumento é idêntico: anticorpos reconhecem epítopos numa proteína específica.

### 4. Recorte: cadeia madura e limites de domínio
As entradas misturam precursores (de cDNA: sinal + pró-peptídeo + toxina) com proteína madura (de
sequenciamento). Nas SVMP o pró-domínio tem ~190 aa. Sem recorte, alinhar precursor contra madura
geraria gaps do tamanho da proteína.

Para PLA2 e SVSP uso a cadeia madura anotada (`CHAIN`). Para as SVMP uso `DOMAIN Peptidase M12B`
diretamente — mais estrito e uniforme que a cadeia (197 aa em todas), e evita misturar sistemas de
coordenadas. Uma entrada P-II foi descartada por ter a cadeia mas não o domínio anotado; aceitar um
fallback para a cadeia (202 aa) reintroduziria justamente a inconsistência que causou o bug.

Bônus biológico: a cadeia madura é o que o cavalo vê. Sinal e pró-peptídeo são clivados antes da
secreção e nunca viram antígeno.

<!-- shortcut: o domínio cys-rich é derivado como "fim do DOMAIN Disintegrin + 1 até o fim da
     CHAIN", porque o UniProt não tem feature própria pra ele. Confere nas 6 entradas (117-123 aa,
     o tamanho canônico). Trocar por leitura direta se o UniProt passar a anotar CYS-RICH. -->

### 5. Descarte de fragmentos e comprimento mínimo

**(a) Descartar tudo marcado como `Fragment` no UniProt.** Metade das entradas revisadas é
fragmento, algumas de 9 a 35 aa.

**(b) Comprimento mínimo = 0,9 × mediana do grupo.** Olhando a distribuição real *depois* de tirar
os fragmentos, o comprimento da toxina madura é praticamente canônico:

| grupo | comprimentos | menor ÷ mediana | corte |
|---|---|---|---|
| PLA2-D49 | 120–124 | 98,4% | 110 aa |
| PLA2-K49 | 121–122 | 100% | 109 aa |
| SVSP | 229–285 | 98,3% | 210 aa |
| SVMP-MP-domain | 195–205 | 99,0% | 177 aa |
| SVMP-PIII-cys-rich | 117–123 | 95,9% | 110 aa |
| Disintegrina | 69–78 | 94,5% | 66 aa |

O corte em 10% não é arbitrário: a dispersão biológica real é ≤5% abaixo da mediana, então 10% cai
numa faixa **vazia** da distribuição — nenhuma sequência real chega perto dele. Na prática a flag
`Fragment` faz todo o trabalho (**0 sequências caíram pelo comprimento**) e o corte é rede de
segurança para truncamentos que o UniProt não marcou. Os outliers longos (285 aa em SVSP) não são
afetados: o corte é um mínimo.

O corte anterior falhava porque tirava a mediana de *tudo*, fragmentos inclusos, o que puxava a
referência pra baixo — em SVMP-P-II a mediana era 78 aa.

### 6. Alinhamento e métrica
Needleman-Wunsch global par-a-par, BLOSUM62, gap -11/-1 (padrões do BLAST). Não uso MSA: a
identidade é intrinsecamente par-a-par e o MSA introduz viés próprio (incluir uma terceira
sequência muda o alinhamento das outras duas). Com ≤19 sequências por grupo, custo é irrelevante.

Identidade = `resíduos idênticos / colunas do alinhamento`, gaps incluídos no denominador —
definição do BLAST. Dividir pelo comprimento da sequência mais curta ignoraria diferença de
tamanho, que aqui é divergência real.

### 7. Ponderação pelas proporções do pool: **sensibilidade, não métrica**

A métrica principal é **sem ponderação**: maior identidade contra qualquer proteína do pool.

Rodei também uma versão ponderada — média das melhores identidades por espécie do pool, pesada
pela fração no veneno de imunização (jararaca 0,50; as outras 0,125; renormalizado sobre as
espécies presentes em cada grupo).

**Resultado: o ranking muda.** Spearman ρ = **0,824** entre os dois ordenamentos; das 10 proteínas
mais divergentes, **7 são as mesmas** e 3 trocam.

Por isso a ponderação **não** entra na métrica reportada — vira a limitação 6 abaixo. A relação
entre proporção na imunização e título de anticorpo específico não é linear (depende de
imunogenicidade de cada toxina, competição antigênica no pool e do protocolo de hiperimunização),
então ponderar por fração de veneno embutiria um modelo que não está validado. A coluna ponderada
fica em `sensibilidade_ponderacao.csv` para auditoria, não para citar.

---

## Teste de hipótese: região C-terminal miotóxica das PLA2-K49

`py teste_cterminal.py` → `saida/tabela_direcional_K49_cterminal.csv`

**Este é um teste de hipótese com resultado esperado declarado por escrito antes de rodar.**
O critério de aprovação e a previsão abaixo foram fixados antes de qualquer número existir, e
estão registrados aqui exatamente como foram formulados. O script não altera o pipeline
principal; usa cache próprio (`dados/pla2_k49_regiao.tsv`) e importa `bothrops.py` só para
reaproveitar o alinhador e a definição do pool.

### Hipótese

A identidade sobre a cadeia inteira não prevê o que a literatura mede: *B. brazili* (93–97% vs
pool) e *B. asper* (92–98%) têm falha miotóxica documentada, enquanto *B. atrox*, a mais
divergente em K49 (86–95%), tem letalidade e hemorragia neutralizadas. Proposta: nas PLA2-K49 a
identidade global **dilui o sinal**, porque só a região C-terminal responde pelo dano muscular.

### Previsão declarada antes de rodar

> A hipótese passa se **B. brazili e B. asper subirem** no ranking de divergência e
> **B. atrox descer**, ao trocar a cadeia inteira pela região C-terminal.

### Critério dos limites da região

**Anotação do UniProt**, não alinhamento contra referência:
`REGION "Important for membrane-damaging activities in eukaryotes and bacteria; heparin-binding"`.

As anotações **são consistentes**: convertidas para coordenadas da cadeia madura, as 13 entradas
anotadas caem todas em `105..117` (cadeias de 121 aa) ou `105..118` (122 aa) — início idêntico,
fim sempre 4 resíduos antes do C-terminal. As sequências extraídas são o motivo conhecido
(`KKYRYYLKPLCKK` é o peptídeo p115-129 da miotoxina II de *B. asper*), o que confirma a conversão
de forma independente.

Uma entrada (`P82114`, MjTX-I de *B. moojeni*, espécie do pool) não tem a anotação. Apliquei a
mesma regra (`105` → `fim-4`); a sequência resultante é `KKYKNNYLKPFCKK`, o motivo canônico — logo
é derivação verificável, não improviso. É o único caso, e vai marcado na coluna
`origem_limites` do CSV.

### Decisão metodológica: completude é avaliada sobre a região analisada

**O filtro de completude se aplica ao trecho que a análise usa, não à cadeia inteira.**

A primeira versão descartava toda entrada marcada como `Fragment` no UniProt, em qualquer
análise. Isso é o critério certo para a análise de cadeia inteira e o critério **errado** para
uma análise restrita a uma região: "fragmento" é uma propriedade relativa ao trecho que se vai
comparar. Uma sequência pode estar incompleta no N-terminal e completa na região C-terminal.

Na análise C-terminal o critério passa a ser: **a região miotóxica está presente inteira e sem
resíduos indeterminados (`X`)?**

Os dois casos que definem a regra, ambos marcados `Fragment` no UniProt:

| entrada | espécie | situação | decisão |
|---|---|---|---|
| `P0DUN6` | *B. neuwiedi urutu* (108 aa) | incompleta no N-terminal, mas termina em `...NKKYRYHLKPFCKK` — região C-terminal **inteira** | **aproveitada** na análise C-terminal; descartada na de cadeia inteira |
| `P0DUP9` | *B. marajoensis* (106 aa) | contém `XXX` (resíduos indeterminados) e corta antes do `CKK` final: `...YNKXXXYNYLKPF` | **descartada** nas duas |

Consequência prática: `P0DUN6` acrescenta *B. neuwiedi urutu* — espécie `taxonomia_ambigua`, do
grupo de maior interesse — ao teste C-terminal, de onde o critério antigo a excluía sem motivo.

A regra é geral, não uma exceção para esses accessions: a verificação é feita sobre a subsequência
extraída, em qualquer análise restrita a região.

### Resultado: **a hipótese NÃO passou**

| espécie | n | cadeia inteira | posto | C-terminal | posto |
|---|---|---|---|---|---|
| *B. asper* | 3 | 88,5 | 1º | **71,4** | 1º |
| *B. brazili* | 2 | 95,9 | 3º | **92,3** | 2º |
| *B. pirajai* | 2 | 97,5 | 5º | **92,3** | 2º |
| *B. atrox* | 1 | 95,1 | 2º | **100,0** | 4º |
| *B. leucurus* | 1 | 96,7 | 4º | **100,0** | 4º |
| *B. pauloensis* | 1 | 99,2 | 6º | **100,0** | 4º |

Pelas três condições declaradas: *brazili* subiu (3º→2º) ✔; *atrox* desceu (2º→4º) ✔;
***asper* não subiu** (1º→1º) ✘. A previsão era uma conjunção, então **não passou**.

O critério para *asper* era **intestável por construção**: *asper* já era a espécie mais
divergente pela cadeia inteira, não havia para onde subir. Isso deveria ter sido percebido ao
declarar a previsão, não depois de rodar.

### O problema mais sério que o resultado revela

A métrica C-terminal produz **apenas três valores distintos** — 71,4%, 92,3% e 100,0% — com
**7 das 10 proteínas empatadas em 100%**. Com uma janela de 13–14 resíduos, cada aminoácido vale
7,7% e não existe ranking: existem três baldes. O "92,3%" de *brazili* é **uma única substituição**
de resíduo em relação ao pool.

Portanto o teste **não tem poder para avaliar a hipótese**. A hipótese não foi refutada — ficou
**não testada**. Dizer que ela foi apoiada porque a ordem relativa das três espécies focais mudou
na direção prevista (`asper > atrox > brazili` virou `asper > brazili > atrox`) seria ler sinal em
um deslocamento de um ou dois resíduos dentro de uma métrica saturada.

Dois achados laterais, consistentes com a literatura mas igualmente frágeis:

- A região miotóxica de *B. atrox* (`KKYKNNYLKPFCKK`) é **idêntica** à de MjTX-I de *B. moojeni*,
  espécie do pool. Combina com a neutralização documentada de *atrox*.
- *B. asper* tem três K49 cobrindo de 71,4% a 100% nessa região — a cobertura dentro de uma mesma
  espécie é heterogênea, o que nenhuma métrica por espécie captura.

E um que contradiz: ***B. pirajai* empata com *B. brazili* em 92,3%** e não faz parte da hipótese.
Se *pirajai* não tiver falha miotóxica documentada, a métrica produz um falso positivo logo no
segundo lugar. Não verifiquei isso na literatura.

### O que faria um teste com poder

Nada disso se resolve alargando a janela, que seria inventar limites que a literatura não dá. As
rotas reais são: (a) comparar por propriedade físico-química dos resíduos (carga, hidrofobicidade)
em vez de identidade binária, já que a atividade da região é catiônica e depende de lisinas; (b)
usar mais sequências K49 por espécie, inclusive TrEMBL, para sair do `n=1`; ou (c) abandonar
sequência e usar dados de neutralização, que é o que a hipótese de fato prevê.

---

## Como D49 e K49 são distinguidos aqui (e por que não pela posição 49)

**Critério: o resíduo imediatamente seguinte à histidina catalítica**, localizado pelo motivo
conservado `CC..H[D/K]`. Não é a posição 49 contada sequencialmente.

Isso importa porque "Lys49" na literatura usa a **numeração convencional de PLA2** (Renetseder),
que é estrutural e não sequencial: inserções e deleções ao longo da evolução da família fazem a
contagem bruta escorregar. Validação nas 33 entradas revisadas e completas, cuja classe é curada:

| | D49 curadas (19) | K49 curadas (14) |
|---|---|---|
| resíduo na posição **49 sequencial** | `C` ×16, `D` ×3 | `C` ×14 |
| resíduo **após a His catalítica** | **`D` ×19** | **`K` ×14** |

A posição sequencial 49 **não discrimina nada** — é cisteína na maioria das duas classes. O
resíduo ancorado na His catalítica acerta 33/33, sem uma discordância. Esse resíduo cai na posição
sequencial 48 (29×), 49 (3×) ou 47 (1×), que é precisamente o deslocamento que a numeração
convencional existe para absorver.

Marcador secundário, mais fraco, usado só como confirmação: a alça de ligação de Ca²⁺.
`YGCNCG` aparece em 12/14 K49 e em nenhuma D49; `YGCYCG` em 17/19 D49 e em 1 K49. Indicativo,
não decisivo.

## Inconsistências encontradas em bases externas

Registradas aqui porque afetam quem reaproveitar este filtro, não porque afetam os resultados.

### `P0DMK1` — BmatTX-III, *Bothrops mattogrossensis* (UniProt)

Anotada na **subfamília K49**, mas o nome da entrada diz **"Asp49 PLA2"** e ela traz `EC 3.1.1.4`.
As duas coisas são incompatíveis: a característica definidora da K49 é a substituição Asp49→Lys,
que elimina a atividade catalítica — uma K49 não tem número EC de fosfolipase.

A classe **não é verificável pela sequência**: o fragmento tem 32 aa
(`DLWELAKMILKETGKNPLPSYGAYGCYCGWGG`) e não chega ao sítio catalítico. Mas três sinais
independentes apontam para D49 — o nome, o número EC e a alça `YGCYCG` — contra um só (a
anotação de família) apontando para K49.

Sem efeito nos resultados atuais: cai no filtro de completude. **Mas se esse filtro for
afrouxado, a entrada entra no grupo errado** e contamina a comparação K49 com uma D49.

Status: a ser reportado ao UniProt.

### `7M6C` / `A0A1L8D5Z7` — BATXPLA2, *Bothrops atrox* (PDB)

A estrutura cristalográfica 7M6C é descrita no PDB como "Basic phospholipase A2" com
**`EC 3.1.1.4`**, EC de enzima catalítica — o que uma K49 não é.

**Aqui a anotação do PDB é que está errada, não a sequência.** A sequência depositada em 7M6C é
idêntica à do UniProt e tem `CCSVHK`: lisina após a His catalítica, mais a alça `YGCNCG`. Dois
marcadores independentes, ambos K49.

O EC do PDB é herdado da descrição da família no depósito, não medido. A estrutura foi depositada
como caso de teste de um método automático de identificação de sequência
(*findMySequence*, IUCrJ 2022), não num estudo funcional desta proteína.

**Decisão: a entrada permanece classificada como K49.** Não é o mesmo caso do `P0DMK1` — lá a
sequência não permite decidir; aqui ela decide.

---

## O que isto NÃO permite concluir

1. **Não mede neutralização.** Identidade de sequência não é reatividade cruzada de anticorpos.
   Anticorpos reconhecem epítopos conformacionais na superfície; duas proteínas com 85% de
   identidade podem divergir justamente nos resíduos expostos, e duas com 60% podem compartilhar o
   epítopo imunodominante. A correlação existe na literatura, mas é frouxa. **Só ensaio de
   neutralização (ED50 em camundongo) ou imunoensaio responde isso.**

2. **Não diz o que está no veneno, nem em que quantidade.** O Swiss-Prot lista o que alguém
   sequenciou e depositou — não o proteoma do veneno. A abundância relativa, que domina o efeito
   clínico, não está aqui. Toxina muito divergente presente a 0,1% do veneno é irrelevante.

3. **O viés de amostragem é correlacionado com a hipótese.** As espécies mais sequenciadas são
   exatamente as do soro. Uma espécie pouco estudada parece divergente porque o parálogo que
   casaria bem nunca foi depositado — e isso enviesa **na direção da hipótese**. Daí a coluna `n`.

4. **A tabela cobre só o que foi depositado.** 49 linhas, contra ~30 espécies de *Bothrops* no
   Brasil. Espécie ausente da tabela não é espécie bem coberta: é espécie sem dados.

5. **Cobertura irregular entre grupos.** `SVMP-PIII-cys-rich` tem 1 espécie do pool como
   referência (só *jararaca*); `SVMP-MP-domain` tem 2. Nesses grupos "distância até o soro" é
   medida contra uma referência incompleta, e a identidade reportada é um **limite superior** da
   divergência real que o soro enfrenta.

6. **A ponderação pelo pool muda o ranking (ρ = 0,82) e não está resolvida.** Tratar jararaca
   (50% do pool) igual a moojeni (12,5%) é uma escolha, não um fato. Qual das duas ordenações está
   mais perto da realidade imunológica é uma pergunta em aberto — ver decisão 7.

7. **Faltam os 12,5% de *B. neuwiedi* na referência.** Não dá pra atribuir sequências do Swiss-Prot
   ao táxon que foi de fato usado na produção. A referência cobre 87,5% do pool declarado.

8. **Não há variação intraespecífica.** Veneno de *B. atrox* da Amazônia difere do do Pará; há
   variação ontogenética e geográfica grande em *Bothrops*. Cada linha trata a espécie como
   homogênea, o que ela não é.

9. **Não cobre o veneno inteiro.** Ficaram de fora LAAO, snaclecs, peptídeos potenciadores de
   bradicinina (44 entradas, a maior família do conjunto), CRISPs e o domínio disintegrin-like da
   P-III. Os grupos analisados dominam o efeito clínico botrópico, mas não são o veneno todo.

10. **Nada aqui é epidemiologia.** A tabela não sabe quantas picadas cada espécie causa. Espécie
    muito divergente e rara é um problema menor que uma moderadamente divergente e muito comum.
