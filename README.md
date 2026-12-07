# Warianty missense w BRCA1: czy AlphaMissense pomaga klasyfikować warianty o niepewnym znaczeniu (VUS)?

Mały projekt bioinformatyczny, w którym sprawdzam, jak dobrze predyktor patogenności AlphaMissense
rozdziela znane warianty patogenne i łagodne missense w genie **BRCA1** (dane z ClinVar)
oraz używam go do uszeregowania wariantów o niepewnym znaczeniu (VUS), które warto sprawdzić dokładniej.

## Pytanie

Spośród wariantów missense, których lekarze nie potrafią jeszcze sklasyfikować (VUS),
które wyglądają na najbardziej prawdopodobne przyczyny choroby?

## Podsumowanie wyników

- **AUC = 0,95** dla rozdzielenia wariantów patogennych od łagodnych (wynik AlphaMissense).
- Dane po filtrowaniu: 467 rekordów łagodnych, 235 patogennych i 1966 VUS (1925 unikalnych zmian aminokwasowych VUS).
- Spośród 1925 unikalnych VUS AlphaMissense klasyfikuje **207 jako patogenne**, 108 jako niejednoznaczne i 1610 jako łagodne.
- Najwyżej oceniane VUS skupiają się w domenie RING, regionie wiążącym PALB2 i domenie BRCT,
  a wiele z nich to zamiany na prolinę, które zwykle zaburzają strukturę białka.
- Niewielka grupa wariantów uznanych w ClinVar za patogenne dostaje niski wynik. Możliwe wyjaśnienie:
  AlphaMissense ocenia tylko skutek dla białka i nie widzi wpływu na splicing.

![Rozkład wyników](brca1_alphamissense.png)
![Wyniki wzdłuż białka BRCA1](brca1_along_gene.png)

## Dane

| Źródło | Co | Uwagi |
|---|---|---|
| [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) | Warianty missense BRCA1 (`BRCA1[gene]`, filtr: Molecular consequence = missense), pobranie w formacie tabelarycznym | Pobrano 7 grudnia 2026 jako `clinvar.tsv` (6506 rekordów) |
| [AlphaMissense](https://zenodo.org/records/10813168) | `AlphaMissense_aa_substitutions.tsv.gz` (wszystkie zamiany aminokwasów, ok. 1,1 GB) | Nie jest dołączony do repozytorium. Podzbiór dla BRCA1 (UniProt `P38398`) jest w `alphamissense_brca1.tsv` |

## Metoda

1. **Podział wariantów ClinVar** według klasyfikacji germinalnej:
   - patogenne = Pathogenic, Likely pathogenic, Pathogenic/Likely pathogenic
   - łagodne = Benign, Likely benign, Benign/Likely benign
   - VUS = Uncertain significance (oraz VUS-mid)
   - pominięte: Conflicting classifications, not provided
2. **Wyciągnięcie zmiany aminokwasu** z nazwy wariantu (np. `p.Tyr1863Cys`) i zamiana na zapis
   jednoliterowy (`Y1863C`), zgodny z AlphaMissense.
3. **Połączenie** z wynikami AlphaMissense (`am_pathogenicity`, od 0 do 1) po zmianie białkowej.
   Oba źródła używają kanonicznego białka BRCA1 (1863 aa), więc numeracja jest zgodna.
4. **Ocena**: rozkłady wyników w grupach i AUC krzywej ROC (patogenne vs łagodne).
5. **Ranking VUS** według wyniku AlphaMissense i eksport shortlisty.

Klasy AlphaMissense: `benign` (< 0,34), `ambiguous`, `pathogenic` (> 0,564).

## Zawartość repozytorium

| Plik | Opis |
|---|---|
| `genom.py` | Wczytuje ClinVar, dzieli warianty na grupy, zamienia zapis, łączy z AlphaMissense, zapisuje `brca1_merged.tsv` |
| `plot.py` | AUC, wykres pudełkowy i rozkładu, ranking VUS (`vus_ranking.csv`) |
| `gene_plot.py` | Wyniki wzdłuż białka BRCA1 z zaznaczonymi domenami |
| `clinvar.tsv` | Eksport z ClinVar |
| `alphamissense_brca1.tsv` | Predykcje AlphaMissense tylko dla BRCA1 |
| `vus_ranking.csv` | Wszystkie unikalne VUS uszeregowane według wyniku |

## Jak powtórzyć analizę

```bash
pip install pandas matplotlib seaborn scikit-learn
```

1. Pobierz `AlphaMissense_aa_substitutions.tsv.gz` z [Zenodo](https://zenodo.org/records/10813168)
   do folderu projektu (najlepiej poza folderami synchronizowanymi z iCloud, bo pobieranie może się urwać).
2. Wyciągnij BRCA1 (macOS; na Linuksie użyj `zcat` zamiast `gzcat`):
   ```bash
   (gzcat AlphaMissense_aa_substitutions.tsv.gz | grep -m1 "^uniprot_id"; \
    gzcat AlphaMissense_aa_substitutions.tsv.gz | grep "^P38398") > alphamissense_brca1.tsv
   ```
3. Uruchom analizę:
   ```bash
   python3 genom.py
   python3 plot.py
   python3 gene_plot.py
   ```

## Ograniczenia

- AlphaMissense przewiduje skutek tylko dla **białka**. Warianty działające przez splicing
  lub inne mechanizmy mogą zostać pominięte.
- Klasyfikacje w ClinVar nie są idealnym wzorcem, a część mogła powstać z użyciem predykcji
  komputerowych, więc AUC może być lekko zawyżone.
- Warianty z sprzecznymi klasyfikacjami zostały wykluczone, co usuwa wiele przypadków granicznych.
- Granice domen na wykresie wzdłuż genu są przybliżone.
- Oceniono tylko jeden predyktor. Naturalnym kolejnym krokiem jest porównanie z drugim (np. REVEL).

## Zastrzeżenie

To projekt edukacyjny. Predykcje **nie są poradą medyczną** i nie wolno ich używać do decyzji klinicznych.

## Źródła i licencje

- Cheng J. i in. *Accurate proteome-wide missense variant effect prediction with AlphaMissense.* Science (2023).
  Predykcje AlphaMissense: © DeepMind, licencja [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Landrum M.J. i in. *ClinVar.* Nucleic Acids Research. Dane z NCBI ClinVar.


# ENG: BRCA1 missense variants: can AlphaMissense help classify variants of uncertain significance?

A small bioinformatics project that checks how well the AlphaMissense pathogenicity predictor
separates known pathogenic from known benign **BRCA1** missense variants in ClinVar,
and uses it to rank variants of uncertain significance (VUS) for closer inspection.

## Question

Of the missense variants that clinicians cannot yet classify (VUS), which ones look most likely to cause disease?

## Summary of results

- **AUC = 0.95** for separating pathogenic from benign variants (AlphaMissense score).
- Dataset after filtering: 467 benign, 235 pathogenic and 1,966 VUS records (1,925 unique VUS amino-acid changes).
- Of the 1,925 unique VUS, AlphaMissense classifies **207 as pathogenic**, 108 as ambiguous and 1,610 as benign.
- The highest-scoring VUS cluster in the RING domain, the PALB2-binding region and the BRCT domain,
  and many are proline substitutions, which are typically disruptive to protein structure.
- A small group of ClinVar-pathogenic variants gets a low score. A plausible reason is that
  AlphaMissense only looks at the protein and cannot see effects on splicing.

![Score distribution](brca1_alphamissense.png)
![Scores along the BRCA1 protein](brca1_along_gene.png)

## Data

| Source | What | Notes |
|---|---|---|
| [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) | BRCA1 missense variants (`BRCA1[gene]`, filter: Molecular consequence = missense), tabular download | Downloaded 7 Dec 2026 as `clinvar.tsv` (6,506 records) |
| [AlphaMissense](https://zenodo.org/records/10813168) | `AlphaMissense_aa_substitutions.tsv.gz` (all amino-acid substitutions, ~1.1 GB) | Not included in this repo. BRCA1 subset (UniProt `P38398`) is in `alphamissense_brca1.tsv` |

## Method

1. **Group ClinVar variants** by germline classification:
   - pathogenic = Pathogenic, Likely pathogenic, Pathogenic/Likely pathogenic
   - benign = Benign, Likely benign, Benign/Likely benign
   - VUS = Uncertain significance (and VUS-mid)
   - excluded: Conflicting classifications, not provided
2. **Extract the amino-acid change** from the variant name (e.g. `p.Tyr1863Cys`) and convert it to
   one-letter notation (`Y1863C`) to match AlphaMissense.
3. **Join** with AlphaMissense scores (`am_pathogenicity`, 0 to 1) on the protein change.
   Both resources use the canonical BRCA1 protein (1,863 aa), so numbering is consistent.
4. **Evaluate**: score distributions per group and ROC AUC (pathogenic vs benign).
5. **Rank VUS** by AlphaMissense score and export a shortlist.

AlphaMissense classes: `benign` (< 0.34), `ambiguous`, `pathogenic` (> 0.564).

## Repository contents

| File | Purpose |
|---|---|
| `genom.py` | Loads ClinVar, groups variants, converts notation, merges with AlphaMissense, writes `brca1_merged.tsv` |
| `plot.py` | AUC, boxplot and density plot, VUS ranking (`vus_ranking.csv`) |
| `gene_plot.py` | Scores plotted along the BRCA1 protein with domains marked |
| `clinvar.tsv` | ClinVar export |
| `alphamissense_brca1.tsv` | AlphaMissense predictions for BRCA1 only |
| `vus_ranking.csv` | All unique VUS ranked by score |

## How to reproduce

```bash
pip install pandas matplotlib seaborn scikit-learn
```

1. Download `AlphaMissense_aa_substitutions.tsv.gz` from [Zenodo](https://zenodo.org/records/10813168)
   into the project folder (store it outside iCloud-synced folders, or the download may be truncated).
2. Extract BRCA1 (macOS; on Linux use `zcat` instead of `gzcat`):
   ```bash
   (gzcat AlphaMissense_aa_substitutions.tsv.gz | grep -m1 "^uniprot_id"; \
    gzcat AlphaMissense_aa_substitutions.tsv.gz | grep "^P38398") > alphamissense_brca1.tsv
   ```
3. Run the analysis:
   ```bash
   python3 genom.py
   python3 plot.py
   python3 gene_plot.py
   ```

## Limitations

- AlphaMissense predicts the effect on the **protein** only. Variants acting through splicing or other
  mechanisms can be missed.
- ClinVar labels are not a perfect ground truth, and some may themselves rely on computational predictions,
  so the AUC may be slightly optimistic.
- Variants with conflicting classifications were excluded, which removes many borderline cases.
- Domain boundaries in the gene plot are approximate.
- Only one predictor was evaluated. Comparing with a second predictor (e.g. REVEL) is a natural next step.

## Disclaimer

This is an educational project. Predictions are **not medical advice** and must not be used for clinical decisions.

## References and licences

- Cheng J. et al. *Accurate proteome-wide missense variant effect prediction with AlphaMissense.* Science (2023).
  AlphaMissense predictions are © DeepMind, licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Landrum M.J. et al. *ClinVar.* Nucleic Acids Research. Data from NCBI ClinVar.
