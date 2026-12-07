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
