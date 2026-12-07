import pandas as pd

# 1. Wczytaj ClinVar
df = pd.read_csv("clinvar.tsv", sep="\t", index_col=False)

# 2. Podział na grupy
def group(c):
    c = str(c).lower()
    if "conflicting" in c or "not provided" in c:
        return None
    if "uncertain" in c or "vus" in c:
        return "VUS"
    if "pathogenic" in c and "benign" not in c:
        return "pathogenic"
    if "benign" in c and "pathogenic" not in c:
        return "benign"
    return None

df["group"] = df["Germline classification"].apply(group)
df = df.dropna(subset=["group"]).copy()

# 3. Zmiana aminokwasu z kolumny Name, np. Tyr1863Cys
df["aa_change"] = df["Name"].str.extract(r"\(p\.([A-Za-z]{3}\d+[A-Za-z]{3})\)")
df = df.dropna(subset=["aa_change"]).copy()

# 4. Zamiana na zapis jednoliterowy (Y1863C), jak w AlphaMissense
three_to_one = {
    "Ala":"A","Arg":"R","Asn":"N","Asp":"D","Cys":"C","Gln":"Q","Glu":"E",
    "Gly":"G","His":"H","Ile":"I","Leu":"L","Lys":"K","Met":"M","Phe":"F",
    "Pro":"P","Ser":"S","Thr":"T","Trp":"W","Tyr":"Y","Val":"V"
}

def to_one_letter(aa):
    ref, pos, alt = aa[:3], aa[3:-3], aa[-3:]
    if ref not in three_to_one or alt not in three_to_one:
        return None
    return three_to_one[ref] + pos + three_to_one[alt]

df["protein_variant"] = df["aa_change"].apply(to_one_letter)
df = df.dropna(subset=["protein_variant"]).copy()

# 5. Dołącz wyniki AlphaMissense
am = pd.read_csv("alphamissense_brca1.tsv", sep="\t")
merged = df.merge(
    am[["protein_variant", "am_pathogenicity", "am_class"]],
    on="protein_variant", how="left"
)

print("Wierszy po połączeniu:", len(merged))
print("Bez wyniku AlphaMissense:", merged["am_pathogenicity"].isna().sum())
print(merged.groupby("group")["am_pathogenicity"].describe())

merged.to_csv("brca1_merged.tsv", sep="\t", index=False)