import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.metrics import roc_auc_score

m = pd.read_csv("brca1_merged.tsv", sep="\t")

# --- 1. Jak dobrze AlphaMissense rozdziela pathogenic od benign? ---
known = m[m["group"].isin(["pathogenic", "benign"])]
auc = roc_auc_score(known["group"] == "pathogenic", known["am_pathogenicity"])
print(f"AUC (pathogenic vs benign): {auc:.3f}")

# --- 2. Wykres ---
order = ["benign", "VUS", "pathogenic"]
fig, ax = plt.subplots(1, 2, figsize=(12, 5))

sns.boxplot(data=m, x="group", y="am_pathogenicity", order=order, ax=ax[0])
sns.stripplot(data=m, x="group", y="am_pathogenicity", order=order,
              color="black", alpha=0.15, size=2, ax=ax[0])
ax[0].set_title("AlphaMissense score wg klasyfikacji ClinVar (BRCA1)")
ax[0].set_xlabel("")
ax[0].set_ylabel("AlphaMissense pathogenicity")

for g in order:
    sns.kdeplot(m[m["group"] == g]["am_pathogenicity"], label=g,
                fill=True, alpha=0.3, ax=ax[1], clip=(0, 1))
ax[1].set_title("Rozkład wyników")
ax[1].set_xlabel("AlphaMissense pathogenicity")
ax[1].legend()

plt.tight_layout()
plt.savefig("brca1_alphamissense.png", dpi=200)
plt.show()

# --- 3. Ranking wariantów VUS ---
vus = (m[m["group"] == "VUS"]
       .drop_duplicates(subset="protein_variant")   # ta sama zmiana aminokwasu może mieć kilka wierszy
       .sort_values("am_pathogenicity", ascending=False))

n_path = (vus["am_class"] == "pathogenic").sum()
print("Warianty VUS sklasyfikowane przez AlphaMissense jako pathogenic:", n_path, "z", len(vus))
print(vus["am_class"].value_counts())

top = vus[["Name", "protein_variant", "am_pathogenicity", "am_class",
           "Germline review status"]].head(30)
print(top.to_string(index=False))

vus[["Name", "protein_variant", "am_pathogenicity", "am_class",
     "Germline review status"]].to_csv("vus_ranking.csv", index=False)