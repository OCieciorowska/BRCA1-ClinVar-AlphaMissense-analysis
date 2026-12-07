import pandas as pd
import matplotlib.pyplot as plt

m = pd.read_csv("brca1_merged.tsv", sep="\t")
m["pos"] = m["protein_variant"].str[1:-1].astype(int)

colors = {"benign": "tab:blue", "VUS": "lightgray", "pathogenic": "tab:red"}

fig, ax = plt.subplots(figsize=(14, 5))

# domeny BRCA1 (przybliżone pozycje)
domains = [(24, 65, "RING"), (1391, 1424, "PALB2"), (1646, 1859, "BRCT")]
for start, end, name in domains:
    ax.axvspan(start, end, color="gold", alpha=0.25)
    ax.text((start + end) / 2, 1.04, name, ha="center", fontsize=10)

# VUS najpierw (tło), potem znane warianty na wierzchu
for g in ["VUS", "benign", "pathogenic"]:
    d = m[m["group"] == g]
    ax.scatter(d["pos"], d["am_pathogenicity"], s=12, alpha=0.6,
               color=colors[g], label=f"{g} (n={len(d)})")

ax.axhline(0.564, ls="--", color="black", lw=0.8)
ax.axhline(0.34, ls="--", color="black", lw=0.8)
ax.set_xlabel("Pozycja aminokwasu w BRCA1")
ax.set_ylabel("AlphaMissense pathogenicity")
ax.set_title("Wyniki AlphaMissense wzdłuż białka BRCA1")
ax.set_ylim(0, 1.1)
ax.legend(loc="center left")
plt.tight_layout()
plt.savefig("brca1_along_gene.png", dpi=200)
plt.show()