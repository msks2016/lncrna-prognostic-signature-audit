
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

fig, ax = plt.subplots(figsize=(10, 7.8))
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")

BLUE = "#1F4E79"; FILL = "#EAF1F8"

def box(x0, y0, x1, y1, title, body=None, ts=11, bs=9.5):
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0.6,rounding_size=1.6",
                                fc=FILL, ec=BLUE, lw=1.7, zorder=2))
    if body:
        ax.text((x0 + x1) / 2, y1 - 2.6, title, ha="center", va="top", fontsize=ts, fontweight="bold", color="#111111", zorder=3)
        ax.text((x0 + x1) / 2, (y0 + y1) / 2 - 1.6, body, ha="center", va="center", fontsize=bs, color="#222222", zorder=3, linespacing=1.45)
    else:
        ax.text((x0 + x1) / 2, (y0 + y1) / 2, title, ha="center", va="center", fontsize=ts, fontweight="bold", color="#111111", zorder=3)

def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=14,
                                 lw=1.3, color="#555555", zorder=1))

box(3, 84, 55, 98, "Records identified (n = 1079)", "PubMed (n = 319)\nScopus (n = 376)\nWeb of Science (n = 384)")
box(3, 66, 55, 78, "Full texts sought\n(unique records, n = 429)")
box(3, 49, 55, 60, "Full texts assessed for eligibility\n(n = 422)")
box(3, 31, 55, 42.5, "Signatures included\n(n = 243)")
box(3, 12, 55, 27, "Signatures analysed (n = 242)", "912 distinct lncRNAs\n2105 lncRNA-signature uses")

box(60, 82, 98, 92, "Duplicate records removed\n(n = 650)")
box(60, 53, 98, 63, "Full texts not retrieved\n(n = 7)")
box(60, 22, 98, 46, "Excluded after assessment\n(n = 179)", "No prognostic lncRNA signature (n = 51)\nNot an lncRNA-only signature (n = 47)\nNot LUAD-specific or other disease (n = 47)\nReview, database, notice or duplicate (n = 24)\nSignature list not available (n = 6)\nConference abstract only (n = 4)", bs=9.2)

arrow(29, 84, 29, 78)
arrow(55, 88, 60, 87)
arrow(29, 66, 29, 60)
arrow(55, 58, 60, 58)
arrow(29, 49, 29, 42.5)
arrow(55, 43, 60, 41)
arrow(29, 31, 29, 27)

ax.text(3, 6.5, "One of the 243 included signatures mapped to fewer than two lncRNAs and was not analysed.",
        ha="left", va="center", fontsize=9, color="#444444", style="italic")

plt.tight_layout()
base = "/Users/apple/Desktop/DSH/MHENCR/docs/SUBMISSION_FINAL/figures/Figure1_PRISMA"
plt.savefig(base + ".pdf", facecolor="white")
plt.savefig(base + ".png", dpi=300, facecolor="white")
print("fig1 written")
