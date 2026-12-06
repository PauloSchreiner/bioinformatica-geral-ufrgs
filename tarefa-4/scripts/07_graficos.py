import pandas as pd, matplotlib.pyplot as plt

df = pd.read_csv("results/poses.csv")
CUT = 2.0    # criterio classico de sucesso em redocking

reg = []
for (sf, mode, seed), g in df.groupby(["scoring", "mode", "seed"]):
    g = g.sort_values("rank")
    best = g.loc[g.rmsd.idxmin()]                 # a pose mais proxima do cristal
    reg.append(dict(
        scoring=sf, mode=mode, seed=seed,
        rank_melhor_rmsd=int(best["rank"]),       # em que posicao do ranking ela caiu
        rmsd_melhor=best["rmsd"],
        rmsd_top1=float(g.iloc[0]["rmsd"]),       # RMSD da pose que o Vina elegeu
        energia_top1=float(g.iloc[0]["energy"]),
        sucesso_top1=bool(g.iloc[0]["rmsd"] < CUT),
        sucesso_top5=bool((g[g["rank"] <= 5]["rmsd"] < CUT).any()),
        sucesso_top10=bool((g[g["rank"] <= 10]["rmsd"] < CUT).any()),
    ))
reg = pd.DataFrame(reg)
reg.to_csv("results/por_corrida.csv", index=False)
print(reg.to_string(index=False))

cond = reg.assign(cond=reg.scoring + "/" + reg["mode"])

# GRAFICO 1 - o que a tarefa pede: pose de menor RMSD dentro do top-N
res = pd.DataFrame({
    "top1":  cond.groupby("cond").apply(lambda g: (g.rank_melhor_rmsd <= 1).sum()),
    "top5":  cond.groupby("cond").apply(lambda g: (g.rank_melhor_rmsd <= 5).sum()),
    "top10": cond.groupby("cond").apply(lambda g: (g.rank_melhor_rmsd <= 10).sum()),
})
res.to_csv("results/acerto_ranking.csv")
ax = res.plot(kind="bar", figsize=(7, 4.2), rot=0, edgecolor="black")
ax.set_ylabel("corridas (de 5)"); ax.set_ylim(0, 5.4); ax.set_xlabel("")
ax.set_title("Pose de menor RMSD dentro do top-N ranqueado por energia")
ax.legend(title=None, frameon=False)
plt.tight_layout(); plt.savefig("figures/01_acerto_topN.png", dpi=200); plt.close()

# GRAFICO 2 - funil: a funcao de escore discrimina pose certa de pose errada?
modes = sorted(df["mode"].unique())
fig, axs = plt.subplots(1, len(modes), figsize=(4.2*len(modes), 4), sharex=True, sharey=True)
axs = [axs] if len(modes) == 1 else list(axs)
for ax, mode in zip(axs, modes):
    for sf, g in df[df["mode"] == mode].groupby("scoring"):
        ax.scatter(g.rmsd, g.energy, s=16, alpha=.65, label=sf)
    ax.axvline(CUT, ls="--", lw=1, c="grey")
    ax.set_title(f"ligante: {mode}"); ax.set_xlabel("RMSD vs. cristal (Å)")
axs[0].set_ylabel("energia de ligação (kcal/mol)"); axs[0].legend(frameon=False)
plt.tight_layout(); plt.savefig("figures/02_energia_vs_rmsd.png", dpi=200); plt.close()

# GRAFICO 3 - reprodutibilidade entre as 5 sementes
ax = cond.pivot_table(index="seed", columns="cond", values="rmsd_top1").plot(
        kind="bar", figsize=(8, 4.2), rot=0, edgecolor="black")
ax.axhline(CUT, ls="--", lw=1, c="grey")
ax.set_ylabel("RMSD da pose top-1 (Å)"); ax.set_xlabel("semente")
ax.legend(title=None, frameon=False, ncol=2)
plt.tight_layout(); plt.savefig("figures/03_rmsd_top1_por_semente.png", dpi=200)
print("\nfiguras em figures/")
