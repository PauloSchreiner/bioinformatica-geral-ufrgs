import glob, os
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolAlign

# referencia: o ligante cristalografico, sem H, grafo canonico para validacao
ref = Chem.RemoveHs(Chem.MolFromMolFile("prep/1mi3_ligand.sdf", removeHs=False))
ref_smi = Chem.MolToSmiles(ref)

def energias(pdbqt):
    """as energias ficam nas linhas REMARK VINA RESULT, na mesma ordem das poses"""
    return [float(l.split()[3]) for l in open(pdbqt)
            if l.startswith("REMARK VINA RESULT")]

rows = []
for sdf in sorted(glob.glob("docking/out/*.sdf")):
    tag = os.path.basename(sdf)[:-4]
    sf, mode, seed = tag.split("_")
    seed = int(seed.replace("seed", ""))
    es = energias(sdf.replace(".sdf", ".pdbqt"))

    for i, pose in enumerate(Chem.SDMolSupplier(sdf, removeHs=True)):
        if pose is None:
            print(f"  [aviso] pose {i+1} de {tag} nao foi lida"); continue
        pose = Chem.RemoveHs(pose)
        if Chem.MolToSmiles(pose) != ref_smi:
            print(f"  [aviso] grafo diferente da referencia em {tag} pose {i+1}"); continue
        rows.append(dict(
            scoring=sf, mode=mode, seed=seed,
            rank=i+1,                                  # ordem = ranking por energia
            energy=es[i] if i < len(es) else None,
            rmsd=rdMolAlign.CalcRMS(pose, ref),        # simetrico, SEM alinhamento
        ))

df = pd.DataFrame(rows).sort_values(["scoring", "mode", "seed", "rank"])
df.to_csv("results/poses.csv", index=False)
print(df.groupby(["scoring", "mode"]).agg(
    n_poses=("rmsd", "size"),
    rmsd_minimo=("rmsd", "min"),
    energia_melhor=("energy", "min")))
