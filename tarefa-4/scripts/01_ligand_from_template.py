from rdkit import Chem
from rdkit.Chem import AllChem

# 1. ligante do cristal: coordenadas certas, quimica ausente
xtal = Chem.MolFromPDBFile("prep/1mi3_ligand_xtal.pdb", removeHs=False, sanitize=False)
# 2. template do CCD: quimica certa, coordenadas irrelevantes
tmpl = Chem.MolFromMolFile("data/NAD_ideal.sdf", removeHs=True)
assert xtal is not None and tmpl is not None, "falha ao ler um dos arquivos"

# 3. casa os dois: ordens de ligacao do template + coordenadas do cristal
xtal_noh = Chem.RemoveHs(xtal, sanitize=False)
mol = AllChem.AssignBondOrdersFromTemplate(tmpl, xtal_noh)
Chem.SanitizeMol(mol)

# 4. hidrogenios em posicoes geometricamente plausiveis
mol = Chem.AddHs(mol, addCoords=True)
mol.SetProp("_Name", "NAD_1MI3_xtal")
Chem.MolToMolFile(mol, "prep/1mi3_ligand.sdf")

noh = Chem.RemoveHs(mol)
print("atomos com H:", mol.GetNumAtoms(), "| atomos pesados:", noh.GetNumAtoms())
print("ligacoes rotacionaveis (Lipinski):", Chem.rdMolDescriptors.CalcNumRotatableBonds(noh))
print("carga formal total:", Chem.GetFormalCharge(noh))
print("SMILES:", Chem.MolToSmiles(noh))
