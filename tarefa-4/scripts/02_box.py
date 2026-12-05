import numpy as np
from rdkit import Chem

m = Chem.MolFromMolFile("prep/1mi3_ligand.sdf", removeHs=True)
xyz = m.GetConformer().GetPositions()

center = xyz.mean(axis=0)
span   = xyz.max(axis=0) - xyz.min(axis=0)
pad    = 8.0                      # margem para o ligante poder girar e transladar
size   = np.ceil(span + 2*pad)

print("center  : %.3f %.3f %.3f" % tuple(center))
print("extensao: %.1f %.1f %.1f  (bounding box do ligante)" % tuple(span))
print("box_size: %.0f %.0f %.0f" % tuple(size))
print("volume  : %.0f A^3  (caixa 20^3 da aula = 8000 A^3)" % np.prod(size))
