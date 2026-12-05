import sys

src, dst = sys.argv[1], sys.argv[2]
atoms, head = [], []
for line in open(src):
    if line.startswith(("ATOM", "HETATM")):
        atoms.append(line)                      # guarda os atomos na ordem original
    elif line.startswith(("REMARK", "MODEL", "COMPND")):
        head.append(line)
    # ROOT / ENDROOT / BRANCH / ENDBRANCH / TORSDOF: descartados e reescritos abaixo

with open(dst, "w") as out:
    out.writelines(head)
    out.write("ROOT\n")                         # todos os atomos num unico fragmento rigido
    out.writelines(atoms)
    out.write("ENDROOT\n")
    out.write("TORSDOF 0\n")                    # zero graus de liberdade torsionais

print(f"{dst}: {len(atoms)} atomos, 0 torsoes ativas")
