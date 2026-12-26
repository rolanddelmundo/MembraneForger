"""Compare one chain's .itp with a reference .itp term by term, by resnr:atom names (order and atom indices ignored).
usage: python compare_chain_itp.py NEW.itp REFERENCE.itp   (exit 1 when anything differs)"""
import sys
from collections import Counter

NBODY = {"bonds": 2, "pairs": 2, "angles": 3, "dihedrals": 4, "cmap": 5, "dihedral_restraints": 4}


def terms(path):
    names, out, section = {}, {"atoms": Counter()}, ""
    for raw in open(path):
        s = raw.split(";", 1)[0].strip()
        if not s or s.startswith("#"):
            continue
        if s.startswith("["):
            section = s.strip("[] \t")
            continue
        f = s.split()
        if section == "atoms":
            names[f[0]] = f"{f[2]}:{f[4]}"
            out["atoms"][(names[f[0]], f[3], f[1], round(float(f[6]), 5), round(float(f[7]), 3))] += 1
        elif section in NBODY:
            n = NBODY[section]
            key, params = tuple(names[i] for i in f[:n]), tuple(f[n:])
            if not (section == "dihedrals" and f[4] == "2"):   # impropers keep their atom order
                key = min(key, key[::-1])
            out.setdefault(section, Counter())[(key, params)] += 1
    return out


new, ref = terms(sys.argv[1]), terms(sys.argv[2])
different = False
for section in sorted(set(new) | set(ref)):
    a, b = new.get(section, Counter()), ref.get(section, Counter())
    extra, lost = a - b, b - a
    different |= bool(extra or lost)
    print(f"{section}: new {sum(a.values())}, reference {sum(b.values())}, only new {sum(extra.values())}, only reference {sum(lost.values())}")
    for label, group in (("only new", extra), ("only reference", lost)):
        for row in list(group)[:12]:
            print("   ", label, row)
print("DIFFERENT" if different else "IDENTICAL")
sys.exit(different)
