"""CYSM (S-geranylgeranyl cysteine methyl ester): CYSG with the CHARMM36 methylated C terminus, last residue of its chain."""
import tempfile
import unittest
from pathlib import Path

from .common import FORCEFIELD, mf


def rtp_entry(name):
    """({atom: (type, charge)}, {bonds}, [impropers]) of one merged.rtp residue."""
    text = (FORCEFIELD / "charmm36.ff" / "merged.rtp").read_text()
    block = text[text.index(f"\n[ {name} ]"):].split("\n[ ", 2)[1]
    atoms, bonds, impropers, section = {}, set(), [], ""
    for line in block.splitlines()[1:]:
        f = line.split(";", 1)[0].split()
        if f[:1] == ["["]:
            section = f[1]
        elif section == "atoms" and len(f) == 4:
            atoms[f[0]] = (f[1], float(f[2]))
        elif section == "bonds" and len(f) == 2:
            bonds.add(tuple(sorted(f)))
        elif section == "impropers" and len(f) == 4:
            impropers.append(tuple(f))
    return atoms, bonds, impropers


def ct1_patch():
    """{atom: (type, charge)} of PRES CT1 in the CHARMM36 protein RTF."""
    text = (FORCEFIELD / "protein_parameters" / "top_all36_prot.rtf").read_text()
    rows = [line.split() for line in text[text.index("PRES CT1 "):].split("DELETE", 1)[0].splitlines()]
    return {f[1]: (f[2], float(f[3])) for f in rows if f[:1] == ["ATOM"]}


class MethylEster(unittest.TestCase):
    def test_entry_is_cysg_with_the_charmm_ct1_patch(self):
        (cysg, bonds_g, _), (cysm, bonds_m, impropers), patch = rtp_entry("CYSG"), rtp_entry("CYSM"), ct1_patch()
        names = {"OT1": "O", "OT2": "OM", "CT": "CM", "HT1": "HM1", "HT2": "HM2", "HT3": "HM3"}
        self.assertEqual(cysm, {**cysg, **{names.get(a, a): row for a, row in patch.items()}})
        self.assertAlmostEqual(sum(q for _, q in cysm.values()), 0.0, places=6)
        self.assertEqual(bonds_m - bonds_g, {("C", "OM"), ("CM", "OM"), ("CM", "HM1"), ("CM", "HM2"), ("CM", "HM3")})
        self.assertEqual(bonds_g - bonds_m, {("+N", "C")})
        self.assertEqual(impropers, [("N", "-C", "CA", "HN"), ("C", "CA", "OM", "O")])   # planar amide and ester

    def test_hydrogen_rows_cover_every_hydrogen(self):
        with tempfile.TemporaryDirectory() as tmp:
            mf.setup_forcefield(Path(tmp), {"CYSM"}, FORCEFIELD)
            hdb = (Path(tmp) / "charmm36.ff" / "merged.hdb").read_text().splitlines()
        start = next(i for i, line in enumerate(hdb) if line.split()[:1] == ["CYSM"])
        rows = [line.split() for line in hdb[start + 1:]]
        self.assertEqual(int(hdb[start].split()[1]), len(rows))
        made = {f"{r[2]}{k + 1}" if int(r[0]) > 1 else r[2] for r in rows for k in range(int(r[0]))}
        self.assertEqual(made, {a for a in rtp_entry("CYSM")[0] if a.startswith("H")})

    def test_c_terminus(self):
        first = (1, "ALA", [{"atom": "N"}])
        ester = [{"atom": a} for a in ("N", "CA", "C", "O", "OM", "CM")]
        self.assertEqual(mf.chain_termini([first, (68, "CYSM", ester)]), ("NTER", "NONE"))
        with self.assertRaises(SystemExit):   # the ester atoms are missing
            mf.chain_termini([first, (68, "CYSM", ester[:4])])
        with self.assertRaises(SystemExit):   # an acid and an ester at once
            mf.chain_termini([first, (68, "CYSM", ester + [{"atom": "OXT"}])])
        with self.assertRaisesRegex(SystemExit, "CYSM68 must be the last residue"):
            mf.chain_termini([first, (68, "CYSM", ester), (69, "ALA", [{"atom": "OXT"}])])


if __name__ == "__main__":
    unittest.main()
