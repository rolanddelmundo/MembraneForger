"""The force-field entries of the lipidated cysteines CYSG and CYSP carry every backbone improper and CMAP row of CYS.

pdb2gmx writes only the impropers and CMAP rows that the .rtp entry lists, without a warning for one that is absent."""
import re
import unittest

from .common import FORCEFIELD


def rtp_rows(residue, section):
    """The rows of one section of a residue in merged.rtp, as tuples of atom names."""
    text = (FORCEFIELD / "charmm36.ff" / "merged.rtp").read_text()
    entry = re.search(rf"(?ms)^\[ {residue} \].*?(?=^\[ |\Z)", text)[0]
    rows, current = [], ""
    for line in entry.splitlines()[1:]:
        line = line.split(";", 1)[0].strip()
        if line.startswith("["):
            current = line.strip("[] \t")
        elif line and current == section:
            rows.append(tuple(line.split()))
    return rows


class LipidatedCysteineBackbone(unittest.TestCase):
    def test_reference_rows(self):
        self.assertEqual(rtp_rows("CYS", "impropers"), [("N", "-C", "CA", "HN"), ("C", "CA", "+N", "O")])
        self.assertEqual(rtp_rows("CYS", "cmap"), [("-C", "N", "CA", "C", "+N")])

    def test_lipidated_cysteines_have_the_backbone_rows_of_cys(self):
        for residue in ("CYSG", "CYSP"):
            for section in ("impropers", "cmap"):
                with self.subTest(residue=residue, section=section):
                    rows = rtp_rows(residue, section)
                    self.assertEqual(set(rtp_rows("CYS", section)) - set(rows), set())
                    self.assertEqual(len(rows), len(set(rows)))   # a repeated row would count the term twice

    def test_thioester_improper_of_cysp_is_kept(self):
        self.assertIn(("C1", "O1", "SG", "C2"), rtp_rows("CYSP", "impropers"))


if __name__ == "__main__":
    unittest.main()
