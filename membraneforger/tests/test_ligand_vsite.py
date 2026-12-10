"""A ligand .itp with a virtual site (CGenFF halogen lone pair LP1) is matched without it and the site is placed."""
import math
import tempfile
import unittest
from pathlib import Path

from membraneforger import topology as T
from membraneforger.structio import read_itp

ITP = """[ moleculetype ]
CMX 3
[ atoms ]
 1 CG331 1 CMX C1 1 -0.1 12.011
 2 CLGA1 1 CMX CL 2 -0.1 35.453
 3 HGA3 1 CMX H1 3 0.09 1.008
 4 HGA3 1 CMX H2 4 0.09 1.008
 5 HGA3 1 CMX H3 5 0.09 1.008
 6 LPH 1 CMX LP1 6 0.05 0.000
[ bonds ]
 1 2 1
 1 3 1
 1 4 1
 1 5 1
[ virtual_sites3 ]
 6 2 1 3 3 180.00 0.164
"""


def atom(name, x, y, z, elem=""):
    return {"atom": name, "resname": "CMX", "resid": 1, "chain": "L", "x": x, "y": y, "z": z, "elem": elem}


SOURCE = [atom("CL1", 1.78, 0, 0, "CL"), atom("C1", 0, 0, 0, "C"), atom("H1", -0.36, 1.03, 0), atom("H2", -0.36, -0.51, 0.89),
          atom("H3", -0.36, -0.51, -0.89)]


class VirtualSite(unittest.TestCase):
    def setUp(self):
        path = Path(tempfile.mkdtemp()) / "CMX.itp"
        path.write_text(ITP)
        self.itp = read_itp(path)

    def test_parsed(self):
        self.assertEqual(self.itp["vsites"], {6: {"from": [2, 1, 3], "params": [180.0, 0.164]}})

    def test_placed_beyond_the_halogen(self):
        out, synthetic = T.match_by_graph(list(SOURCE), self.itp, "CMX")
        self.assertEqual([a["atom"] for a in out], ["C1", "CL", "H1", "H2", "H3", "LP1"])
        self.assertEqual(synthetic, 0)
        self.assertAlmostEqual(out[5]["x"], 1.78 + 1.64, places=6)
        self.assertAlmostEqual(math.hypot(out[5]["y"], out[5]["z"]), 0.0, places=6)

    def test_input_site_is_kept(self):
        out, _ = T.match_by_graph(SOURCE + [atom("LP1", 3.5, 0.1, 0.0)], self.itp, "CMX")
        self.assertEqual((out[5]["atom"], out[5]["x"], out[5]["y"]), ("LP1", 3.5, 0.1))


if __name__ == "__main__":
    unittest.main()
