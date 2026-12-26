"""Build the protein/ligand topology of a PDB with the MembraneForger package in REPO and run grompp on it.
usage: python topology_check.py REPO INPUT.pdb OUTDIR GMX [CHAINS]   (OUTDIR must not exist; CHAINS e.g. A keeps those chains' protein only)"""
import subprocess
import sys
from pathlib import Path

repo, source, out, gmx = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve(), sys.argv[4]
chains = sys.argv[5] if len(sys.argv) > 5 else ""
sys.path.insert(0, str(repo))
import membraneforger as mf  # noqa: E402
from membraneforger.config import AMINO, EM_MDP  # noqa: E402
from membraneforger.topology import build_topology, prepare_structure, repair_structure  # noqa: E402

assert Path(mf.__file__).resolve().is_relative_to(repo), mf.__file__
out.mkdir(parents=True)
work = out / "work"
work.mkdir()
lines = source.read_text().splitlines(True)
if chains:
    lines = [x for x in lines if not x.startswith(("ATOM", "HETATM")) or (x[21] in chains and x[17:21].strip() in AMINO)]
if not any(x.startswith("CRYST1") for x in lines):
    lines.insert(0, "CRYST1  120.000  120.000  200.000  90.00  90.00  90.00 P 1           1\n")
pdb = out / "input.pdb"
pdb.write_text("".join(x for x in lines if x.startswith(("CRYST1", "ATOM", "HETATM", "TER", "END"))))
ligands = {x[17:21].strip() for x in lines if x.startswith(("ATOM", "HETATM"))} - set(AMINO)
system = prepare_structure(pdb, out, "check", repo / "membraneforger" / "forcefield", ligands)
print("repairs:", repair_structure(system))
topology = build_topology(system, work, gmx)
print("\n".join(topology["notes"]))
(out / "em.mdp").write_text(EM_MDP.format(define="", emtol=500, nsteps=10, coulombtype="Cut-off", freeze=""))
run = subprocess.run([gmx, "grompp", "-f", "em.mdp", "-c", "prot-memb.pdb", "-p", "topol.top", "-o", "check.tpr", "-maxwarn", "0"],
                     cwd=out, capture_output=True, text=True)
(out / "grompp.log").write_text(run.stdout + run.stderr)
print(f"grompp exit {run.returncode}; WARNING {run.stderr.count('WARNING ')}; NOTE {run.stderr.count('NOTE ')}; "
      f"missing-parameter messages {run.stderr.count('No default') + run.stderr.count('Unknown cmap')}")
