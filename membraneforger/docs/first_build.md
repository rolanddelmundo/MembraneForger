# Your first build

This page builds the bundled GLP-1 receptor example (GLP1R_MGLP) from start to finish: the receptor and G protein of
the 7FIM template with the 30-residue peptide GLP-1(7-36), in a coarse-grained membrane. Nothing needs to be downloaded or
oriented. The [tutorial](validation/index.md) explains what each check measures, but you don't need it here. The numbers
on the home page and in the validation overview come from this system.

## 1. Install and check

```bash
git clone https://github.com/rolanddelmundo/MembraneForger.git
cd MembraneForger
pip install ".[figures]"
membraneforger --version
```

GROMACS must be on your `PATH` (or passed with `--gmx`). On a cluster, load its module first. Then run the pre-flight
check. It takes seconds and writes nothing:

```bash
membraneforger --check \
    --aa membraneforger/examples/preeq_cg_cellmem/GLP1R_MGLP_prot-lig.pdb \
    --cg membraneforger/examples/preeq_cg_cellmem/GLP1R_MGLP_cg_cellmem.gro \
    --orientation none --name GLP1R_MGLP \
    --prenyl-configuration yes --backbone-check yes --backbone-restraints clipped \
    --strict-segments R:130-135,R:339-343,A:1-10,A:65-86,A:255-261,B:2-2,C:2-6,C:63-68,A:1-4,B:2-4 \
    --out example_out
```

It ends with `GLP1R_MGLP  CHECK PASS  0 failed, 1 warning(s); nothing was built`. The one warning is that
`--orientation none` uses the coordinates as given, which is right for this complex.

Fix every `FAIL` line before building. `WARN` lines don't stop the build.

## 2. Build

Run the same command without `--check`:

```bash
membraneforger \
    --aa membraneforger/examples/preeq_cg_cellmem/GLP1R_MGLP_prot-lig.pdb \
    --cg membraneforger/examples/preeq_cg_cellmem/GLP1R_MGLP_cg_cellmem.gro \
    --orientation none --name GLP1R_MGLP \
    --prenyl-configuration yes --backbone-check yes --backbone-restraints clipped \
    --strict-segments R:130-135,R:339-343,A:1-10,A:65-86,A:255-261,B:2-2,C:2-6,C:63-68,A:1-4,B:2-4 \
    --out example_out
```

The options after `--orientation none` are the ones this system was built with: the E/Z check of the prenyl group, the
backbone check after minimization with its restraints, and the residues that were modelled rather than observed
(`--strict-segments`). Add `--ntomp N` to set the threads. This takes about 9 minutes on 16 threads (8 min 29 s on
Gemini, of which backmapping is about 4.5 min). Progress is written to `example_out/membranebuilder.log`, and its last line is
`PASS` or `FAIL`. To rebuild into the same `--out`, for example after an interrupted run, add `--overwrite`; it starts the build again, it does not resume it.

## 3. Read the result

In `example_out/`:

| File | What it is |
|---|---|
| `em.gro`, `topol.top`, `toppar/`, `index_ini.ndx` | The minimized system. Written only if every check passed. |
| `membranebuilder.log` | The log. Read every `WARN:` line. |
| `audit.json` | Final checks on the system. |
| `membrane_validation.md` | Membrane quality report. PASS WITH WARNINGS is normal for rare lipids. |
| `run_manifest.json` | Settings, versions and checksums. Attach it to bug reports. |
| `int/` | Intermediate files. A failed build leaves `int/em.unverified.gro` here. |

The last lines of `membranebuilder.log` of a finished build read:

```text
PASS: independent audit: 20 checks passed
PASS: sugar/inositol rings outside the chair their topology restrains (MD can repair a ring, slowly): GLPA 0/60, SAPI25 0/17
PASS: Fmax 388.6, Epot -3.3395e+06, 14 steps
```

What to expect, from a clean build of this example on Gemini with the commands above:

| Value | Matches exactly | May differ slightly |
|---|---|---|
| Lipids kept in the slice | 370 (190 upper, 180 lower) | |
| Audit | PASS, 20 of 20 checks | |
| Rings pierced | 0 of 679 | |
| Waters in the bilayer core | 0 | |
| Net charge | 0 | |
| Waters | | 62,720 (62,641 in an earlier build) |
| Na<sup>+</sup> / Cl<sup>-</sup> | | 299 / 171 (298 / 170 in an earlier build) |
| Atoms | | 252,644 (252,405 in an earlier build) |
| Largest force after minimization | | 388.6 (240.9 in an earlier build), after 14 steps (11) |

The earlier build is the one behind the numbers on the home page. The two differ in the water and ion counts, and with
them in the atom count, the minimization and its final force; the lipid counts, the audit and the other values in the
left column did not change. Expect the same kind of small difference on your machine.

Open `em.gro` in a viewer. The protein should span the bilayer with its extracellular side at +z, the peptide should
sit in the receptor's binding site as in the input, and there should be no water inside the membrane.

## 4. Equilibrate

`em.gro` is minimized, not equilibrated. To run the default 78 ns Nose-Hoover protocol (add `--short` before the build directory for the 1.875 ns schedule):

```bash
MF="$(python -c 'import membraneforger, os; print(os.path.dirname(membraneforger.__file__))')"
bash "$MF/mdp/run_equilibration.sh" example_out
```

To grade the result, see [Equilibration](equilibration.md#checking-the-result).

## 5. Your own protein

Prepare the PDB as in [Preparing the input](preparing_inputs.md), add topologies for any ligands ([Ligands](ligands.md)),
then run the check:

```bash
membraneforger --check --aa complex.pdb --cg KOR_Run1 --orient-chain R --nterm-side out --out my_build
```

- `--cg 1` or `--cg 2` picks a random frame. To get a repeatable build, name a frame instead (`--list-membranes`
  shows all 18).
- The bundled membranes are 18.3 x 18.3 nm, sized for a GPCR. Proteins of other sizes need
  [these options](preparing_inputs.md#size-and-the-bundled-membranes).

If a build stops, see [Troubleshooting](troubleshooting.md).
