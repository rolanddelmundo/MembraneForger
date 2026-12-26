#//=============================================================
#// MembraneForger - (c) 2026 Roland Del Mundo
#// CHARMM36/GROMACS constants and tunable acceptance criteria.
#//=============================================================
"""Constants shared by every stage, and the Settings that carry the tunable acceptance criteria."""
from dataclasses import dataclass, field

__all__ = ['ORIENTATION', 'ORIENT_CHAINS', 'ORIENT_RESIDUES', 'NTERM_SIDE', 'PDB_ID', 'PPM_MEMBRANE', 'BOX',
           'AMINO', 'SOLVENT', 'N_CAP', 'N_CAP_ALIAS', 'C_CAP', 'RENAME_RESIDUE', 'RENAME_ATOM', 'RENAME_MOLECULE', 'TERMINUS_MENU', 'N_ACYLATED',
           'C_ESTERIFIED',
           'DEFAULT_LIGANDS', 'NSTEPS', 'DISULFIDE_MAX_A', 'DISULFIDE_OK_A', 'SLAB_Z_PAD_NM', 'LEGACY_Z_PAD_NM',
           'MIN_Z_PAD_TOTAL_NM', 'CUTOFF_NM', 'z_box_need',
           'SALT_M', 'MOLAR_PER_NM3', 'WATERS_PER_NM3', 'ION_RMIN_NM', 'GENION_ATTEMPTS', 'WATER_PROTECT_NM', 'LIPID_SCAN_A',
           'LIPID_DELETE_A', 'GENERATED', 'INTERMEDIATES', 'INDEX_GROUPS', 'FMAX_TARGET', 'EMRES_FMAX_TARGET', 'H_BOND_RANGE', 'GLPA_MAX_BOND_A',
           'LYS_BACKBONE', 'ONE_LETTER', 'GM3_XML_TO_GLPA', 'LIPIDATED', 'CYSG_HDB', 'DIHRES_EM_FC', 'DIHRES_FINAL_EM_FC',
           'BB_DIHRES_DPHI', 'BB_DIHRES_MIN_HALF_DEG',
           'EM_MDP', 'LIGAND_GROUP',
           'APL_VALIDATE', 'APL_SLICE_WARNING_PERCENT', 'APL_SLICE_RANGE_PERCENT',
           'APL_OUTLIER_SEVERE_PERCENT', 'RDF_VALIDATE', 'CG_VALIDATE', 'Settings']

# ============================================================
# MEMBRANE ORIENTATION
# ============================================================
# Select the chain that actually spans or associates with the membrane. MembraneForger determines its membrane
# orientation (from the exact OPM entry of the structure when a PDB ID is known and matches, otherwise with a local
# PPM 3.0 run on the anchor's own coordinates) and moves the complete complex as ONE rigid object. Command-line
# options (--orientation, --orient-chain(s), --orient-residues, --nterm-side, --pdb-id, --ppm-membrane) override these defaults.
ORIENTATION = "auto"       # auto | ppm | opm | none      (none: use the input coordinates as given)
ORIENT_CHAINS = ""         # e.g. "R", "A", or "A,B"      (empty: the only protein chain, else fail and ask)
ORIENT_RESIDUES = ""       # e.g. "343-363": PPM orients on these residues only (empty: the whole anchor chain)
NTERM_SIDE = "auto"        # auto | in | out              (side of the N terminus of the first anchor chain)
PDB_ID = ""                # optional exact PDB ID         (else the HEADER record of the input, else none)
PPM_MEMBRANE = ""          # advanced: PPM 3.0 membrane code, "" = undefined flat bilayer (e.g. "PMm", "GnI")

# ============================================================
# BOX
# ============================================================
# auto: the coarse-grained membrane is sliced in x and y to the placed complex plus 1.2 nm of membrane on each side
# (whole lipids only; an axis that would be as wide as the cell is kept whole), and z is the full extent of the
# complex and membrane plus SLAB_Z_PAD_NM of water above the highest and below the lowest atom (not centred on the
# bilayer). A user box is opt-in: "x,y,z" in nm, with x and y no larger than the coarse-grained cell (the membrane is
# cut to that size around the complex) and z at least the automatic minimum.
BOX = "auto"               # auto | "x,y,z" in nm, e.g. "14,14,22" (x and y are cut around the complex, z sizes the water)

# ============================================================
# SLICE VALIDATION
# ============================================================
# The sliced coarse-grained membrane is compared with the membrane it was cut from (the embedded membrane, after
# embed_complex and any lipid edits) before anything is backmapped: global leaflet APL from a periodic Voronoi
# tessellation, composition, and the lateral headgroup RDF. APL_VALIDATE = yes stops the build when the composition, the RDF
# or the integrity of the slice fails; "no" only logs the result. A leaflet APL change outside APL_SLICE_RANGE_PERCENT
# never stops the build: it is flagged as an outlier. See Settings below for the values.
APL_VALIDATE = "yes"       # yes | no
APL_SLICE_WARNING_PERCENT = 3.0      # a leaflet APL change up to this is PASS, inside the range below WARNING, outside it an OUTLIER (flag)
# Signed change (percent) of a leaflet's APL across slicing, same lipids before and after: mean +- 3 sample SD over the 18 bundled
# membranes cut around the GCGR_MGCG complex (1.2 nm buffer, cell 10.07 x 11.83 nm). A change outside it is flagged as an outlier.
# The range depends on the complex and on the patch size, so it may not fit other proteins; --apl-tolerance sets one symmetric limit instead.
APL_SLICE_RANGE_PERCENT = {"upper": (-4.87, 4.92), "lower": (-6.81, 8.18)}
APL_OUTLIER_SEVERE_PERCENT = 10.0   # an outlier of more than this (either direction) is logged as ERROR (the cut looks faulty); the build continues
                                    # (largest change of a correct cut at any window position: 9.91 %)
RDF_VALIDATE = "yes"       # yes | no   (the RDF comparison is part of the slice gate's verdict)
# The coarse-grained frame the build starts from is graded before anything is embedded (membrane_report.validate_cg_frame):
# CG_VALIDATE = yes stops the build on the hard failures (an empty leaflet, a broken molecule, a strongly tilted bilayer,
# pervasive bead overlaps); every other finding is a WARNING. "no" only logs the result.
CG_VALIDATE = "yes"        # yes | no

AMINO = {"ALA", "ARG", "ASN", "ASP", "CYS", "CYSG", "CYSM", "CYSP", "GLN", "GLU", "GLY", "GLYP", "HIS", "HSD", "HSE", "HSP", "ILE",
         "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "AIB", "LEM", "KTZ", "KRT", "KSM"}


SOLVENT = {"TIP3", "SOD", "CLA", "POT"}


N_CAP = ["CAY", "HY1", "HY2", "HY3", "CY", "OY"]
N_CAP_ALIAS = {"HAY1": "HY1", "HAY2": "HY2", "HAY3": "HY3"}  # Maestro names of the ACE cap methyl hydrogens


C_CAP = ["NT", "HNT", "CAT", "HT1", "HT2", "HT3"]


RENAME_RESIDUE = {"HIS": "HSD", "HID": "HSD", "HIE": "HSE", "HIP": "HSP"}


RENAME_ATOM = {"ILE": {"CD1": "CD"}}


RENAME_MOLECULE = {"SAPI": "SAPI25", "GM3": "GLPA"}  # structure resname -> toppar ITP


TERMINUS_MENU = {"NTER": "NH3+", "ACE": "None", "NONE": "None", "CTER": "COO-", "CT2": "CT2", "CT3": "None"}


# N-acylated first residues (CHARMM36 lipidated-protein residues with the acyl chain on the backbone N, e.g. the
# N-palmitoyl glycine of a Galpha N-terminus after Met1 removal): pdb2gmx gets the "None" N-terminus for them.
N_ACYLATED = ("GLYP",)


# Last residues that carry their own C-terminal group (the methyl ester of CYSM, atoms OM and CM): pdb2gmx gets the "None" C-terminus.
C_ESTERIFIED = {"CYSM": {"OM", "CM"}}


DEFAULT_LIGANDS = frozenset({"GDP", "MG", "V6G"})  # non-protein residues treated as ligands when no all-atom input says so
NSTEPS = 50000  # default maximum EM steps
DISULFIDE_MAX_A, DISULFIDE_OK_A = 3.0, (1.8, 2.2)  # SG-SG below 3.0 A is a disulfide; outside 1.8-2.2 A it is rebuilt
# Water above and below the complex: 2.25 nm (22.5 A, the CHARMM-GUI default; 1.5 nm in releases before the asymmetric
# layout), and the least total z padding.
SLAB_Z_PAD_NM, LEGACY_Z_PAD_NM, MIN_Z_PAD_TOTAL_NM = 2.25, 1.5, 2.0
CUTOFF_NM = 1.2  # rvdw = rcoulomb in EM_MDP; the water across the z boundary must stay at least twice this


def z_box_need(heavy: tuple[float, float], atoms: tuple[float, float], center: float, pad_nm: float, symmetric: bool = False) -> float:
    """Least box z (nm) that holds the solute and membrane with pad_nm of water on each side."""
    # heavy and atoms are the (lowest, highest) z of the heavy atoms and of all atoms, hydrogens included. Asymmetric
    # (the default): the box is the full extent of all atoms plus the padding at both ends, and the bilayer is wherever it
    # falls. Symmetric (the earlier layout): twice the larger heavy-atom distance from the bilayer centre plus the padding.
    # The asymmetric layout keeps the water across the periodic boundary at least MIN_Z_PAD_TOTAL_NM and two cutoffs, so
    # the complex does not see its own image; the symmetric layout is exactly the earlier rule (MIN_Z_PAD_TOTAL_NM only).
    span = atoms[1] - atoms[0]
    if symmetric:
        return max(2.0 * (max(heavy[1] - center, center - heavy[0]) + pad_nm), span + MIN_Z_PAD_TOTAL_NM)
    return span + max(2.0 * pad_nm, MIN_Z_PAD_TOTAL_NM, 2.0 * CUTOFF_NM)
SALT_M, ION_RMIN_NM, GENION_ATTEMPTS = 0.15, 0.60, 3
# Added NaCl is a concentration in the water, so the ion numbers come from the aqueous volume, not the box: protein, ligands
# and lipids take about 30 % of a membrane box. gmx solvate fills the box from spc216.gro (216 waters in a 1.86206 nm
# cube, 33.46 per nm^3, 1.0 g/cm^3), so the water count that survives solvation converts to the volume the ions dissolve in.
MOLAR_PER_NM3 = 0.602214076  # molecules per nm^3 in a 1 mol/L solution
WATERS_PER_NM3 = 216 / 1.86206 ** 3
WATER_PROTECT_NM = 0.45  # cavity waters this close to protein/ligand heavy atoms stay inside the bilayer core
LIPID_SCAN_A, LIPID_DELETE_A = 1.0, 0.10  # EM survived 0.15 A (6WHC_MORF) but not 0.05 A (7RA3_MRTR)
# Every file a build writes into the output directory; removed at the start so nothing stale survives a rerun.
GENERATED = ("oriented.pdb", "orientation_report.json", "membrane.pdb", "slice_cg.gro", "placed_complex.pdb", "aa_cg_mapping.tsv", "prot-memb.pdb",
             "topol.top", "topol.pre_genion.top", "boxed.gro",
             "solv_raw.gro", "solv.gro", "solv_ions.gro", "index_ini.ndx", "genion.ndx", "ions.mdp", "ions.tpr",
             "ions_mdout.mdp", "em.mdp", "mdout.mdp", "em_mdout.mdp", "emres_mdout.mdp", "em.tpr", "em.log", "em.edr",
             "em.trr", "em.gro", "em.unverified.gro", "emres.mdp", "emres.tpr", "emres.log", "emres.edr", "emres.trr",
             "emres.gro", "em.cpt", "emres.cpt", "em_prev.cpt", "emres_prev.cpt", "toppar",
             "audit.json", "backbone_check.json", "backbone_restraints.tsv", "run_manifest.json", "ring_piercing.json",
             "membrane_validation.json", "membrane_validation.md",
             "membrane_validation_lipids.tsv", "membrane_validation_apl.png", "membrane_validation_species.png",
             "membrane_validation_rdf.png", "membrane_validation_composition.png", "membrane_validation_protein_density.png",
             "em_clash_trace.json", "contacts.json", "work", "int")
# Generated files that are steps on the way to em.gro rather than final outputs or reports: at the end of every build,
# passed or failed, they are moved into int/ (runtools.INT_DIR) next to the build's working files; nothing is deleted.
INTERMEDIATES = ("oriented.pdb", "membrane.pdb", "prot-memb.pdb", "topol.pre_genion.top", "boxed.gro", "solv_raw.gro",
                 "solv.gro", "solv_ions.gro", "genion.ndx", "ions.mdp", "ions.tpr", "ions_mdout.mdp", "em.mdp", "mdout.mdp",
                 "em_mdout.mdp", "emres_mdout.mdp", "em.tpr", "em.log", "em.edr", "em.trr", "em.unverified.gro", "emres.mdp",
                 "emres.tpr", "emres.log", "emres.edr", "emres.trr", "emres.gro")


INDEX_GROUPS = ("System", "Protein_LIG", "MEMB", "SOL_ION")
# Optional fifth group: the heavy atoms of the ligand molecules (a subset of Protein_LIG, so it is not part of the partition).
# Both minimizations freeze it, so a ligand keeps its deposited pose and the receptor and lipids relax around it. Its
# hydrogens stay free: ones missing from the input are placed on arbitrary directions and EM has to correct them.
LIGAND_GROUP = "LIG"


FMAX_TARGET = 500.0


H_BOND_RANGE = (0.60, 1.35)


GLPA_MAX_BOND_A = 2.0


LYS_BACKBONE = {"N": ("NH1", -.47), "HN": ("H", .31), "HA": ("HB1", .09), "C": ("C", .51), "O": ("O", -.51)}


ONE_LETTER = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
              "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
              "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "HSD": "H", "HSE": "H", "HSP": "H", "CYSG": "C",
              "CYSM": "C", "CYSP": "C", "GLYP": "G", "KTZ": "K", "KRT": "K", "KSM": "K"}  # anything else aligns as X


# Step-4 GM3 (GM3.xml names) -> GLPA.itp names, in GLPA.itp order. Verbatim from finalize-templates
# (GM3_TO_GLPA_ITP_PLAN); several H names swap, so never match GM3 by name.
GM3_XML_TO_GLPA = [
    ("C1S", "C1S"), ("H1T", "H1S"), ("H1S", "H1T"), ("NF", "NF"), ("HNF", "HNF"), ("C2S", "C2S"),
    ("H2S", "H2S"), ("C3S", "C3S"), ("H3S", "H3S"), ("O34", "O3"), ("HO34", "HO3"), ("C4S", "C4S"),
    ("H4S", "H4S"), ("C5S", "C5S"), ("H5S", "H5S"), ("C6S", "C6S"), ("H6S", "H6S"), ("H6T", "H6T"),
    ("C7S", "C7S"), ("H7T", "H7S"), ("H7S", "H7T"), ("C8S", "C8S"), ("H8T", "H8S"), ("H8S", "H8T"),
    ("C9S", "C9S"), ("H9T", "H9S"), ("H9S", "H9T"), ("C10S", "C10S"), ("H10T", "H10S"), ("H10S", "H10T"),
    ("C11S", "C11S"), ("H11T", "H11S"), ("H11S", "H11T"), ("C12S", "C12S"), ("H12T", "H12S"), ("H12S", "H12T"),
    ("C13S", "C13S"), ("H13S", "H13S"), ("H13T", "H13T"), ("C14S", "C14S"), ("H14S", "H14S"), ("H14T", "H14T"),
    ("C15S", "C15S"), ("H15S", "H15S"), ("H15T", "H15T"), ("C16S", "C16S"), ("H16T", "H16S"), ("H16S", "H16T"),
    ("C17S", "C17S"), ("H17T", "H17S"), ("H17S", "H17T"), ("C18S", "C18S"), ("H18S", "H18S"), ("H18U", "H18T"),
    ("H18T", "H18U"), ("C1F", "C1F"), ("OF", "OF"), ("C2F", "C2F"), ("H2G", "H2F"), ("H2F", "H2G"),
    ("C3F", "C3F"), ("H3F", "H3F"), ("H3G", "H3G"), ("C4F", "C4F"), ("H4G", "H4F"), ("H4F", "H4G"),
    ("C5F", "C5F"), ("H5F", "H5F"), ("H5G", "H5G"), ("C6F", "C6F"), ("H6G", "H6F"), ("H6F", "H6G"),
    ("C7F", "C7F"), ("H7F", "H7F"), ("H7G", "H7G"), ("C8F", "C8F"), ("H8G", "H8F"), ("H8F", "H8G"),
    ("C9F", "C9F"), ("H9G", "H9F"), ("H9F", "H9G"), ("C10F", "C10F"), ("H10G", "H10F"), ("H10F", "H10G"),
    ("C11F", "C11F"), ("H11F", "H11F"), ("H11G", "H11G"), ("C12F", "C12F"), ("H12F", "H12F"), ("H12G", "H12G"),
    ("C13F", "C13F"), ("H13F", "H13F"), ("H13G", "H13G"), ("C14F", "C14F"), ("H14F", "H14F"), ("H14G", "H14G"),
    ("C15F", "C15F"), ("H15G", "H15F"), ("H15F", "H15G"), ("C16F", "C16F"), ("H16G", "H16F"), ("H16H", "H16G"),
    ("H16F", "H16H"), ("C1", "C1"), ("H1", "H1"), ("O1", "O1"), ("C5", "C5"), ("H5", "H5"), ("O5", "O5"),
    ("C2", "C2"), ("H2", "H2"), ("O2", "O2"), ("HO2", "HO2"), ("C3", "C3"), ("H3", "H3"), ("O3", "O3"),
    ("HO3", "HO3"), ("C4", "C4"), ("H4", "H4"), ("O4", "O4"), ("C6", "C6"), ("H62", "H61"), ("H61", "H62"),
    ("O6", "O6"), ("HO6", "HO6"), ("C7", "C1"), ("H7", "H1"), ("C12", "C5"), ("H12", "H5"), ("O12", "O5"),
    ("C8", "C2"), ("H8", "H2"), ("O9", "O2"), ("HO9", "HO2"), ("C10", "C3"), ("H10", "H3"), ("O10", "O3"),
    ("C11", "C4"), ("H11", "H4"), ("O11", "O4"), ("HO11", "HO4"), ("C13", "C6"), ("H132", "H61"),
    ("H131", "H62"), ("O13", "O6"), ("HO13", "HO6"), ("C14", "C1"), ("O15", "O11"), ("O14", "O12"),
    ("C15", "C2"), ("C18", "C6"), ("H18", "H6"), ("O18", "O6"), ("C16", "C3"), ("H161", "H31"),
    ("H162", "H32"), ("C17", "C4"), ("H17", "H4"), ("O17", "O4"), ("HO17", "HO4"), ("C20", "C5"),
    ("H20", "H5"), ("N", "N"), ("HN", "HN"), ("C", "C"), ("O", "O"), ("CT", "CT"), ("HT1", "HT1"),
    ("HT2", "HT2"), ("HT3", "HT3"), ("C19", "C7"), ("H19", "H7"), ("O19", "O7"), ("HO19", "HO7"),
    ("C21", "C8"), ("H21", "H8"), ("O21", "O8"), ("HO21", "HO8"), ("C22", "C9"), ("H222", "H91"),
    ("H221", "H92"), ("O22", "O9"), ("HO22", "HO9"),
]


# CGenFF lipidated lysines -> peptide RTP entries; tail=None maps the remaining CGenFF atoms by name.
LIPIDATED = {
    "KTZ": dict(package="MTZP_cgenff_model_pH7_explicitH_gromacs", top="MTZP_cgenff_model_pH7_explicitH_gmx.top",
                count=139, unmapped=(137, 138, 139), tail=range(19, 135), offset=1, junction="C19", ca_charge=0.04,
                mapping={1: "O", 2: "C", 3: "CA", 4: "HA", 5: "CB", 6: "HB1", 7: "HB2", 8: "CG", 9: "HG1", 10: "HG2",
                         11: "CD", 12: "HD1", 13: "HD2", 14: "CE", 15: "HE1", 16: "HE2", 17: "NZ", 18: "HZ1",
                         135: "N", 136: "HN"}),
    "KRT": dict(package="MRTR_cgenff_model_pH7_explicitH_gromacs", top="MRTR_cgenff_model_pH7_explicitH_gmx.top",
                count=118, unmapped=(4, 5, 118), tail=range(23, 118), offset=-3, junction="C23", ca_charge=0.04,
                mapping={1: "C", 2: "N", 3: "HN", 6: "CA", 7: "HA", 8: "CB", 9: "HB1", 10: "HB2", 11: "CG",
                         12: "HG1", 13: "HG2", 14: "CD", 15: "HD1", 16: "HD2", 17: "CE", 18: "HE1", 19: "HE2",
                         20: "NZ", 21: "HZ1", 22: "O"}),
    "KSM": dict(package="MSEM_cgenff_model_Lys26_explicitH_gromacs", top="semaglutide_Lys26_CGenFF_ready_gmx.top",
                count=142, unmapped=(1, 2, 3, 63, 64, 65, 66, 67, 139, 140, 141, 142), tail=None, junction="C11",
                ca_charge=0.084,
                mapping={4: "N", 68: "HN", 5: "CA", 69: "HA", 6: "CB", 70: "HB1", 71: "HB2", 7: "CG", 72: "HG1",
                         73: "HG2", 8: "CD", 74: "HD1", 75: "HD2", 9: "CE", 76: "HE1", 77: "HE2", 10: "NZ",
                         78: "HZ1", 61: "C", 62: "O"}),
}


CYSG_HDB = """CYSG		37
1	1	HN	N	-C	CA
1	5	HA	CA	N	C	CB
1	6	HB1	CB	SG	CA
1	6	HB2	CB	CA	SG
1	6	H1A	C1	SG	C2
1	6	H1B	C1	C2	SG
1	6	H2A	C2	C3	C1
1	6	H4A	C4	C3	C2
1	6	H4B	C4	C3	H4A
1	6	H4C	C4	C3	H4B
1	6	H5A	C5	C3	C6
1	6	H5B	C5	C6	C3
1	6	H6A	C6	C5	C7
1	6	H6B	C6	C7	C5
1	6	H7A	C7	C8	C6
1	6	H9A	C9	C8	C7
1	6	H9B	C9	C8	H9A
1	6	H9C	C9	C8	H9B
1	6	H10A	C10	C8	C11
1	6	H10B	C10	C11	C8
1	6	H11A	C11	C10	C12
1	6	H11B	C11	C12	C10
1	6	H12A	C12	C13	C11
1	6	H14A	C14	C13	C12
1	6	H14B	C14	C13	H14A
1	6	H14C	C14	C13	H14B
1	6	H15A	C15	C13	C16
1	6	H15B	C15	C16	C13
1	6	H16A	C16	C15	C17
1	6	H16B	C16	C17	C15
1	6	H17A	C17	C18	C16
1	6	H19A	C19	C18	C17
1	6	H19B	C19	C18	H19A
1	6	H19C	C19	C18	H19B
1	4	H20A	C20	C18	C19
1	4	H20B	C20	C18	H20A
1	4	H20C	C20	C18	H20B
"""


# Restrained pre-minimization: the CHARMM-GUI lipid topologies carry dihedral restraints (#ifdef DIHRES) for their
# sugar and inositol ring chairs, stereocentres and cis/trans double bonds. Backmapping fixes configurations but
# leaves some pyranose rings in skew or inverted chairs, which MD corrects only slowly, so EM first runs with these
# restraints on (force constant in kJ/mol/rad^2, the strongest CHARMM-GUI equilibration value) and the final
# EM that is validated and published starts from its result and keeps the same restraints, weaker (an unrestrained final em let
# rings leave the chair again).
DIHRES_EM_FC = 1000.0
# Force constant of the same restraints in the final em, which only has to keep what emres reached: 250 kept every ring in the chair
# in all 8 builds tested on Gemini (Dec 2026).
DIHRES_FINAL_EM_FC = 250.0
# Convergence target (kJ/mol/nm) of the restrained pre-minimization only; the final em that is validated and published
# still has to reach FMAX_TARGET. The ring chairs, stereocentres and cis/trans bonds are in their basins long before Fmax 1000
# (Gemini A/B on GCGR, Nov 2026: emres 3000 -> 1950 steps, 181 -> 121 s of mdrun; all 1533 lipid dihedral restraints within
# range after em and within 3.8 deg of the emtol-500 run). Do not raise it further: at 2000 the unrestrained em needed 7756
# steps and 48 inositol/sugar restraints ended out of range.
EMRES_FMAX_TARGET = 1000.0

# Half-width (degrees) of the flat-bottom backbone phi/psi restraints that a topology may carry for EM only (#ifdef BBDIHRES,
# written by --backbone-restraints fixed|clipped, backbone_restraints.py); the backbone check allows a drift of this width plus
# --backbone-drift-margin when such restraints are present. A clipped window narrower than BB_DIHRES_MIN_HALF_DEG on either side is
# not used: the residue keeps +-BB_DIHRES_DPHI and is flagged (flag_narrow) for refinement.
BB_DIHRES_DPHI = 30.0
BB_DIHRES_MIN_HALF_DEG = 5.0

EM_MDP = """{define}integrator      = steep
emtol           = {emtol}
emstep          = 0.005
nsteps          = {nsteps}
cutoff-scheme   = Verlet
nstlist         = 20
rlist           = 1.2
coulombtype     = {coulombtype}
rcoulomb        = 1.2
vdwtype         = cutoff
vdw-modifier    = force-switch
rvdw-switch     = 1.0
rvdw            = 1.2
pme-order       = 4
fourierspacing  = 0.12
pbc             = xyz
{freeze}"""


@dataclass(frozen=True)
class Settings:
    """Tunable acceptance criteria; every default is documented in membraneforger/docs/validation/limitations.md (Settings)."""
    # Largest core RMSD (A) between all-atom backbone centres and CG BB beads after the rigid fit. Martini 3
    # elastic-network proteins stay within 1.2-2.6 A of their all-atom parent over 10 us in the repository
    # examples, so 5 A separates "same fold, thermal drift" from "different conformation or wrong chain".
    fit_max_core_rmsd_a: float = 5.0
    # Smallest fraction of backbone pairs the trimmed fit must retain. Below one half the "core" would be a
    # minority of the complex and the transform would no longer describe the assembly as a whole.
    fit_min_core_fraction: float = 0.5
    # The trimmed fit drops a pair when its deviation exceeds max(fit_trim_factor x median, fit_trim_floor_a). By
    # construction that keeps at least half of all pairs, so fit_min_core_fraction only guards against a changed
    # trimming rule; misplaced chains are caught by fit_max_chain_median_a.
    # A matched chain may differ from its CG counterpart (a peptide or helix that shifted during the CG run keeps
    # its all-atom pose), but not be somewhere else: its median backbone deviation in the complex fit must stay
    # below this. Observed in the repository examples: up to 7.9 A for genuine matches; a misplaced chain is tens of A.
    fit_max_chain_median_a: float = 10.0
    fit_trim_factor: float = 2.5
    fit_trim_floor_a: float = 2.0
    # An accepted sequence match must cover at least this fraction of the shorter of the two sequences.
    fit_min_coverage: float = 0.5
    # Chains whose match to the same CG segment is within this fraction of the best are interchangeable; geometry
    # then decides, and two assignments closer than fit_dead_heat_a (A, RMSD) are refused as ambiguous.
    fit_rival_identity: float = 0.95
    fit_dead_heat_a: float = 0.1
    # A chain maps onto a CG segment only above this sequence identity over at least this many aligned residues.
    # Unrelated sequences align at 5-10% identity; engineered peptides/G proteins in the examples align at >= 51%.
    fit_min_identity: float = 0.30
    fit_min_pairs: int = 5
    # Consecutive BB beads further apart than this start a new CG segment. Bonded BB beads sit at 0.35-0.40 nm
    # and one skipped residue (e.g. a non-standard residue the CG model omits) leaves about 0.55-0.70 nm.
    cg_chain_break_nm: float = 1.0
    # mstool minimizer iterations, as in the validated step-4 backmaps.
    backmap_em_steps: int = 20000
    # How many backmapping seeds to try when a heavy-atom bond threads a ring (stochastic atom placement).
    backmap_attempts: int = 5
    # A membrane atom (hydrogens included) starting closer than this to a solute atom makes steepest descent diverge:
    # EM survived 0.15 A and failed at 0.05-0.08 A in the repository runs. mstool's relaxation uses a soft-core
    # repulsion that is finite and force-free at zero distance, so such overlaps can survive it.
    min_start_contact_nm: float = 0.012
    # Force-field contact gate (contacts.check_contacts), run on boxed.gro after backmapping, on solv_ions.gro before EM
    # and on em.unverified.gro after it: a non-excluded atom pair closer than this fraction of its Lennard-Jones Rmin_ij
    # (from the pair's own NBFIX row or the combination rule) is an overlap. At 0.6 Rmin the LJ repulsion of a heavy-atom
    # pair alone is thousands of kJ/mol/nm (C-C 4.0 A Rmin -> 2.4 A; C-O 3.7 -> 2.2 A), while equilibrium contacts stay
    # above about 0.7 Rmin (water O..H hydrogen bond, Na+..O 2.3 A vs a 3.1 A Rmin, packed acyl H..H 2.0 A vs 2.7 A).
    contact_rmin_fraction: float = 0.6
    # Two bonds of different molecules whose closest approach is below this, inside both bonds, cross: one chain passes
    # through the other, which steepest descent cannot undo. Bonds of neighbouring packed chains stay 2.5 A apart or more.
    bond_crossing_nm: float = 0.12
    # What a membrane contact or bond crossing found before EM does: "warn" logs it and lets minimization separate the pairs,
    # with the check after EM (which stops the build) deciding; no seed is retried for it, since another backmapping seed
    # leaves 23-585 of them as well. "stop" rejects the seed and, on the last one, refuses the build, as every seed was
    # before. 7 of 7 quick-start builds and 7 of 7 GLP1R builds that reached EM with such pairs passed the check after EM
    # and the audit.
    membrane_overlap_before_em: str = "warn"
    # What the added NaCl concentration (SALT_M) is measured in: "water" = the volume of the waters left by solvation
    # (the aqueous phase), "box" = the whole cell including protein and lipids (the earlier rule, about 0.21 M in the water).
    salt_volume: str = "water"
    # How the neutralizing counterions relate to the target: "additive" (default) adds the target NaCl pairs and then |charge|
    # counterions of the balancing species on top, so the requested salt concentration is always reached and never depends on
    # the box height; "inclusive" (CHARMM-GUI 2017) makes the counterion species equal the target number and the other ion
    # target - |charge|, which leaves no Cl- at all when |charge| exceeds the target.
    counterion_mode: str = "additive"
    # Independent-audit limits: protein CA RMSD across EM (nm) and the closest lipid-solute heavy-atom pair (nm).
    audit_max_ca_rmsd_nm: float = 0.15
    audit_min_contact_nm: float = 0.10
    # Membrane orientation. An OPM/OPRLM entry is accepted as the orientation reference only when the anchor chain
    # matches it by sequence (identity over the aligned residues) AND its membrane-embedded backbone (reference
    # residues with CA inside the hydrophobic slab) superposes within orient_opm_max_core_rmsd_a after trimming at
    # orient_opm_trim_floor_a; a 1 A core deviation over a 30 A bundle changes the normal by about 2 degrees, which
    # is below PPM's own tilt uncertainty. Beyond that the structure has moved and PPM is run on its real coordinates.
    orient_min_identity: float = 0.95
    orient_opm_max_core_rmsd_a: float = 1.0
    orient_opm_min_core_fraction: float = 0.7
    orient_opm_trim_floor_a: float = 1.0
    orient_opm_min_slab_residues: int = 20
    # PPM only repositions the submitted atoms (it writes 3 decimals), so its output must be a rigid copy of the
    # anchor to within rounding; anything larger means the wrong atoms were matched or the output is not the input's.
    orient_ppm_max_fit_rmsd_a: float = 0.05
    orient_ppm_min_matched_fraction: float = 0.9
    orient_ppm_timeout_s: int = 3600
    # CG registration after orientation. The CG membrane has a cavity shaped around the CG protein's own pose; a
    # rigid complex rotated by theta about the midplane moves the ends of a 17 A half-height bundle by 17 sin(theta)
    # A at the membrane surfaces, which at 20 degrees is 6 A, about one lipid diameter: beyond that the backmapped
    # membrane cannot be expected to accommodate the oriented complex. The depth offset between the CG pose and the
    # midplane placement is limited likewise (0.5 nm, about one phosphate-plane width).
    register_max_tilt_deg: float = 20.0
    register_max_depth_offset_nm: float = 0.5
    # The lateral registration is fitted on the anchor residues inside the hydrophobic slab (what must sit in the
    # lipid cavity) when at least this many are matched; otherwise on every matched anchor residue.
    register_min_embedded_pairs: int = 20
    # Water above and below the complex/membrane in the automatic box (nm).
    box_z_pad_nm: float = SLAB_Z_PAD_NM
    # False: z is the full extent of the solute and membrane plus box_z_pad_nm at both ends, so the shorter side of the
    # receptor is not given the water the taller side needs. True: the earlier layout, centred on the bilayer midplane.
    box_z_symmetric: bool = False
    # BOX = auto slices the coarse-grained membrane to the placed complex plus this buffer on each side in x and y
    # (1.2 nm, the smallest buffer that gives two lipid shells in the bundled KOR and GPR139 frames; 1.0 and 1.6, two
    # 0.8 nm lipid shells, stay available through --xy-buffer); an axis whose window reaches the cell width is not cut.
    box_xy_buffer_nm: float = 1.2
    # Reported (never enforced) after slicing: lipid shells around the transmembrane region (atoms within tmd_half_nm of
    # the bilayer midplane; a shell is lipid_shell_nm wide, a geometric proxy for one lipid diameter) and the distance
    # between the complex and its own periodic image in x and y. Fewer than min_lipid_shells estimated shell equivalents
    # between the TMD and its image on each side, fewer than min_lipid_shells lipid shells per side by Voronoi adjacency
    # of the lipid coordinates (slicing.voronoi_shells) (Feng et al. 2023, JCTC, section 10.1: at least 2-3), or a complex closer to its image than
    # min_image_clearance_nm (the non-bonded cutoff), is flagged in the log, run_manifest.json and the slice report.
    tmd_half_nm: float = 1.5
    lipid_shell_nm: float = 0.8
    min_lipid_shells: float = 2.0
    min_image_clearance_nm: float = CUTOFF_NM
    # A user box must leave at least this much membrane on each side of the complex.
    box_xy_min_buffer_nm: float = 0.5
    # Seam contact threshold between beads of different lipids that only the new periodicity brings together. The
    # closest inter-molecule bead pair in the equilibrated GCGR frame is 0.342 nm (Martini sigma is 0.47 nm), so
    # 0.30 nm separates real near-contacts from overlap. Such pairs are relaxed in place (slicing.relax_seam, at most
    # seam_relax_steps steepest-descent steps); a lipid is removed only if a pair closer than seam_hard_core_nm
    # survives the relaxation (beads that close would put atoms of two lipids on top of each other).
    seam_min_bead_nm: float = 0.30
    seam_hard_core_nm: float = 0.15
    seam_relax_steps: int = 400
    # Crop position. Default: the window is centred on the complex. Opt-in (--slice-offset-search): the window may be
    # shifted on a cropped axis by up to slice_offset_search_nm (never past the minimum margin) in steps of
    # slice_offset_step_nm, and the offset whose lipid counts best reproduce the reference leaflet density and
    # composition is used (slicing.choose_offset). Over the 18 bundled frames cut around GCGR the construction
    # deviation of the leaflet APL (median / 95th percentile / largest) is 0.94 / 2.71 / 3.58 % centred and
    # 1.27 / 3.71 / 4.13 % with the search (17 frames complete), so the search is off unless asked for.
    slice_optimize_offset: bool = False
    slice_offset_search_nm: float = 0.5
    slice_offset_step_nm: float = 0.1
    # Slice validation against the membrane that was cut (the embedded membrane). The construction check compares the
    # leaflet APL of the slice with the Voronoi areas of the SAME lipids in the uncut membrane: only the new seam can
    # change it. Measured over the 18 bundled frames cut around the GCGR complex (36 leaflets): median 0.94 %, 95th
    # percentile 2.71 %, largest 3.58 % (membraneforger/docs/validation/membrane.md 5.3), while the earlier all-beads-inside rule
    # gave +12 to +32 %. So: PASS up to apl_slice_warning_percent, WARNING inside apl_slice_range_percent, beyond
    # that an outlier, which is flagged and does not stop the build. The RDF check compares the all-anchor headgroup
    # g(r) of each leaflet with the reference's: first-shell position shift PASS within rdf_peak_warning_a, WARNING
    # within rdf_max_peak_shift_a (one 1 A bin, rdf.DR_NM), FAIL beyond; the RMS difference of the curves may be at most
    # rdf_max_noise_units times their combined counting noise. Representativeness (slice against the whole embedded
    # cell) is graded against the empirical distribution of equal-size windows of the embedded membrane (central 95 % PASS,
    # 95-99 % WARNING, beyond FAIL); the composition distance against shell-stratified draws around the complex
    # (slice_shell_edges_nm, slice_null_draws; PASS up to the 95th percentile, WARNING up to the 99th, FAIL above).
    apl_validate: bool = APL_VALIDATE.lower() == "yes"
    apl_slice_warning_percent: float = APL_SLICE_WARNING_PERCENT
    apl_slice_tolerance_percent: float | None = None   # --apl-tolerance: one symmetric limit (percent); None = the range below
    apl_slice_range_percent: dict = field(default_factory=lambda: dict(APL_SLICE_RANGE_PERCENT))
    apl_outlier_severe_percent: float = APL_OUTLIER_SEVERE_PERCENT

    rdf_validate: bool = RDF_VALIDATE.lower() == "yes"
    cg_validate: bool = CG_VALIDATE.lower() == "yes"
    # Backbone check after EM (backbone_check.py), measured against the structure EM started from. "yes" stops the build on a peptide
    # bond EM twisted or changed, a C-alpha / C-beta it inverted, a --strict-segments residue in a Ramachandran outlier region, or (backbone
    # restraints on) a phi/psi that moved more than BB_DIHRES_DPHI + backbone_drift_margin_deg; "report" lists the same as warnings; "no" skips it.
    # With the restraints on, five builds of a 1214-residue receptor-G protein complex drifted at most 35.5 degrees and none beyond 45.
    backbone_check: str = "report"
    # E/Z configuration of the S-geranylgeranyl cysteine (CYSG / CYSM) in the all-atom input and in the minimized structure (prenyl.py). A natural
    # geranylgeranyl group is all-E and minimization cannot turn a Z double bond into E. "report" warns (the default, as in earlier releases),
    # "yes" stops the build on a Z bond (and fails the audit if one remains after EM), "fix" converts Z to E in the input by a rigid 180 degree
    # rotation, "no" skips it.
    prenyl_configuration: str = "report"
    backbone_drift_margin_deg: float = 30.0
    # EM-only backbone phi/psi restraints (backbone_restraints.py): "off" (none), "fixed" (input +-BB_DIHRES_DPHI) or "clipped" (that
    # window cut back to the backbone check's allowed Ramachandran region, backbone_restraint_inset_deg inside its boundary). The inset
    # is a numerical guard against the finite restraint, not a physical tolerance. Off by default, as in every earlier release.
    backbone_restraints: str = "off"
    backbone_restraint_inset_deg: float = 5.0
    rdf_peak_warning_a: float = 0.5
    rdf_max_peak_shift_a: float = 1.0
    rdf_max_noise_units: float = 3.0
    # Equivalent windows sampled from the embedded membrane for the empirical finite-crop distributions (per axis).
    slice_window_samples: int = 12
    # Composition control of the slice gate: shell-stratified draws (packing.shell_stratified_null) around the complex,
    # because a slice is cut around the protein and always holds its annular shell, which uniform windows rarely do.
    # Shell edges are xy distances (nm) to the nearest bead of the complex; the percentile grading is the same as for the
    # other window controls (PASS up to the 95th percentile, WARNING up to the 99th).
    slice_shell_edges_nm: tuple = (0.5, 1.0, 1.5, 2.0, 3.0)
    slice_null_draws: int = 5000
    # A sliced membrane must keep at least this many lipids, and at least this many phospholipids, in two leaflets.
    slice_min_lipids: int = 30

    def apl_range(self, leaflet: str) -> tuple[float, float]:
        """Signed slice APL change (percent) a leaflet may show before it is flagged: --apl-tolerance if set, else the reference range."""
        if self.apl_slice_tolerance_percent is not None:
            return -self.apl_slice_tolerance_percent, self.apl_slice_tolerance_percent
        return tuple(self.apl_slice_range_percent[leaflet])
