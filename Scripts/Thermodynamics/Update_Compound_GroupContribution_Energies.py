#!/usr/bin/env python
"""Write Group-Contribution compound energies into the BiochemPy compound JSON.

Source: ``Biochemistry/Thermodynamics/ModelSEED/ModelSEED_GroupContribution.tsv``
-- MFAToolkit's group-contribution method run directly against the structures
ModelSEED curates, keyed by ``cpd`` id.

This replaces the alias-mediated route. Previously GC decomposed KEGG and
MetaCyc mol-file corpora, keyed by *source* accession, and reached a ModelSEED
compound by matching aliases -- taking the mean across whichever source
molecules shared an alias, with the error widened by their disagreement. The
energy therefore came from whichever molecule the alias pointed at, which is
not necessarily the molecule we hold. That is the same indirection removed from
the eQuilibrator path in the 2026-08 regeneration; with it gone, all three
thermodynamic sources derive from ModelSEED structures.

Keyed by our own id there is exactly one structure per compound, so the
mean-of-aliases resolver and its variance inflation no longer have anything to
operate on and are retired. Note what that costs: for the handful of compounds
whose aliases genuinely disagreed (pteridines, flavonoids -- spreads of 1-24
kcal/mol), the old error bar advertised that disagreement. The new one does
not. The disagreement has not been resolved, it has been made invisible; what
remains is the group-contribution uncertainty for the one structure we chose.

Convention A throughout -- see the anchor table below and
Biochemistry/Thermodynamics/README.md."""

if __name__ == "__main__":
    # Argument guard -- see "The argument guard" in Scripts/README.md.
    import argparse as _argparse
    _argparse.ArgumentParser(
        description=__doc__,
        formatter_class=_argparse.RawDescriptionHelpFormatter).parse_args()


import sys
sys.path.append('../../Libs/Python/')
from BiochemPy import Compounds
import _thermo_helpers as th

LABEL = 'Group contribution'

CONVENTION_A_ANCHORS = [
    # (cpd_id, formula, ΔfG kcal/mol, error kcal/mol)
    ('cpd00067', 'H+',    -9.5,     0.0),   # Chris's pH 7 anchor (stated convention)
    ('cpd00001', 'H2O',  -56.687,   0.0),   # cue_H2O ENERGY
    ('cpd00013', 'NH4+', -18.97,    0.0),   # cue_NH4plus ENERGY
    ('cpd00011', 'CO2',  -92.26,    0.0),   # cue_CO2 ENERGY
    ('cpd00242', 'HCO3', -140.26,   0.0),   # cue_HCO3 ENERGY
    ('cpd00025', 'H2O2', -32.05,    0.0),   # cue_H2O2 ENERGY
    ('cpd11640', 'H2',     4.2065,  0.0),   # cue_H2 ENERGY
    ('cpd00007', 'O2',     3.9197,  0.0),   # cue_O2 ENERGY
    ('cpd00239', 'H2S',   -6.66,    0.0),   # cue_H2S ENERGY (see docstring on pseudo-species caveat)
]

compounds_helper = Compounds()
gc, gc_charge = th.parse_modelseed_gc_table(
    th.thermo_path('ModelSEED', 'ModelSEED_GroupContribution.tsv'))
# formula column of the GC table, for the heavy-atom guard in resolve()
_gc_formula = {}
with open(th.thermo_path('ModelSEED', 'ModelSEED_GroupContribution.tsv')) as _fh:
    for _line in _fh:
        if _line.startswith('#'):
            continue
        _p = _line.split('\t')
        if len(_p) > 5 and _p[0].startswith('cpd'):
            _gc_formula[_p[0]] = _p[5]
_rec_formula = {c['id']: c.get('formula') for c in compounds_helper.loadCompounds().values()}
# Convention A proton shift: move each GC energy from the group-implied
# species onto the record's protonation state via the H+ anchor:
#   dGf_record = dGf_GC + 9.5 * (charge_GC - charge_record)   [kcal/mol]
# (one H+ per unit of charge difference; the small pKa term is inside GC's
# own error bar). Verified on rxn00001: PPi q_GC=-2 vs record -3 -> dGr +4.18
# -> -5.33, matching eQuilibrator -4.05 within GC's sigma.
HPLUS_DGF = -9.5
_rec_charge = {c['id']: c.get('charge') for c in compounds_helper.loadCompounds().values()}


def _elem_counts(formula):
    import re
    return {e: int(n or 1) for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula or "")}


def _heavy_match(cpd):
    """True when the GC table formula and the record formula agree on heavy
    atoms and dH == dq (the charge difference is purely protons)."""
    row = _gc_formula.get(cpd)
    rec = _rec_formula.get(cpd)
    if row is None or rec is None:
        return False
    eg, er = _elem_counts(row), _elem_counts(rec)
    if {e: n for e, n in eg.items() if e != "H"} != {e: n for e, n in er.items() if e != "H"}:
        return False
    return (eg.get("H", 0) - er.get("H", 0)) == (int(float(gc_charge.get(cpd, 0))) - int(_rec_charge.get(cpd, 0)))

# Every compound MFAToolkit was RUN on, whatever the outcome. parse_modelseed_
# gc_table() returns status==ok rows only, so it cannot distinguish "declined"
# from "never submitted" -- and that distinction is the whole point here.
SUBMITTED = set()
with open(th.thermo_path('ModelSEED', 'ModelSEED_GroupContribution.tsv')) as _fh:
    for _line in _fh:
        if _line.startswith('#'):
            continue
        _id = _line.split('\t', 1)[0]
        if _id.startswith('cpd'):
            SUBMITTED.add(_id)

print("%d compounds with a group-contribution energy" % len(gc))
print("%d compounds submitted to MFAToolkit (energy or stated refusal)" % len(SUBMITTED))


def resolve(cpd, stype, structure, aliases):
    """Direct lookup by ModelSEED id. No alias walk, no averaging.

    A compound whose structure the group decomposer declined gets the SENTINEL,
    not a skip. Returning None would leave whatever the alias route had written
    still sitting in the record -- a value derived from some KEGG or MetaCyc
    molecule, under a label that now claims to mean "computed from the
    structure we hold". 99 compounds were in exactly that state on the first
    pass; the point of this change is that no such value survives.
    """
    # Three outcomes (2026-09-15):
    #   energy in the table          -> the value
    #   submitted but declined       -> SENTINEL (GC ran and could not finish)
    #   never submitted              -> None, write nothing
    if cpd in gc:
        dg, dge = gc[cpd]
        q_gc = gc_charge.get(cpd)
        q_rec = _rec_charge.get(cpd)
        # Apply the proton shift ONLY when the GC species and the record share
        # the same heavy atoms and dH == dq (one H+ per unit of charge). Salt
        # records (counterion in the record formula but not the GC formula,
        # e.g. cpd00194) have a spurious charge difference that is not protons;
        # shifting those by 9.5*dq is wrong, so they keep the raw GC value.
        if q_gc is not None and q_rec is not None and q_gc != int(q_rec) \
                and _heavy_match(cpd):
            dg = round(float(dg) - HPLUS_DGF * (q_gc - int(q_rec)), 2)
        return [dg, dge]
    if cpd in SUBMITTED:
        return list(th.DEFAULT_DG_DGE)
    return None


# on_no_structure='skip' (2026-09-15, was 'default'): a compound with no
# structure was never submitted to the group decomposer, so it gets no entry
# rather than a sentinel. This resolves the question the previous comment here
# deferred -- the three sources now agree on how to say "no value": absence.
th.run_compound_update(compounds_helper, LABEL, resolve,
                       on_no_structure='skip')

# 'skip' only declines to WRITE; it leaves any sentinel a previous run left
# behind. Purge those explicitly, sparing the Convention A anchors stamped
# below (MFAToolkit declines them, but chemistry supplies their values).
_anchors = {a[0] for a in CONVENTION_A_ANCHORS}
_cd = compounds_helper.loadCompounds()
_purged = 0
for _cid, _entry in _cd.items():
    if _cid in SUBMITTED or _cid in _anchors:
        continue
    if th.drop_thermo(_entry, LABEL):
        _purged += 1
if _purged:
    print(f"Purged {_purged:,} GC entries for compounds never submitted to MFAToolkit")
    compounds_helper.saveCompounds(_cd)

# Post-run: stamp all Convention A anchors. MFAToolkit cannot decompose these
# standalone -- water comes back "unlabeled atoms:3", not an energy -- so their
# ΔfG values live only in the cue database and are injected here at the
# compound level. Unchanged by the move to direct lookup: the reason these need
# injecting was never the alias route, it is that the group decomposer has
# nothing to say about them.
compounds_dict = compounds_helper.loadCompounds()
touched = 0
for cpd_id, label_name, dg, dge in CONVENTION_A_ANCHORS:
    entry = compounds_dict.get(cpd_id)
    if entry is None:
        print(f"WARN: anchor compound {cpd_id} ({label_name}) missing from DB — skipping")
        continue
    if not isinstance(entry.get('thermodynamics'), dict):
        entry['thermodynamics'] = {}
    entry['thermodynamics'][LABEL] = [dg, dge]
    touched += 1
    print(f"Stamped Convention A anchor: {cpd_id} ({label_name}) {LABEL} = [{dg}, {dge}]")
if touched:
    compounds_helper.saveCompounds(compounds_dict)
