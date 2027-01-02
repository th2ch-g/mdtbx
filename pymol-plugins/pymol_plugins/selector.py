from pymol import cmd


def _select(name, expression, model):
    if model is not None:
        expression = f"({expression}) and ({model})"
    cmd.select(name, expression)


def select_protein(model=None):
    common = "polymer.protein or (resn ACE) or (resn NME)"
    _select("prot", common, model)


def select_water(model=None):
    common = "(resn TIP3P or resn HOH or resn SOL or resn OPC or resn TIP3 or resn WAT or resn TP3)"
    _select("water", common, model)


def select_ion(model=None):
    common = "(resn K\\+ or resn Na\\+ or resn Cl- or resn CL or resn Cl or resn K or resn Na or resn NA)"
    _select("ion", common, model)


def select_lipid(model=None):
    common = "(resn PC or resn PA or resn OL or resn CHL)"
    _select("lipid", common, model)


def select_nonh(model=None):
    common = "not name H*"
    _select("nonh", common, model)


def select_template():
    select_protein()
    select_nonh()
    select_lipid()
    select_water()
    select_ion()
    cmd.hide("everything", "ion or water or lipid")
    cmd.deselect()


def _tleap_residue_numbers():
    """Map (object, atom index) to the sequential residue number tleap assigns."""
    numbers = {}
    for name in cmd.get_names("objects"):
        if cmd.get_type(name) != "object:molecule":
            continue
        atoms = []
        cmd.iterate(
            f"%{name}",
            "atoms.append((index, segi, chain, resi))",
            space={"atoms": atoms},
        )
        previous = None
        number = 0
        for index, *residue in sorted(atoms):
            if residue != previous:
                number += 1
                previous = residue
            numbers[name, index] = number
    return numbers


def find_ssbond(target_resname: str = "CYS", target_atomname: str = "SG", cutoff=3.0):
    selection = f"resn {target_resname} and name {target_atomname}"
    pairs = cmd.find_pairs(selection, selection, cutoff=float(cutoff))
    numbers = _tleap_residue_numbers()
    candidates = sorted(
        (
            cmd.get_distance(*(f"%{name} and index {index}" for name, index in pair)),
            pair,
        )
        for pair in map(sorted, pairs)
        if numbers[pair[0]] != numbers[pair[1]] or pair[0][0] != pair[1][0]
    )
    used = set()
    bonds = []
    for _distance, (first, second) in candidates:
        # Alternate locations of one residue count as one atom.
        residues = {(name, numbers[name, index]) for name, index in (first, second)}
        if used & residues:
            continue
        used |= residues
        bonds.append((first, second))
    print("amber ssbond commands:")
    for first, second in sorted(bonds):
        print(
            f"bond SYS.{numbers[first]}.{target_atomname} "
            f"SYS.{numbers[second]}.{target_atomname}"
        )
