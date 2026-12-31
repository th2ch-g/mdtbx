from collections import defaultdict

from pymol import cmd, editor


def _terminal_atom(selection, name, partner, pick):
    """Return the terminal N or C that no peptide bond uses.

    PyMOL's first and last follow the internal atom order, which need not be
    the sequence order.
    """
    expression = "polymer.protein"
    if selection:
        expression += f" and ({selection})"
    atoms = []
    cmd.iterate(
        f"{expression} and name {name} and not neighbor (name {partner})",
        "atoms.append((resv, model, index))",
        space={"atoms": atoms},
    )
    if not atoms:
        raise ValueError(f"No uncapped terminal {name} in {expression}")
    _number, model, index = pick(atoms)
    return f"%{model} and index {index}"


def _attach(atom, cap):
    # A named selection keeps pointing at the atom when removal shifts indices.
    target = cmd.get_unused_name("_cap")
    cmd.select(target, atom)
    try:
        # A hydrogen left by a builder or on NH3+ occupies the new bond.
        cmd.remove(f"hydro and (neighbor {target})")
        editor.attach_amino_acid(target, cap)
    finally:
        cmd.delete(target)


def addace(selection: str | None = None):
    """Cap an N-terminus. Use `mdtbx addace` to write Amber atom names."""
    _attach(_terminal_atom(selection, "N", "C", min), "ace")
    print("ACE added")
    cmd.rebuild()


def addnme(selection: str | None = None):
    """Cap a C-terminus. Use `mdtbx addnme` to write Amber atom names."""
    oxygen = "name OXT"
    if selection:
        oxygen += f" and ({selection})"
    cmd.remove(oxygen)
    print("OXT atoms removed")
    _attach(_terminal_atom(selection, "C", "N", max), "nme")
    print("NME added")


def rename_atomname_renumber(selection: str):
    """Name atoms by element and order, such as C1, C2, and CL1."""
    atoms = []
    cmd.iterate(
        selection,
        "atoms.append((model, index, name, elem))",
        space={"atoms": atoms},
    )
    counts = defaultdict(int)
    for model, index, name, element in atoms:
        element = element.upper() or name[0]
        counts[element] += 1
        new_name = f"{element}{counts[element]}"
        cmd.alter(f"%{model} and index {index}", f"name={new_name!r}")
        print(f"{name} renamed to {new_name}")
    cmd.rebuild()
    print(f"Final counts: {dict(counts)}")
