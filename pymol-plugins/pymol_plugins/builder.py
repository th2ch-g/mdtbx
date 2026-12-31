from collections import defaultdict

from pymol import cmd, editor


def _protein_atom(position, selection, name):
    expression = "polymer.protein"
    if selection:
        expression += f" and ({selection})"
    return f"{position} ({expression} and name {name})"


def addace(selection: str | None = None):
    """Cap an N-terminus. Use `mdtbx addace` to write Amber atom names."""
    nitrogen = _protein_atom("first", selection, "N")
    # A protonated terminus has no free valence for the new bond.
    cmd.remove(f"hydro and (neighbor ({nitrogen}))")
    editor.attach_amino_acid(nitrogen, "ace")
    print("ACE added")
    cmd.rebuild()


def addnme(selection: str | None = None):
    """Cap a C-terminus. Use `mdtbx addnme` to write Amber atom names."""
    oxygen = "name OXT"
    if selection:
        oxygen += f" and ({selection})"
    cmd.remove(oxygen)
    print("OXT atoms removed")
    carbon = _protein_atom("last", selection, "C")
    cmd.remove(f"hydro and (neighbor ({carbon}))")
    editor.attach_amino_acid(carbon, "nme")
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
