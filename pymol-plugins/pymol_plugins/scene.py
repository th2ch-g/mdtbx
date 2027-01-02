"""Superposition, residue listing, and center-of-mass measurements."""

import re

from pymol import cmd


# similar to alignto
# but super has a different algorithm from alignto
def super_all():
    obj_list = cmd.get_object_list("all")
    if not obj_list:
        return
    for obj in obj_list[1:]:
        cmd.super(obj, obj_list[0])
    cmd.zoom(obj_list[0])


def ls_res(selection):
    residues = set()
    cmd.iterate_state(1, selection, "residues.add((chain, resi, resn))", space=locals())
    residue_list = list(residues)
    residue_list.sort(key=_residue_sort_key)
    for chain, resi, resn in residue_list:
        print(f" Chain: {chain or '-'}  Residue: {resi}  Name: {resn}")


def _residue_sort_key(residue):
    chain, resi = residue[:2]
    match = re.fullmatch(r"([+-]?\d+)(.*)", resi)
    if match is None:
        return chain, 1, 0, resi
    return chain, 0, int(match.group(1)), match.group(2)


# set translate command
# this is effective when you use laptop without mouse
# select -> extract object -> MovO
def set_movo():
    cmd.button("L", "CtSh", "MovO")


def comdist(selection1, selection2):
    cmd.delete("com1 com2 comdist1-2")
    cmd.pseudoatom("com1", selection1)
    cmd.pseudoatom("com2", selection2)
    cmd.distance("comdist1-2", "com1", "com2")


def comangle(selection1, selection2, selection3):
    cmd.delete("coma1 coma2 coma3 comangle1-2-3")
    cmd.pseudoatom("coma1", selection1)
    cmd.pseudoatom("coma2", selection2)
    cmd.pseudoatom("coma3", selection3)
    cmd.angle("comangle1-2-3", "coma1", "coma2", "coma3")


def comdihedral(selection1, selection2, selection3, selection4):
    cmd.delete("comd1 comd2 comd3 comd4 comdihedral1-2-3-4")
    cmd.pseudoatom("comd1", selection1)
    cmd.pseudoatom("comd2", selection2)
    cmd.pseudoatom("comd3", selection3)
    cmd.pseudoatom("comd4", selection4)
    cmd.dihedral("comdihedral1-2-3-4", "comd1", "comd2", "comd3", "comd4")
