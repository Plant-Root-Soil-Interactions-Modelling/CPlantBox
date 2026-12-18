"""
Checks parameter sets for errors and plausibility

if you encounter errors in the xml files that are not caught, 
please report them to the developers.

"""

import difflib
import os
import sys

import numpy as np

import plantbox as pb

OrganParameterRanges = {
    "a": [0.01, 2.5],
    "dx": [0.1, 1],
    "dxMin": [0.0, 0.1],
    "ldelay": [-1.0, 100.0],  # lateral emergence delay [day], -1 is the default
}

OrganParameterValues = {
    "organType": [pb.seed, pb.root, pb.stem, pb.leaf], 
    "subType": range(0, 100), 
    "multDelay": [0.0, 1.0]
}

RootParameterRanges = {
    "la": [0.0, 50.0],  # apical zone [cm]
    "lb": [0.0, 50.0],  # basal zone [cm]
    "ln": [0.0, 30.0],  # inter-lateral distance [cm]
    "lmax": [0.0, 500.0],  # maximal root length [cm]
    "r": [0.001, 50.0],  # initial growth rate [cm/day]
    "rlt": [1.0, 1e12],  # root life time [day]
    "theta": [0.0, np.pi],  # insertion angle [rad]
    "tropismN": [0.0, 30.0],  # number of tropism trials
    "tropismS": [0.0, 2 * np.pi],  # tropism sensitivity [1/cm]
    "lnk": [-1.0, 1.0],  # slope of inter-lateral distances [1]
    "hairsElongation": [0.0, 10.0],  # zone behind the tip without root hairs [cm]
    "hairsZone": [0.0, 100.0],  # length of the root hair zone [cm]
    "hairsLength": [0.0, 0.5],  # root hair length [cm]
}

RootParameterValues = {
    "tropismT": [0, 1, 2, 3, 4, 5, 6],
    "gf": [1, 2, 3],  # negexp, linear, CWLim
}

StemParameterRanges = {
    "la": [0.0, 50.0],
    "lb": [0.0, 50.0],
    "ln": [0.0, 50.0],
    "lmax": [0.0, 1000.0],
    "r": [0.001, 50.0],
    "rlt": [1.0, 1e12],
    "theta": [0.0, np.pi / 2],  # angle from parent stem [rad]
    "tropismN": [0.0, 30.0],
    "tropismS": [0.0, 2 * np.pi],
    "tropismAge": [0.0, 1000.0],  # age at which the tropism is switched [day]
    "RotBeta": [0.0, 1.0],  # revolution rotation
    "BetaDev": [0.0, 10.0],  # revolution rotation deviation
    "InitBeta": [0.0, 2.0],  # initial revolution rotation
    "delayNGStart": [0.0, 365.0],  # delay between stem creation and start of nodal growth [day]
    "delayNGEnd": [0.0, 365.0],  # delay between stem creation and end of nodal growth [day]
}
StemParameterValues = {
    "tropismT": [0, 1, 2, 3, 4, 5, 6],
    "gf": [1, 2, 3],
    "lnf": [0, 1, 2, 3, 4, 5],
    "nodalGrowth": [0, 1],
}

LeafParameterRanges = {
    "la": [0.0, 100.0],
    "lb": [0.0, 100.0],
    "lmax": [0.0, 200.0],
    "r": [0.001, 50.0],
    "rlt": [1.0, 1e12],
    "theta": [0.0, np.pi],
    "areaMax": [0.001, 2000.0],  # leaf area [cm²]
    "tropismN": [0.0, 30.0],
    "tropismS": [0.0, 2 * np.pi],
    "ln": [0.0, 50.0],  # distance between sub leaves [cm]
    "Width_petiole": [0.0, 10.0],  # width of petiole [cm]
    "Width_blade": [0.0, 100.0],  # width of blade [cm]
    "tropismAge": [0.0, 1000.0],  # age at which the tropism is switched [day]
    "RotBeta": [0.0, 1.0],  # revolution rotation
    "BetaDev": [0.0, 10.0],  # revolution rotation deviation
    "InitBeta": [0.0, 2.0],  # initial revolution rotation
    "geometryN": [2, 10000],  # leaf geometry resolution
}
LeafParameterValues = {
    "tropismT": [0, 1, 2, 3, 4, 5, 6],
    "gf": [1, 2, 3],
    "lnf": [0, 1, 2, 3, 4, 5],
    "shapeType": [0, 1, 2],
    "parametrisationType": [0, 1],
    "isPseudostem": [0, 1],
}

SeedParameterRanges = {
    "maxB": [0.0, 500.0],  # max basal roots
    "firstB": [0.0, 365.0],  # first basal root [day]
    "delayB": [0.0, 365.0],  # delay between basal roots [day]
    "nC": [0.0, 100.0],  # max roots per root crown
    "firstSB": [0.0, 1e9],  # first shoot borne root [day], 1e9: not used
    "delaySB": [0.0, 1e9],  # delay between shoot borne roots [day], 1e9: not used
    "delayRC": [0.0, 1e9],  # delay between root crowns [day], 1e9: not used
    "nz": [0.0, 100.0],  # distance between root crowns [cm]
    "firstTil": [0.0, 1e9],  # first tiller [day], 1e9: not used
    "delayTil": [0.0, 1e9],  # delay between tillers [day], 1e9: not used
    "maxTil": [0.0, 100.0],  # max number of tillers
    "simulationTime": [0.0, 3650.0],  # recommended simulation time [day]
    "seedPos.x": [-1000.0, 1000.0],  # seed position [cm]
    "seedPos.y": [-1000.0, 1000.0],
    "seedPos.z": [-1000.0, 1000.0],
}

SeedParameterValues = {
    "delayDefinitionRoot": [0, 1, 2],  # distance based, time based (parent), time based (lateral)
    "delayDefinitionShoot": [0, 1, 2],
}

OrganNames = {pb.seed: "Seed", pb.root: "Root", pb.stem: "Stem", pb.leaf: "Leaf"}


def message_(level, ot, subType, text):
    """Formats a message as '<level>: <organ> subType <subType>: <text>', level is 'Warning' or 'Error'."""
    return "{:s}: {:s} subType {:d}: {:s}".format(level, OrganNames[ot], subType, text)


def organParameters(plant, ot):
    """Returns the defined organ random parameters of organ type ot. For all organ types but seed, the
    subType 0 parameter set is skipped, it only exists as a prototype for reading the xml tags and is never written."""
    return [p for p in plant.getOrganRandomParameter(ot) if ot == pb.seed or p.subType > 0]


def checkFolder(folder_path, warnings=True):
    """Runs checkFile() on every .xml file in folder_path, printing the path before each attempt.
    If a file cannot be checked (checkFile() raises an exception), the error is printed and the next file is checked.

    warnings: if False, only serious errors are reported (see checkFile)."""
    for filename in sorted(os.listdir(folder_path)):
        file_path = os.path.join(folder_path, filename)
        if os.path.isfile(file_path) and filename.lower().endswith(".xml"):
            print(file_path)
            try:
                checkFile(file_path, warnings)
            except Exception as e:
                print(e)


def printSubTypes(file):
    """Prints the organ types and sub types defined in a single CPlantBox XML parameter file."""
    plant = pb.Plant()
    plant.readParameters(file)
    organ_names = {pb.seed: "Seed", pb.root: "Root", pb.stem: "Stem", pb.leaf: "Leaf"}
    print(file)
    for ot, name in organ_names.items():
        sub_types = sorted(p.subType for p in organParameters(plant, ot))
        print("  {:s}: {:s}".format(name, ", ".join(str(st) for st in sub_types) if sub_types else "-"))


def check_topology(plant):
    """
    Check that all organ types / sub types referenced in the successor rules (successorOT, successorST)
    are defined in the plant's parameter set. Prints an error for each undefined reference.

    Returns True if all referenced types are defined, False otherwise.
    """
    organ_names = {pb.seed: "Seed", pb.root: "Root", pb.stem: "Stem", pb.leaf: "Leaf"}
    defined = {ot: {p.subType for p in organParameters(plant, ot)} for ot in organ_names}
    ok = True
    for ot, name in organ_names.items():
        for p in organParameters(plant, ot):
            for i, sts in enumerate(p.successorST):
                for j, st in enumerate(sts):
                    # as in the C++ code, a missing successorOT entry defaults to the organ type of the parent
                    sot = p.successorOT[i][j] if i < len(p.successorOT) and j < len(p.successorOT[i]) else ot
                    if sot not in defined:
                        print(message_("Error", ot, p.subType, "successor rule {:d}: organ type {:g} is not defined".format(i, sot)))
                        ok = False
                    elif st not in defined[sot]:
                        print(message_("Error", ot, p.subType, "successor rule {:d}: {:s} subType {:d} is not defined".format(i, organ_names[sot], st)))
                        ok = False
    return ok


def check_reachability(plant):
    """
    Check that every defined organ type / sub type can be reached during growth. Prints an error for each violation.

    - seeds must have subType 0 only
    - roots of subType 1, 4, 5 and stems of subType 1 and 4 emerge from the seed
    - all other roots, stems and leaves must be reachable from these via the successor rules
      (successorOT, successorST), directly or over other organs

    Returns True if all defined organs are reachable, False otherwise.
    """
    organ_names = {pb.seed: "Seed", pb.root: "Root", pb.stem: "Stem", pb.leaf: "Leaf"}
    defined = {ot: {p.subType: p for p in organParameters(plant, ot)} for ot in organ_names}
    ok = True
    for st in sorted(defined[pb.seed]):
        if st != 0:
            print(message_("Error", pb.seed, st, "a seed must have subType 0"))
            ok = False
    reached = set()
    queue = [(pb.root, 1), (pb.root, 4), (pb.root, 5), (pb.stem, 1), (pb.stem, 4)]
    while queue:
        ot, st = queue.pop()
        if (ot, st) in reached or st not in defined.get(ot, {}):
            continue
        reached.add((ot, st))
        p = defined[ot][st]
        for i, sts in enumerate(p.successorST):
            for j, sst in enumerate(sts):
                # as in the C++ code, a missing successorOT entry defaults to the organ type of the parent
                sot = p.successorOT[i][j] if i < len(p.successorOT) and j < len(p.successorOT[i]) else ot
                queue.append((sot, sst))
    for ot in (pb.root, pb.stem, pb.leaf):
        for st in sorted(defined[ot]):
            if (ot, st) not in reached:
                print(message_("Error", ot, st, "is defined, but never reached from the seed or any successor rule"))
                ok = False
    return ok


def rewriteFile(file, out_file=None, show_diff=True):
    """
    Read a CPlantBox XML parameter file and write it again, to check if reading and writing preserves its content.

    out_file: file to write to, defaults to <file>_rewritten.xml (the input file is never overwritten, unless given as out_file)
    show_diff: print a unified diff if the content changed

    Returns True if the rewritten file is identical to the original, False otherwise.
    """
    if out_file is None:
        out_file = os.path.splitext(file)[0] + "_rewritten.xml"
    with open(file) as f:
        original = f.readlines()
    plant = pb.Plant()
    plant.readParameters(file)
    plant.writeParameters(out_file, "plant", True, True)
    with open(out_file) as f:
        rewritten = f.readlines()
    diff = list(difflib.unified_diff(original, rewritten, fromfile=file, tofile=out_file))
    if diff:
        if show_diff:
            sys.stdout.writelines(diff)
        return False
    if show_diff:
        print("rewriteFile(): {:s} is unchanged".format(file))
    return True


def rewriteFolder(folder_path):
    """Replaces every .xml file in folder_path by its rewritten version (read and written by CPlantBox),
    printing the path of each file and whether its content changed. The original files are overwritten."""
    for filename in sorted(os.listdir(folder_path)):
        file_path = os.path.join(folder_path, filename)
        if os.path.isfile(file_path) and filename.lower().endswith(".xml"):
            unchanged = rewriteFile(file_path, file_path, show_diff=False)
            print("rewritten:", file_path, "(unchanged)" if unchanged else "(changed)")


def checkFile(file, warnings=True):
    """
    Load a CPlantBox XML parameter file, initialise the plant, and run plausibility
    checks on all organ types (seed, root, stem, leaf).

    warnings: if False, warnings (advisory checks, e.g. parameter ranges, std dev, names)
    are omitted and only serious errors are reported.

    Returns a nested dict  results[organType][subType] -> bool (True = passed).
    Raises an Exception if the file cannot be opened or an organType mismatch is found.
    """
    results = {}

    try:
        plant = pb.Plant()
        plant.readParameters(file)
        plant.initialize(False)
    except Exception as e:
        raise Exception("Error: could not open file {:s}: {:s}".format(file, str(e)))

    organ_names = {pb.seed: "Seed", pb.root: "Root", pb.stem: "Stem", pb.leaf: "Leaf"}
    checkers = {pb.root: check_root, pb.stem: check_stem, pb.leaf: check_leaf, pb.seed: check_seed}

    for ot in [pb.seed, pb.root, pb.stem, pb.leaf]:
        results[ot] = {}
        for p in organParameters(plant, ot):
            if p.organType != ot:
                raise Exception(message_("Error", ot, p.subType, "organType mismatch {:g} (expected {:s}={:g})".format(p.organType, organ_names[ot], ot)))
            st = p.subType
            if st in results[ot]:
                raise Exception(message_("Error", ot, st, "is defined multiple times"))
            results[ot][st] = checkers[ot](p, warnings)

    check_topology(plant)
    check_reachability(plant)
    return results


def check_root(p, warnings=True):
    """
    Check plausibility of a RootRandomParameter set p.

    In addition to the shared organ checks, verifies:
    - la + lb <= lmax  (apical + basal zones must fit within total length)
    - lmaxs <= lmax    (std dev must not allow near-zero or negative lengths)
    - rs <= r          (std dev must not allow negative growth rates)

    warnings: if False, advisory checks are skipped.

    Returns True if all checks pass, False otherwise.
    """
    ok = check_organ(p, warnings)
    ok = check_range_(p, RootParameterRanges, warnings) and ok
    ok = check_values_(p, RootParameterValues) and ok
    if p.la + p.lb > p.lmax:
        if len(p.successorST) > 0:
            # laterals are created, the root grows to lb + la + inter-lateral distances, i.e. beyond lmax
            print(message_("Error", pb.root, p.subType, "la ({:g}) + lb ({:g}) = {:g} exceeds lmax ({:g}), the root becomes longer than lmax and has at most one branching point".format(p.la, p.lb, p.la + p.lb, p.lmax)))
            ok = False
        elif warnings:
            # without successors la and lb are ignored, and the root grows to lmax
            print(message_("Warning", pb.root, p.subType, "la ({:g}) + lb ({:g}) = {:g} exceeds lmax ({:g}), this has no effect as the root has no successors (lmax is used)".format(p.la, p.lb, p.la + p.lb, p.lmax)))
    if warnings and p.lmaxs > p.lmax > 0:
        print(message_("Warning", pb.root, p.subType, "lmax std dev ({:g}) exceeds lmax ({:g}), may produce near-zero lengths".format(p.lmaxs, p.lmax)))
        ok = False
    if warnings and p.rs > p.r > 0:
        print(message_("Warning", pb.root, p.subType, "r std dev ({:g}) exceeds r ({:g}), may produce negative growth rates".format(p.rs, p.r)))
        ok = False
    return ok


def check_seed(p, warnings=True):
    """
    Check plausibility of a SeedRandomParameter set p.

    In addition to the shared organ checks, verifies:
    - seedPos.z <= 0   (seed must be at or below the soil surface)
    - firstB <= simtime when maxB > 0  (at least one basal root must emerge within the simulation)

    warnings: if False, advisory checks are skipped.

    Returns True if all checks pass, False otherwise.
    """
    ok = check_organ(p, warnings)
    ok = check_range_(p, SeedParameterRanges, warnings) and ok
    ok = check_values_(p, SeedParameterValues) and ok
    if p.seedPos.z > 0:
        print(message_("Error", pb.seed, p.subType, "seedPos.z ({:g}) is above the soil surface (expected <= 0)".format(p.seedPos.z)))
        ok = False
    if p.maxB > 0 and p.firstB > p.simtime:
        print(message_("Error", pb.seed, p.subType, "firstB ({:g}) exceeds simtime ({:g}), no basal roots will emerge".format(p.firstB, p.simtime)))
        ok = False
    return ok


def check_stem(p, warnings=True):
    """
    Check plausibility of a StemRandomParameter set p.

    In addition to the shared organ checks, verifies:
    - la + lb <= lmax  (apical + basal zones must fit within total length)
    - lmaxs <= lmax    (std dev must not allow near-zero or negative lengths)
    - rs <= r          (std dev must not allow negative growth rates)

    warnings: if False, advisory checks are skipped.

    Returns True if all checks pass, False otherwise.
    """
    ok = check_organ(p, warnings)
    ok = check_range_(p, StemParameterRanges, warnings) and ok
    ok = check_values_(p, StemParameterValues) and ok
    if p.la + p.lb > p.lmax:
        print(message_("Error", pb.stem, p.subType, "la ({:g}) + lb ({:g}) = {:g} exceeds lmax ({:g})".format(p.la, p.lb, p.la + p.lb, p.lmax)))
        ok = False
    if warnings and p.lmaxs > p.lmax > 0:
        print(message_("Warning", pb.stem, p.subType, "lmax std dev ({:g}) exceeds lmax ({:g}), may produce near-zero lengths".format(p.lmaxs, p.lmax)))
        ok = False
    if warnings and p.rs > p.r > 0:
        print(message_("Warning", pb.stem, p.subType, "r std dev ({:g}) exceeds r ({:g}), may produce negative growth rates".format(p.rs, p.r)))
        ok = False
    if warnings and p.delayNGEnd < p.delayNGStart:
        print(message_("Warning", pb.stem, p.subType, "delayNGEnd ({:g}) is smaller than delayNGStart ({:g})".format(p.delayNGEnd, p.delayNGStart)))
        ok = False
    return ok


def check_leaf(p, warnings=True):
    """
    Check plausibility of a LeafRandomParameter set p.

    In addition to the shared organ checks, verifies:
    - la + lb <= lmax      (petiole + apical zones must fit within total length)
    - lmaxs <= lmax        (std dev must not allow near-zero or negative lengths)
    - leafGeometryX present when shapeType == 2  (2D shape requires geometry data)

    warnings: if False, advisory checks are skipped.

    Returns True if all checks pass, False otherwise.
    """
    ok = check_organ(p, warnings)
    ok = check_range_(p, LeafParameterRanges, warnings) and ok
    ok = check_values_(p, LeafParameterValues) and ok
    if p.la + p.lb > p.lmax:
        print(message_("Error", pb.leaf, p.subType, "la ({:g}) + lb ({:g}) = {:g} exceeds lmax ({:g}), no blade zone remains".format(p.la, p.lb, p.la + p.lb, p.lmax)))
        ok = False
    if warnings and p.lmaxs > p.lmax > 0:
        print(message_("Warning", pb.leaf, p.subType, "lmax std dev ({:g}) exceeds lmax ({:g}), may produce near-zero lengths".format(p.lmaxs, p.lmax)))
        ok = False
    if p.shapeType == 2 and len(p.leafGeometryX) == 0:
        print(message_("Error", pb.leaf, p.subType, "shapeType=2 (2D user-defined) but no leafGeometry is defined"))
        ok = False
    return ok


def check_organ(p, warnings=True):
    """
    Run checks that apply to every organ type (root, stem, leaf, seed).

    Checks OrganParameterRanges (a, dx, dxMin) and OrganParameterValues
    (organType, subType), then validates:
    - name length between 2 and 20 characters
    - dxMin >= dx/10  (minimum segment size should not be excessively small relative to dx)

    The dx range check and the dxMin/dx check are skipped for seeds, where dx is unused.

    warnings: if False, advisory checks (parameter ranges, name length, dxMin < 1.e-3) are skipped.

    Returns True if all checks pass, False otherwise.
    """
    pass_ = True
    is_seed = p.organType == pb.seed
    ranges = {k: v for k, v in OrganParameterRanges.items() if not (is_seed and k == "dx")}  # dx is unused for seeds
    pass_ = check_range_(p, ranges, warnings) and pass_
    pass_ = check_values_(p, OrganParameterValues) and pass_
    if warnings and len(p.name) < 2:
        print(message_("Warning", p.organType, p.subType, "name '{:s}' is short".format(p.name)))
        pass_ = False
    if warnings and len(p.name) > 20:
        print(message_("Warning", p.organType, p.subType, "name '{:s}' is long".format(p.name)))
        pass_ = False
    if warnings and not is_seed and p.dxMin >= p.dx / 10:
        print(message_("Warning", p.organType, p.subType, "dxMin ({:g}) should be maximal 1/10 of dx ({:g})".format(p.dxMin, p.dx)))
        pass_ = False
    if warnings and not is_seed and p.dxMin < 1.0e-3:
        print(message_("Warning", p.organType, p.subType, "dxMin ({:g}) is smaller than 1.e-3, which could lead to numerical instabilities when used as a mesh".format(p.dxMin)))
    return pass_


def check_range_(p, ranges, warnings=True):
    """
    Verify that each parameter listed in *ranges* falls within [min, max].

    ranges: dict mapping parameter name -> [min, max]
    warnings: range violations are only plausibility warnings, if False the check is skipped.
    Returns True if every parameter is within bounds, False otherwise (all violations are printed).
    """
    if not warnings:
        return True
    ok = True
    for name, r in ranges.items():
        v = p.getParameter(name)
        if v < r[0]:
            print(message_("Warning", p.organType, p.subType, "parameter '{:s}' has value {:g} which seems too small (limit is {:g})".format(name, v, r[0])))
            ok = False
        if v > r[1]:
            print(message_("Warning", p.organType, p.subType, "parameter '{:s}' has value {:g} which seems too large (limit is {:g})".format(name, v, r[1])))
            ok = False
    return ok


def check_values_(p, ranges):
    """
    Verify that each parameter listed in *ranges* holds one of the allowed values.

    ranges: dict mapping parameter name -> list/range of valid values
    Returns True if every parameter is valid, False otherwise (all violations are printed).
    """
    ok = True
    for name, r in ranges.items():
        v = p.getParameter(name)
        if not v in r:
            print(message_("Error", p.organType, p.subType, "parameter '{:s}' has invalid value {:g}, allowed values are {:s}".format(name, v, str(r))))
            ok = False
    return ok


if __name__ == "__main__":

    
    checkFolder("../../modelparameter/structural/plant", warnings = False)
    #checkFile("../../modelparameter/structural/plant/0.xml")
    # printSubTypes("../../modelparameter/structural/plant/0.xml")
    # rewriteFolder("../../modelparameter/structural/rootsystem")  # overwrites the files

    # TODO: convert shoot borne roots
