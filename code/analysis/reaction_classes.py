#!/usr/bin/env python3
"""Count the major reaction classes and biochemical GPR coverage from study SBML files."""
import argparse
from collections import Counter
from pathlib import Path
import xml.etree.ElementTree as ET

CORE = "{http://www.sbml.org/sbml/level3/version1/core}"
FBC = "{http://www.sbml.org/sbml/level3/version1/fbc/version2}"

def classify_reactions(path: Path) -> dict[str, int]:
    """Classify reactions structurally, then annotate biochemical GPR status."""
    root = ET.parse(path).getroot()
    model = root.find(CORE + "model")
    if model is None:
        raise ValueError(f"No SBML model in {path}")

    species = model.findall("./" + CORE + "listOfSpecies/" + CORE + "species")
    reactions = model.findall("./" + CORE + "listOfReactions/" + CORE + "reaction")
    species_compartment = {
        item.attrib["id"]: item.attrib.get("compartment", "") for item in species
    }
    counts: Counter[str] = Counter()

    for reaction in reactions:
        participant_ids = {
            item.attrib.get("species", "")
            for item in reaction.iter()
            if item.tag.split("}")[-1] == "speciesReference"
        }
        participant_ids.discard("")
        compartments = {species_compartment.get(item, "") for item in participant_ids}
        compartments.discard("")
        genes = {
            item.attrib.get(FBC + "geneProduct", item.attrib.get("geneProduct", ""))
            for item in reaction.iter()
            if item.tag.split("}")[-1] == "geneProductRef"
        }
        genes.discard("")

        if len(participant_ids) <= 1:
            counts["exchange_boundary"] += 1
        elif len(compartments) > 1:
            counts["transport"] += 1
        elif genes:
            counts["biochemical_with_gpr"] += 1
        else:
            counts["biochemical_without_gpr"] += 1

    counts["biochemical_total"] = (
        counts["biochemical_with_gpr"] + counts["biochemical_without_gpr"]
    )
    counts["total"] = len(reactions)
    classified_total = (
        counts["biochemical_total"]
        + counts["transport"]
        + counts["exchange_boundary"]
    )
    if classified_total != counts["total"]:
        raise ValueError(f"Classification is not exhaustive for {path}")
    return dict(counts)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", nargs="+",type=Path)
    for path in parser.parse_args().model:
        for metric,count in classify_reactions(path).items():
            print(f"{path.name}\t{metric}\t{count}")

if __name__=="__main__":
    main()
