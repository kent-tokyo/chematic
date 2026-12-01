#!/usr/bin/env python3
"""Compare Indigo CML input and chematic direct CML output on frozen fixtures.

Run with Python environments containing both the local chematic build and
Indigo. No other version or broader CML compatibility is implied.
"""
import json
from pathlib import Path
import chematic
from indigo import Indigo

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'crates/chematic-mol/tests/data'
CASES = ('ethanol', 'benzene', 'ammonium', 'agent')


def components(reaction):
    return {
        'reactants': [m.canonicalSmiles() for m in reaction.iterateReactants()],
        'products': [m.canonicalSmiles() for m in reaction.iterateProducts()],
        'catalysts': [m.canonicalSmiles() for m in reaction.iterateCatalysts()],
    }


def main():
    indigo = Indigo()
    cases = []
    for name in CASES:
        source = (DATA / f'cml-reaction-indigo-{name}.xml').read_text()
        original = components(indigo.loadReaction(source))
        if name == 'agent':
            document = chematic.parse_cml_reaction_geometry(source)
            output = chematic.write_cml_reaction_geometry_direct(document)
        else:
            document = chematic.parse_cml_reaction(source)
            output = chematic.write_cml_reaction_direct(document)
        rewritten = components(indigo.loadReaction(output))
        if original != rewritten:
            raise SystemExit(f'{name}: component graphs or roles differ: {original} != {rewritten}')
        cases.append({'fixture': name, 'before': original, 'after': rewritten})
    print(json.dumps({'indigo_version': indigo.version(), 'scope': 'graph-only canonical component SMILES; includes one spectator; no geometry, arbitrary substances, coefficients or metadata', 'cases': cases}, indent=2))


if __name__ == '__main__':
    main()
