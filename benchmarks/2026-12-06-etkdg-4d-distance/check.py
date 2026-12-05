"""Check saved wheel, production and independent-reference outputs."""
import gzip
import json
from collections import defaultdict
from pathlib import Path

root = Path(__file__).resolve().parent

def lines(name):
    with gzip.open(root / name, 'rt') as f:
        return f.read().splitlines()

def load(name):
    return json.loads('\n'.join(lines(name)))

reference = load('wheel-energy-gradient.json.gz')
production = lines('production-energy-gradient.txt.gz')
assert len(reference) == len(production) == 247
for mode, expected in [(0, (126, 0)), (1, (170, 247)),
                       (2, (159, 0)), (3, (247, 247))]:
    text = lines(f'reference-mode-{mode}.txt.gz')
    assert len(text) == 247
    energy_matches = gradient_matches = 0
    for index, (row, line) in enumerate(zip(reference, text)):
        fields = line.split()
        assert int(fields[0]) == index
        energy, *gradient = map(float, fields[1:])
        assert len(gradient) == len(row['gradient'])
        energy_matches += energy == row['energy']
        gradient_matches += gradient == row['gradient']
        if mode == 0:
            assert list(map(float, production[index].split())) == list(map(float, fields))
    assert (energy_matches, gradient_matches) == expected
    print(f'mode {mode}: energy {energy_matches}/247, gradient {gradient_matches}/247')

def check_trajectories(wheel_name, prod_name, cases, thresholds):
    wheel = load(wheel_name)
    prod = lines(prod_name)
    assert len(wheel) == len(prod) == cases * len(thresholds)
    grouped = defaultdict(list)
    for row, line in zip(wheel, prod):
        fields = line.split()
        index, iterations, status = map(int, fields[:3])
        coords = list(map(float, fields[3:]))
        assert (index, iterations) == (row['index'], row['iterations'])
        assert len(coords) == len(row['coords'])
        delta = max(abs(a-b) for a, b in zip(coords, row['coords']))
        grouped[iterations].append((delta, status == row['status']))
    for iterations, expected in thresholds.items():
        values = grouped[iterations]
        assert len(values) == cases
        within = sum(delta < 1e-8 for delta, _ in values)
        statuses = sum(status for _, status in values)
        assert (within, statuses) == expected
        print(f'{iterations} iterations: within 1e-8 {within}/{cases}, status {statuses}/{cases}, max {max(x for x, _ in values):.9g}')

check_trajectories('wheel-iterations.json.gz', 'production-iterations.txt.gz', 247,
                   {1:(247,247), 2:(247,247), 3:(247,247), 5:(247,247), 10:(247,247)})
check_trajectories('wheel-selected.json.gz', 'production-selected.txt.gz', 12,
                   {10:(12,12), 25:(11,12), 50:(10,12), 100:(2,12), 200:(1,12)})
