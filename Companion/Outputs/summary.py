import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from statistics import median

parser = argparse.ArgumentParser()
parser.add_argument('directory',type=Path)
folder = parser.parse_args().directory
limit = json.loads((Path(__file__).resolve().parents[1]/'Strip'/'inputs.json').read_text(encoding='utf-8-sig'))['threshold_MPa']
counts = defaultdict(lambda:[0,0,0,0,0,0])
groups = defaultdict(list)
with (folder/'bounds.csv').open(newline='') as f:
    for a in csv.DictReader(f):
        key = (a['force_N'],a['method'],a['scope'],a['output'])
        row = counts[key]
        row[0] += 1
        row[1] += float(a['reference_hi'])<=limit
        row[2] += float(a['reference_lo'])>limit
        row[3+('pass','fail','open').index(a['decision'])] += 1
with (folder/'radii.csv').open(newline='') as f:
    for a in csv.DictReader(f):
        key = (a['force_N'],a['method'],a['output'],a['support'],a['layers'])
        groups[key].append(float(a['terminal_radius']))
with (folder/'decisions.csv').open('w',newline='') as f:
    writer = csv.writer(f)
    writer.writerow('force_N method scope output total reference_pass reference_fail pass fail open'.split())
    for key,row in counts.items():
        writer.writerow((*key,*row))
with (folder/'medians.csv').open('w',newline='') as f:
    writer = csv.writer(f)
    writer.writerow('force_N method output support layers paths median_terminal_radius_MPa'.split())
    for key,g in groups.items():
        writer.writerow((*key,len(g),median(g)))

