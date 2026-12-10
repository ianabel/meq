"""Two timing-proxy runs' deliveries against each other (proxy.py's
delivered.npz): for each Solve both reached, each kind's largest difference
relative to the reference's largest value of that kind, and for the slots
the worst slot family by name. The slots are grouped by the name before
their node index (R_j_12 into R_j).

usage: compare.py REFERENCE/delivered.npz OTHER/delivered.npz [FAMILY ...]

Each FAMILY named (R_mid, Vprime, dVprime_dx, ...) is printed on its own
beside the worst eight."""
import re
import sys

import numpy

a, b = numpy.load(sys.argv[1]), numpy.load(sys.argv[2])
named = sys.argv[3:]
names = [str(n) for n in a["slot_names"]]
family = [re.sub(r"_[0-9]+$", "", n) for n in names]
labels = []
for key in a.files:
    label = key.split("/")[0]
    if "/" in key and label not in labels and f"{label}/slots" in b.files:
        labels.append(label)
for label in labels:
    print(f"== {label}")
    for key in sorted(k for k in a.files if k.startswith(label + "/") and not k.endswith("/slots")):
        if key not in b.files:
            continue
        x, y = a[key], b[key]
        scale = numpy.max(numpy.abs(x))
        print(f"  {key[len(label) + 1:]}: {numpy.max(numpy.abs(x - y)) / scale:.3e} of its largest")
    x, y = a[f"{label}/slots"], b[f"{label}/slots"]
    worst = {}
    for i, f in enumerate(family):
        scale = numpy.max(numpy.abs(x[[j for j, g in enumerate(family) if g == f]]))
        miss = numpy.max(numpy.abs(x[i] - y[i])) / scale if scale > 0 else numpy.max(numpy.abs(x[i] - y[i]))
        worst[f] = max(worst.get(f, 0.0), miss)
    ranked = sorted(worst.items(), key=lambda item: -item[1])
    print("  slots, by family, relative to the family's largest: "
          + ", ".join(f"{f} {m:.2e}" for f, m in ranked[:8]))
    print(f"  slots, the median family: {numpy.median(list(worst.values())):.2e}")
    if named:
        print("  slots named: " + ", ".join(f"{f} {worst[f]:.2e}" if f in worst else f"{f} (none)" for f in named))
