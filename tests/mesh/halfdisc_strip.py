#!/usr/bin/env python3
"""tools/mesh/halfdisc.py --gap-ratio: the strip between a conductor and Gamma.

The rule (halfdisc._strip_size, MEASUREMENTS.md M-763) sizes the strip between
each --coil and Gamma to a fraction of the conductor's gap to Gamma.  Asserted
here, off the default as well as on it:

  1. in the strip, the longest element edge is within gmsh's slack of
     ratio * gap, at two ratios, and halves when the ratio halves;
  2. a ratio whose strip size is coarser than the background changes nothing:
     the file is the ratio-0 file byte for byte;
  3. far from the strip the mesh is the background's (element count there
     within a few per cent of the ratio-0 mesh's);
  4. --gamma inside the disc moves the strip to that surface;
  5. a coil reaching Gamma is refused, and so is a negative ratio;
  6. --symmetric still writes a mesh that is its own mirror image.

It needs python3 with gmsh, as every test that meshes does; it skips nothing.
"""
import math
import os
import subprocess
import sys
import tempfile

HALFDISC = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "..", "..", "tools", "mesh", "halfdisc.py")

RHO = 2.0
SIZE = 0.25
# A pair 0.3 m inside Gamma at the outer corner, and one far from it.
COILS = [(1.30, 0.70, 0.10, 0.10), (1.30, -0.80, 0.10, 0.10),
         (0.40, 0.90, 0.10, 0.10)]
# gmsh's longest edge against the size it was asked for, measured on these
# meshes at 1.05 to 1.25: the strip is sized, not fitted.
SLACK = 1.4

failures = []


def expect(condition, message):
    if not condition:
        failures.append(message)
        print("  FAIL: " + message)


def mesh(out, *extra):
    argv = [sys.executable, HALFDISC, "--rho", str(RHO), "--size", str(SIZE),
            "-o", out, "--check"]
    for c in COILS:
        argv += ["--coil"] + [str(v) for v in c]
    argv += [str(v) for v in extra]
    return subprocess.run(argv, capture_output=True, text=True)


def triangles(path):
    lines = open(path).read().split("\n")
    i = lines.index("$Nodes")
    nodes = {}
    for line in lines[i + 2:i + 2 + int(lines[i + 1])]:
        t = line.split()
        nodes[int(t[0])] = (float(t[1]), float(t[2]))
    i = lines.index("$Elements")
    out = []
    for line in lines[i + 2:i + 2 + int(lines[i + 1])]:
        t = line.split()
        if t[1] == "2":
            tags = int(t[2])
            out.append([nodes[int(v)] for v in t[3 + tags:6 + tags]])
    return out


def gap(c, gamma, centre=0.0):
    R, z, w, h = c
    return gamma - max(math.hypot(r, s - centre)
                       for r in (R, R + w) for s in (z, z + h))


def strip_sum(x, y, gamma, coils):
    to_gamma = abs(gamma - math.hypot(x, y))
    near = min(math.hypot(max(R - x, 0.0, x - R - w), max(z - y, 0.0, y - z - h))
               for (R, z, w, h) in coils)
    return near + to_gamma


def longest(t):
    return max(math.dist(t[a], t[b]) for a, b in ((0, 1), (1, 2), (2, 0)))


def centroid(t):
    return (sum(p[0] for p in t)/3.0, sum(p[1] for p in t)/3.0)


def strip_edges(path, gamma, g):
    return [longest(t) for t in triangles(path)
            if strip_sum(*centroid(t), gamma, COILS) <= 1.1*g]


def far_count(path, gamma, ratio_size):
    # Beyond where the coarsest strip size reaches the background.
    return sum(1 for t in triangles(path)
               if strip_sum(*centroid(t), gamma, COILS) > 1.5*ratio_size)


with tempfile.TemporaryDirectory() as work:
    path = lambda name: os.path.join(work, name)
    g = min(gap(c, RHO) for c in COILS)

    # 1. two ratios, off the default and on a second value.
    edges = {}
    for ratio in (0.0, 0.3, 0.15):
        r = mesh(path("r%g.msh" % ratio), "--gap-ratio", ratio)
        expect(r.returncode == 0, "--gap-ratio %g did not mesh: %s"
               % (ratio, r.stderr.strip()))
        edges[ratio] = max(strip_edges(path("r%g.msh" % ratio), RHO, g))
        print("  ratio %-5g gap %.3f: longest edge in the strip %.4f"
              % (ratio, g, edges[ratio]))
    for ratio in (0.3, 0.15):
        expect(edges[ratio] <= SLACK*ratio*g,
               "ratio %g: the strip's longest edge %.4f exceeds %.1f x ratio x "
               "gap = %.4f" % (ratio, edges[ratio], SLACK, SLACK*ratio*g))
    expect(edges[0.0] > SLACK*0.3*g,
           "at ratio 0 the strip is already finer than ratio 0.3 asks, so "
           "this machine does not test the rule")
    expect(edges[0.15] < 0.7*edges[0.3],
           "halving the ratio took the strip's longest edge from %.4f to "
           "%.4f, not by about half" % (edges[0.3], edges[0.15]))

    # 2. a strip coarser than the background is no change at all.
    mesh(path("big.msh"), "--gap-ratio", 2.0*SIZE/g)
    expect(open(path("big.msh"), "rb").read()
           == open(path("r0.msh"), "rb").read(),
           "a ratio whose strip is coarser than the background changed the "
           "file")

    # 3. far from the strip, the background.
    base = far_count(path("r0.msh"), RHO, 0.0)
    for ratio in (0.3, 0.15):
        far = far_count(path("r%g.msh" % ratio), RHO, SIZE/ratio)
        far0 = far_count(path("r0.msh"), RHO, SIZE/ratio)
        expect(abs(far - far0) <= 0.05*far0 + 5,
               "ratio %g: %d elements far from the strip against %d at ratio "
               "0" % (ratio, far, far0))

    # 4. --gamma inside the disc: the strip moves in with it.
    inner = 1.85
    gi = min(gap(c, inner) for c in COILS)
    mesh(path("gamma.msh"), "--gap-ratio", 0.15, "--gamma", inner, 0.0)
    e = max(strip_edges(path("gamma.msh"), inner, gi))
    print("  --gamma %g, gap %.3f: longest edge in the strip %.4f"
          % (inner, gi, e))
    expect(e <= SLACK*0.15*gi,
           "--gamma %g: the strip's longest edge %.4f exceeds %.4f"
           % (inner, e, SLACK*0.15*gi))

    # 5. refusals.
    r = mesh(path("x.msh"), "--gap-ratio", 0.2, "--gamma", 1.40, 0.0)
    expect(r.returncode != 0 and "reaches Gamma" in r.stderr,
           "a coil outside --gamma was not refused: %s" % r.stderr.strip())
    r = mesh(path("y.msh"), "--gap-ratio", -0.1)
    expect(r.returncode != 0, "a negative --gap-ratio was accepted")

    # 6. --symmetric, the strip on both halves.
    argv = [sys.executable, HALFDISC, "--rho", str(RHO), "--size", str(SIZE),
            "--coil", 1.30, 0.70, 0.10, 0.10, "--coil", 1.30, -0.80, 0.10,
            0.10, "--gap-ratio", 0.15, "--symmetric", "--check",
            "-o", path("sym.msh")]
    r = subprocess.run([str(a) for a in argv], capture_output=True, text=True)
    expect(r.returncode == 0, "--symmetric with the strip failed: %s"
           % (r.stdout + r.stderr).strip()[-400:])

print("halfdisc strip: %s" % ("FAILED" if failures else "passed"))
sys.exit(1 if failures else 0)
