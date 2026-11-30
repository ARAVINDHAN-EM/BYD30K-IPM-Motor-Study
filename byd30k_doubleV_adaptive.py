"""
Motor-CAD Adaptive Template - BYD-30K style double-V IPM rotor (8p/48s)
-----------------------------------------------------------------------
What it does
  * Rebuilds the 2-layer V magnets + end air pockets from a few adaptive
    parameters (V angle, magnet length/thickness, web, bridge, pocket).
  * Auto-solves each layer's V depth so the pocket tip sits exactly
    "bridge" mm under the rotor OD (under the sleeve) - no manual depth.
  * Sets magnetisation direction for each magnet.
  * Checks the rib between layers and stops if it's too thin.
  * v7: web gap measured at the magnet corner (no L2 overlap in Maxwell).
  * v6: pocket corners filleted (stress), magnets left sharp so the
    Maxwell (AEDT) export works.

How to use
  1. BPM -> Radial -> Rotor type: Interior V (Web), Magnet layers = 2.
     Template magnets + pockets get reshaped here (extras deleted).
  2. Geometry -> Adaptive Templates -> enable, load this script, run.
  3. Tweak values in Adaptive Parameters tab, re-run.

Needs Motor-CAD 2024 R1+ with ansys-motorcad-core (pymotorcad).
Region names (L1_1Magnet1 ...) can differ by version - if you get a
"region not found" error, check names in Geometry -> Editor.
"""

import math

import ansys.motorcad.core as pymotorcad
from ansys.motorcad.core.geometry import Coordinate, Line

mc = pymotorcad.MotorCAD()

if not pymotorcad.is_running_in_internal_scripting():
    mc.set_variable("MessageDisplayState", 2)
    mc.set_visible(True)
    mc.reset_adaptive_geometry()

# ------------------------------------------------------------------
# Adaptive parameters (defaults = BYD-30K concept)
# ------------------------------------------------------------------
DEFAULTS = {
    # layer 1 = outer V (near airgap), layer 2 = inner V
    "L1 V Angle [deg]": 150.0,
    "L1 Magnet Length [mm]": 9.0,
    "L1 Magnet Thickness [mm]": 4.0,
    "L1 Web [mm]": 1.5,
    "L1 Pocket Length [mm]": 2.0,
    "L2 V Angle [deg]": 120.0,
    "L2 Magnet Length [mm]": 20.0,
    "L2 Magnet Thickness [mm]": 4.5,
    "L2 Web [mm]": 2.0,
    "L2 Pocket Length [mm]": 2.5,
    "Bridge Thickness [mm]": 1.2,
    "Min Rib Between Layers [mm]": 1.5,
    "Corner Fillet [mm]": 0.8,          # pocket (bridge-side) corners
    "Magnet Corner Fillet [mm]": 0.0,   # 0 = sharp magnets (Maxwell-export safe)
}
for name, val in DEFAULTS.items():
    mc.set_adaptive_parameter_default(name, val)
P = {name: mc.get_adaptive_parameter_value(name) for name in DEFAULTS}

poles = int(mc.get_variable("Pole_Number"))
# RotorDiameter = lamination OD (banding sits inside the airgap in Motor-CAD)
rotor_r = mc.get_variable("RotorDiameter") / 2.0


def region_angle(region):
    """Mean angle [deg] of a region's entity start points."""
    xs = [e.start.x for e in region.entities]
    ys = [e.start.y for e in region.entities]
    return math.degrees(math.atan2(sum(ys) / len(ys), sum(xs) / len(xs)))


# d-axis of pole 1 = read from the template's own L1 magnets (no guessing)
_a1 = region_angle(mc.get_region("L1_1Magnet1"))
_a2 = region_angle(mc.get_region("L1_1Magnet2"))
pole_centre = (_a1 + _a2) / 2.0
UPPER_MAG = 1 if _a1 > _a2 else 2  # which template magnet sits above the d-axis

# template pockets -> reused (reshaped) instead of adding new regions
pocket_regions = []
for nm in ["Rotor Pocket"] + [f"Rotor Pocket_{i}" for i in range(1, 30)]:
    try:
        pocket_regions.append(mc.get_region(nm))
    except Exception:
        pass
if len(pocket_regions) < 4:
    raise ValueError(f"Need 4 template pockets, found {len(pocket_regions)}")


# ------------------------------------------------------------------
# Geometry helpers (local frame: d-axis along +x)
# ------------------------------------------------------------------
def rot(x, y, deg):
    a = math.radians(deg)
    return (x * math.cos(a) - y * math.sin(a), x * math.sin(a) + y * math.cos(a))


def arm_points(apex, half_ang, s_a, s_b, t, sign):
    """4 corners of a rectangle on one V arm, from s_a to s_b along arm."""
    a = math.radians(half_ang)
    ux, uy = math.cos(a), sign * math.sin(a)
    nx, ny = -math.sin(a), sign * math.cos(a)  # outward normal (away from d-axis)
    pts = []
    for s, k in ((s_a, -1), (s_b, -1), (s_b, 1), (s_a, 1)):
        pts.append((apex + ux * s + k * nx * t / 2, uy * s + k * ny * t / 2))
    return pts


def max_r(pts):
    return max(math.hypot(x, y) for x, y in pts)


def solve_apex(half_ang, s_end, t, r_target):
    """Bisection on apex radius so the outermost corner hits r_target."""
    lo, hi = 0.0, r_target
    for _ in range(80):
        mid = (lo + hi) / 2
        if max_r(arm_points(mid, half_ang, 0, s_end, t, 1)) > r_target:
            hi = mid
        else:
            lo = mid
    return lo


def seg_dist(p, a, b):
    ax, ay = a
    bx, by = b
    px, py = p
    dx, dy = bx - ax, by - ay
    L2 = dx * dx + dy * dy
    u = 0 if L2 == 0 else max(0, min(1, ((px - ax) * dx + (py - ay) * dy) / L2))
    return math.hypot(px - (ax + u * dx), py - (ay + u * dy))


def poly_dist(p1, p2):
    d = float("inf")
    for A, B in ((p1, p2), (p2, p1)):
        for p in A:
            for i in range(len(B)):
                d = min(d, seg_dist(p, B[i], B[(i + 1) % len(B)]))
    return d


def to_region(region, pts, fillet_idx=(), r=0.0):
    region.entities.clear()
    g = [Coordinate(*rot(x, y, pole_centre)) for x, y in pts]
    for i in range(len(g)):
        region.add_entity(Line(g[i], g[(i + 1) % len(g)]))
    # round selected corners (stress relief at pocket / web corners)
    if r > 0:
        for i in fillet_idx:
            try:
                region.round_corner(g[i], r)
            except Exception as e:  # older pymotorcad or corner too tight
                print(f"Fillet skipped on {region.name} corner {i}: {e}")


# ------------------------------------------------------------------
# Build layers
# ------------------------------------------------------------------
layer_polys = {}
used_pockets = 0

for L in (1, 2):
    half = P[f"L{L} V Angle [deg]"] / 2.0
    mag_len = P[f"L{L} Magnet Length [mm]"]
    t = P[f"L{L} Magnet Thickness [mm]"]
    web = P[f"L{L} Web [mm]"]
    pocket = P[f"L{L} Pocket Length [mm]"]

    # start of magnet along the arm: the corner nearest the d-axis must stay
    # web/2 away from it (v7 fix - v6 measured at the centreline -> overlap)
    a_r = math.radians(half)
    s0 = (web / 2.0 + math.cos(a_r) * t / 2.0) / math.sin(a_r)
    s_mag = s0 + mag_len
    s_end = s_mag + pocket
    apex = solve_apex(half, s_end, t, rotor_r - P["Bridge Thickness [mm]"])

    layer_polys[L] = []
    for m in (1, 2):
        sign = 1 if m == UPPER_MAG else -1
        mag_pts = arm_points(apex, half, s0, s_mag, t, sign)
        pocket_pts = arm_points(apex, half, s_mag, s_end, t, sign)
        layer_polys[L].append(arm_points(apex, half, s0, s_end, t, sign))

        # magnet: reshape existing template magnet
        mag = mc.get_region(f"L{L}_1Magnet{m}")
        # magnets kept as clean 4-line rectangles by default: arcs on magnet
        # corners break the Maxwell export (split into sub-objects "...S3_1")
        to_region(mag, mag_pts, (0, 3), P["Magnet Corner Fillet [mm]"])
        # magnetise toward the inside of the V (towards airgap) for N pole
        br_local = sign * (half - 90.0)
        mag.br_angle = pole_centre + br_local
        mc.set_region(mag)

        # end air pocket: reshape one of the template pockets
        pk = pocket_regions[used_pockets]
        used_pockets += 1
        # bridge-side pocket corners (idx 1,2) rounded
        to_region(pk, pocket_pts, (1, 2), P["Corner Fillet [mm]"])
        mc.set_region(pk)

    print(f"Layer {L}: apex r = {apex:.2f} mm, depth at d-axis = {rotor_r - apex:.2f} mm")

# leftover template pockets (e.g. web-side ones) -> remove
for pk in pocket_regions[used_pockets:]:
    try:
        mc.delete_region(pk)
    except AttributeError:
        raise RuntimeError(
            "This pymotorcad has no delete_region - update ansys-motorcad-core "
            "(pip install -U ansys-motorcad-core) or send Claude the error."
        )

# ------------------------------------------------------------------
# Rib check between layers
# ------------------------------------------------------------------
rib = min(poly_dist(a, b) for a in layer_polys[1] for b in layer_polys[2])
print(f"Min rib between layers = {rib:.2f} mm")
if rib < P["Min Rib Between Layers [mm]"]:
    raise ValueError(
        f"Rib {rib:.2f} mm < {P['Min Rib Between Layers [mm]']} mm - "
        "open L1 V angle, shorten L2 magnet, or reduce thickness."
    )
