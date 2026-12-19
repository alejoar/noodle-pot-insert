# /// script
# dependencies = ["manifold3d", "trimesh", "numpy", "matplotlib"]
# ///
"""Insert pot for the ceramic 'Noodle Bar' takeout-box planter. Units: mm.
Run: uv run build.py
"""
import numpy as np, trimesh
from manifold3d import Manifold, CrossSection, JoinType, OpType
Q = 96  # segments per full circle

# ---- measured ceramic ----
OPENING   = 99.2   # square hole in the top
DEPTH     = 110.0  # opening edge -> inside floor
FLOOR_W   = 80.0   # inside floor width
UNDER_W   = 110.0  # inside width just below the opening

OUT_TOP   = 126.6  # outside width just under the flaps
# Not measured - estimated from the photos:
C_FLOOR_T = 8.0    # ceramic floor thickness
C_RIM_T   = 6.0    # thickness of the top around the opening
OUT_BOT   = FLOOR_W + (OUT_TOP - UNDER_W)   # outside base width, assuming constant wall thickness
FLAP_LEN, FLAP_T, FLAP_CLIP = 40.0, 6.0, 12.0
FLAP_ANGLES = (25, 8, 25, 8)                # degrees above horizontal: right, back, left, front

# ---- insert parameters ----
TOP_W     = 97.0   # pot outer width at rim (1.1 mm clearance per side through the opening)
BOT_W     = 78.0   # pot outer width at its base
CORNER_R  = 10.0   # outer corner radius at the rim (generous, so it clears the opening's corners)
RISER_H   = 15.0   # water reservoir height under the pot
RIM_DROP  = 3.0    # pot rim sits this far below the opening edge
WALL      = 2.0
FLOOR     = 2.0
HOLE_D    = 6.0
HOLE_PITCH= 13.0
HOLE_N    = 5
LIFT_HOLE_D   = 4.0     # lifting holes near the rim, on two opposite walls
LIFT_HOLE_DROP= 8.0     # hole centre below the pot rim
LIFT_HOLE_Y   = (-15.0, 0.0, 15.0)   # outer pair: cord loop; centre: wire handle
RISER_W   = 70.0
RISER_WALL= 2.4

POT_H = DEPTH - RISER_H - RIM_DROP

def rsq(w, r):
    return CrossSection.square([w - 2*r, w - 2*r], center=True).offset(r, JoinType.Round, 2.0, Q)

def frustum(w_bot, w_top, h, r_top):
    s = w_top / w_bot
    return Manifold.extrude(rsq(w_bot, r_top / s), h, scale_top=(s, s))

def pot():
    outer = frustum(BOT_W, TOP_W, POT_H, CORNER_R)
    k = (TOP_W - BOT_W) / POT_H                       # width gain per mm of height
    ib, it = BOT_W - 2*WALL + k*FLOOR, TOP_W - 2*WALL + k*1
    inner = frustum(ib, it, POT_H - FLOOR + 1, CORNER_R - WALL).translate([0, 0, FLOOR])
    body = outer - inner
    off = (HOLE_N - 1) / 2
    holes = [Manifold.cylinder(FLOOR + 2, HOLE_D/2, -1.0, 32).translate([(i-off)*HOLE_PITCH, (j-off)*HOLE_PITCH, -1])
             for i in range(HOLE_N) for j in range(HOLE_N)]
    body -= Manifold.batch_boolean(holes, OpType.Add)
    for y in LIFT_HOLE_Y:
        body -= (Manifold.cylinder(TOP_W + 10, LIFT_HOLE_D/2, -1.0, 32).rotate([0, 90, 0])
                 .translate([-(TOP_W + 10)/2, y, POT_H - LIFT_HOLE_DROP]))
    return body

def riser():
    ring = rsq(RISER_W, 8) - rsq(RISER_W - 2*RISER_WALL, 8 - RISER_WALL)
    bar = CrossSection.square([RISER_W - 2, RISER_WALL], center=True)
    cs = ring + bar + bar.rotate(90)
    r = Manifold.extrude(cs, RISER_H)
    # arches at the bottom so water spreads between the cells
    arch = Manifold.cylinder(RISER_W + 10, 5, -1.0, Q).scale([1, 1, 1.4]).rotate([90, 0, 0]).translate([0, (RISER_W+10)/2, 0])
    for x in (-RISER_W/4, RISER_W/4):
        a = arch.translate([x, 0, 0])
        r = r - a - a.rotate([0, 0, 90])
    return r

def ceramic():
    H = DEPTH + C_FLOOR_T
    body = frustum(OUT_BOT, OUT_TOP, H, 6)
    ch = DEPTH - C_RIM_T
    cavity = frustum(FLOOR_W, UNDER_W, ch, 8).translate([0, 0, C_FLOOR_T])
    hole = Manifold.extrude(rsq(OPENING, 6), C_RIM_T + 40).translate([0, 0, H - C_RIM_T - 1])
    hw = OUT_TOP/2 - 3
    prof = CrossSection([[(-hw, 0), (hw, 0), (hw, FLAP_LEN - FLAP_CLIP), (hw - FLAP_CLIP, FLAP_LEN),
                          (-hw + FLAP_CLIP, FLAP_LEN), (-hw, FLAP_LEN - FLAP_CLIP)]])
    flap = Manifold.extrude(prof, FLAP_T).translate([0, 0, -FLAP_T])
    for i, a in enumerate(FLAP_ANGLES):
        f = flap.rotate([a, 0, 0]).translate([0, OUT_TOP/2 - FLAP_T, H]).rotate([0, 0, -90 + 90*i])
        body += f
    return body - cavity - hole

def export(m, name):
    mesh = m.to_mesh()
    t = trimesh.Trimesh(np.asarray(mesh.vert_properties)[:, :3], np.asarray(mesh.tri_verts))
    t.export(name)
    b = t.bounds
    print(f"{name}: {np.round(b[1]-b[0],1)} mm, volume {m.volume()/1000:.0f} cm3, watertight={t.is_watertight}")

p, r = pot(), riser()
c = ceramic()
export(p, "pot.stl"); export(r, "riser.stl"); export(c, "ceramic.stl")
asm = c + r.translate([0, 0, C_FLOOR_T]) + p.translate([0, 0, C_FLOOR_T + RISER_H])
export(asm, "assembly.stl")
# fit test: just the top 5 mm of the pot, to check it passes the ceramic opening
export(p.trim_by_plane([0, 0, 1], POT_H - 5).translate([0, 0, -(POT_H - 5)]), "fit-test-ring.stl")

# ---- section drawing for a fit check ----
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(7, 7))
def section(m, z0, color, label):
    cs = m.rotate([-90, 0, 0]).slice(0.01)             # vertical cut just off the centre plane
    for i, poly in enumerate(cs.to_polygons()):
        poly = np.asarray(poly)
        ax.fill(poly[:, 0], poly[:, 1] + z0, color=color, label=label if i == 0 else None)
section(p, RISER_H, "#d9534f", "pot"); section(r, 0, "#5b8def", "riser")
t = 6  # ceramic drawn schematically from the measurements
hw = lambda z: FLOOR_W/2 + (UNDER_W - FLOOR_W)/2 * z/(DEPTH - t)
for s in (-1, 1):
    ax.plot([s*FLOOR_W/2, s*hw(DEPTH-t), s*OPENING/2, s*OPENING/2], [0, DEPTH-t, DEPTH-t, DEPTH], "k-", lw=2,
            label="ceramic inside (from measurements)" if s == 1 else None)
ax.plot([-FLOOR_W/2, FLOOR_W/2], [0, 0], "k-", lw=2)
ax.set_aspect("equal"); ax.legend(loc="lower center", fontsize=8); ax.set_xlabel("mm"); ax.set_ylabel("mm above inside floor")
ax.set_title("Section through the centre"); fig.savefig("section.png", dpi=110)

# ---- 3D preview (small z-buffer renderer) ----
def tube(pts, d):
    b = Manifold.sphere(d/2, 12)
    return Manifold.batch_boolean([Manifold.batch_hull([b.translate(list(p)), b.translate(list(q))])
                                   for p, q in zip(pts[:-1], pts[1:])], OpType.Add)

zh = POT_H - LIFT_HOLE_DROP
xo = TOP_W/2 - (TOP_W - BOT_W)/POT_H/2 * LIFT_HOLE_DROP      # wall outer face at hole height
t = np.linspace(0, np.pi, 28)
def cord(sign, up):
    # loop through the outer hole pair; up=True pulled up for lifting, False draped on the soil
    y = -15*np.cos(t)*(1 + 0.5*np.sin(t))
    if up: x, z = xo - 5 - 10*np.sin(t), zh + 48*np.sin(t)
    else:  x, z = xo - 4 - 34*np.sin(t), zh - 1 - 5*np.sin(t)
    loop = np.c_[x, y, z]
    pts = np.r_[[[xo + 1.5, -15, zh]], loop, [[xo + 1.5, 15, zh], [xo + 1.5, -15, zh]]]
    pts[:, 0] *= sign
    return tube(pts, 3.0)
wire = tube(np.c_[(xo + 1)*np.cos(t), 0*t, zh + 45*np.sin(t)], 2.0)

def render(parts, elev, azim, size=820, ss=2, span=235, centre=(0, 0, 70)):
    e, a = np.radians(elev), np.radians(azim)
    f = -np.array([np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)])
    rgt = np.array([-np.sin(a), np.cos(a), 0]); up = np.cross(rgt, f)
    N = size*ss; img = np.full((N, N, 3), 0.33); zb = np.full((N, N), np.inf)
    L = np.array([0.35, -0.45, 0.82]); L /= np.linalg.norm(L)
    for m, col in parts:
        mesh = m.to_mesh(); v = np.asarray(mesh.vert_properties)[:, :3] - centre; tri = v[np.asarray(mesh.tri_verts)]
        n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]); n /= np.linalg.norm(n, axis=1)[:, None] + 1e-12
        n[n @ f > 0] *= -1                                         # face the camera
        shade = 0.38 + 0.62*np.clip(n @ L, 0, 1)
        X = (tri @ rgt/span + 0.5)*N; Y = (0.5 - tri @ up/span)*N; Z = tri @ f
        col = np.array(matplotlib.colors.to_rgb(col))
        for i in range(len(tri)):
            x, y, z = X[i], Y[i], Z[i]
            x0, x1 = max(int(x.min()), 0), min(int(x.max()) + 1, N - 1); y0, y1 = max(int(y.min()), 0), min(int(y.max()) + 1, N - 1)
            if x0 > x1 or y0 > y1: continue
            den = (y[1]-y[2])*(x[0]-x[2]) + (x[2]-x[1])*(y[0]-y[2])
            if abs(den) < 1e-9: continue
            gx, gy = np.meshgrid(np.arange(x0, x1 + 1) + 0.5, np.arange(y0, y1 + 1) + 0.5)
            w0 = ((y[1]-y[2])*(gx-x[2]) + (x[2]-x[1])*(gy-y[2]))/den
            w1 = ((y[2]-y[0])*(gx-x[2]) + (x[0]-x[2])*(gy-y[2]))/den
            w2 = 1 - w0 - w1; zz = w0*z[0] + w1*z[1] + w2*z[2]
            sub = zb[y0:y1+1, x0:x1+1]; ok = (w0 >= -1e-4) & (w1 >= -1e-4) & (w2 >= -1e-4) & (zz < sub)
            sub[ok] = zz[ok]; img[y0:y1+1, x0:x1+1][ok] = col*shade[i]
    return img.reshape(size, ss, size, ss, 3).mean((1, 3))

z0 = C_FLOOR_T + RISER_H
base = [(c, "#f4f2ec"), (r.translate([0, 0, C_FLOOR_T]), "#5b8def"), (p.translate([0, 0, z0]), "#c8643c")]
views = [("Cord loops: one pulled up, one resting on the soil", [(cord(1, True).translate([0, 0, z0]), "#2f2f2f"), (cord(-1, False).translate([0, 0, z0]), "#2f2f2f")]),
         ("Wire handle, standing up", [(wire.translate([0, 0, z0]), "#b9bcc2")])]
fig, axs = plt.subplots(1, 2, figsize=(14, 7.3))
for ax, (title, extra) in zip(axs, views):
    ax.imshow(render(base + extra, 38, -55)); ax.set_axis_off(); ax.set_title(title)
fig.tight_layout(); fig.savefig("preview.png", dpi=100)
