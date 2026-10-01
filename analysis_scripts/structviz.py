"""Render AlphaFold3 CIF models as Ca backbone traces coloured by pLDDT or by chain.

AlphaFold writes the per-atom pLDDT into the B_iso_or_equiv column, so the Ca
B-factor is the per-residue pLDDT.
"""
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from scipy.interpolate import splev, splprep

# AlphaFold's standard confidence palette: dark blue >90, light blue 70-90,
# yellow 50-70, orange <50
AF_CMAP = LinearSegmentedColormap.from_list(
    "alphafold", [(0.00, "#FF7D45"), (0.50, "#FFDB13"),
                  (0.70, "#65CBF3"), (0.90, "#0053D6"), (1.00, "#0053D6")])

CHAIN_COLORS = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3",
                "#937860", "#DA8BC3", "#8C8C8C"]


def read_ca(path):
    """Return list of (chain, resnum, resname, xyz, plddt) for all Ca atoms."""
    out = []
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        f = line.split()
        if f[3] != "CA":
            continue
        out.append((f[-2], int(f[-3]), f[5],
                    np.array([float(f[10]), float(f[11]), float(f[12])]),
                    float(f[14])))
    return out


def chains(path):
    """Group Ca records by chain -> {chain: (coords Nx3, plddt N)}."""
    rec = read_ca(path)
    d = {}
    for ch, num, name, xyz, pl in rec:
        d.setdefault(ch, []).append((num, xyz, pl))
    return {c: (np.array([x for _, x, _ in sorted(v)]),
                np.array([p for _, _, p in sorted(v)])) for c, v in d.items()}


def principal_view(all_coords):
    """Rotation matrix projecting onto the two largest principal axes."""
    c = all_coords - all_coords.mean(axis=0)
    _, _, vt = np.linalg.svd(c, full_matrices=False)
    return vt  # rows are principal axes


def smooth(coords, values, n_per_res=12):
    """Spline-smooth a backbone and interpolate its per-residue values."""
    if len(coords) < 4:
        return coords, values
    k = min(3, len(coords) - 1)
    tck, u = splprep(coords.T, s=0, k=k)
    uu = np.linspace(0, 1, max(len(coords) * n_per_res, 20))
    pts = np.array(splev(uu, tck)).T
    vals = np.interp(uu, u, values)
    return pts, vals


def helix_fraction(coords):
    """Crude secondary-structure summary: fraction of residues whose Ca(i)-Ca(i+4)
    distance is near the 6.2 A value characteristic of an alpha-helix."""
    if len(coords) < 5:
        return np.nan
    d = np.linalg.norm(coords[4:] - coords[:-4], axis=1)
    return float(((d > 4.5) & (d < 7.5)).mean())


def draw_structure(ax, path, color_by="plddt", lw=3.2, show_chain_legend=False,
                   elev_rot=None):
    """Draw a CIF model into ax. color_by is 'plddt' or 'chain'."""
    ch = chains(path)
    allc = np.vstack([c for c, _ in ch.values()])
    R = principal_view(allc)
    if elev_rot is not None:
        th = np.deg2rad(elev_rot)
        Rx = np.array([[1, 0, 0], [0, np.cos(th), -np.sin(th)], [0, np.sin(th), np.cos(th)]])
        R = Rx @ R
    centre = allc.mean(axis=0)

    segs, cols, zs, widths = [], [], [], []
    for i, (cid, (coords, pl)) in enumerate(sorted(ch.items())):
        proj = (coords - centre) @ R.T
        pts, vals = smooth(proj, pl)
        seg = np.stack([pts[:-1, :2], pts[1:, :2]], axis=1)
        zmid = (pts[:-1, 2] + pts[1:, 2]) / 2
        if color_by == "plddt":
            c = AF_CMAP(np.clip(vals[:-1], 0, 100) / 100)
        else:
            c = np.tile(np.array(_hex2rgba(CHAIN_COLORS[i % len(CHAIN_COLORS)])),
                        (len(seg), 1))
        segs.append(seg)
        cols.append(c)
        zs.append(zmid)
        widths.append(np.full(len(seg), lw))

    segs = np.concatenate(segs)
    cols = np.concatenate(cols)
    zs = np.concatenate(zs)
    widths = np.concatenate(widths)

    order = np.argsort(zs)                       # painter's algorithm
    zn = (zs[order] - zs.min()) / max(np.ptp(zs), 1e-9)
    shade = 0.68 + 0.32 * zn                     # depth cue
    cols_s = cols[order].copy()
    cols_s[:, :3] *= shade[:, None]
    lc = LineCollection(segs[order], colors=cols_s, linewidths=widths[order],
                        capstyle="round", joinstyle="round")
    ax.add_collection(lc)

    pts_all = segs.reshape(-1, 2)
    pad = 0.08 * max(np.ptp(pts_all[:, 0]), np.ptp(pts_all[:, 1]))
    ax.set_xlim(pts_all[:, 0].min() - pad, pts_all[:, 0].max() + pad)
    ax.set_ylim(pts_all[:, 1].min() - pad, pts_all[:, 1].max() + pad)
    ax.set_aspect("equal")
    ax.axis("off")
    return ch


def _hex2rgba(h):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)) + (1.0,)


def equalise_scale(axes, pad_frac=0.10):
    """Give a set of structure axes a common data-units-per-inch scale, so that
    models drawn side by side are directly comparable in size."""
    spans = []
    for ax in axes:
        x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
        spans.append(max(x1 - x0, y1 - y0))
    span = max(spans) * (1 + pad_frac)
    for ax in axes:
        x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
        ax.set_xlim(cx - span / 2, cx + span / 2)
        ax.set_ylim(cy - span / 2, cy + span / 2)
