"""STL -> printable outer shell (voxel based). Scale is unchanged, units: mm.

pip install -r requirements.txt
python stl_shell.py part.stl                 solid body -> part_shell.stl
python stl_shell.py part.stl --wall 1.2      hollow shell with a 1.2 mm wall
python stl_shell.py D:\\parts                 all STL files in a folder
"""
import argparse
import sys
import threading
import time
from pathlib import Path
import manifold3d
import numpy as np
import trimesh
from scipy import ndimage
from scipy.spatial import cKDTree
from skimage import measure

p = argparse.ArgumentParser()
p.add_argument("src", nargs="*", help="STL files or folders")
p.add_argument("--voxel", type=float, default=0.2, help="voxel size, mm (FDM: 0.2-0.4, resin: 0.1)")
p.add_argument("--gap", type=float, default=1.6, help="close gaps up to this width, mm")
p.add_argument("--wall", type=float, default=0, help="wall thickness, mm; 0 = solid")
p.add_argument("--min-body", type=float, default=8, help="remove pieces smaller than this, mm3")
p.add_argument("--thin", type=float, default=0.6, help="minimum thickness of thin elements, mm")
p.add_argument("--smooth", type=int, default=3, help="smoothing iterations")
p.add_argument("--tol", type=float, help="mesh simplification tolerance, mm (default 0.2 voxel; 0 = off)")
p.add_argument("--faces", type=int, default=1_500_000, help="maximum triangle count")
p.add_argument("--max-mvox", type=float, default=400, help="grid limit, millions of voxels")
a = p.parse_args()

# without options (double click or files dropped onto the exe) ask in the window
interactive = not any(x.startswith("-") for x in sys.argv[1:])
if interactive:
    if not a.src:
        a.src = [input("Drag an STL file or folder here and press Enter: ").strip().strip('"')]
    print("Mode: 1 = FDM (voxel 0.2), 2 = FDM fast (0.4), 3 = resin (0.1)")
    a.voxel = {"1": 0.2, "2": 0.4, "3": 0.1}.get(input("Choice [1]: ").strip(), 0.2)


class Stage:
    """Stage line with a timer (and percentage, if known)."""
    total = 7
    num = 0

    def __init__(self, name):
        Stage.num += 1
        self.name = f"  [{Stage.num}/{Stage.total}] {name}"
        self.percent = None

    def show(self):
        pct = "" if self.percent is None else f" {self.percent:3d}%"
        sec = int(time.time() - self.start)
        print(f"\r{self.name}{pct}  {sec // 60:02d}:{sec % 60:02d} ", end="", flush=True)

    def tick(self):
        while not self.done.wait(1):
            self.show()

    def progress(self, i, count):
        self.percent = int(100 * i / count)

    def __enter__(self):
        self.start = time.time()
        self.done = threading.Event()
        self.thread = threading.Thread(target=self.tick, daemon=True)
        self.show()
        self.thread.start()
        return self

    def __exit__(self, exc_type, *rest):
        self.done.set()
        self.thread.join()
        if exc_type is None and self.percent is not None:
            self.percent = 100
        self.show()
        print()


def rasterize(triangles, grid, origin, h, q, st):
    """Covers triangles with points (in batches), marks voxels, returns unique points."""
    edges = triangles - np.roll(triangles, 1, axis=1)
    longest = np.sqrt((edges ** 2).sum(axis=2)).max(axis=1)
    # number of edge subdivisions; triangles with the same number are processed together
    div = np.maximum(1, np.ceil(longest / (h * 0.7))).astype(np.int64)
    cost = (div + 1) * (div + 2) // 2
    total, done = cost.sum(), 0
    dims = np.ceil((np.array(grid.shape) * h) / q).astype(np.int64) + 2
    keys = []
    base = np.floor(origin / q).astype(np.int64) - 1
    for n in np.unique(div):
        group = triangles[div == n]
        i, j = np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing="ij")
        inside = i + j <= n
        u, v = i[inside] / n, j[inside] / n
        bary = np.stack([1 - u - v, u, v], axis=1)
        step = max(1, 1_000_000 // len(bary))
        for k in range(0, len(group), step):
            part = group[k:k + step]
            pts = np.einsum("pc,tcx->tpx", bary, part).reshape(-1, 3) - origin
            grid[tuple(np.round(pts / h).astype(np.int64).T)] = True
            c = np.round((pts + origin) / q).astype(np.int64) - base
            keys.append(np.unique((c[:, 0] * dims[1] + c[:, 1]) * dims[2] + c[:, 2]))
            done += len(part) * len(bary)
            st.progress(done, total)
            if sum(map(len, keys)) > 20_000_000:
                keys = [np.unique(np.concatenate(keys))]
    keys = np.unique(np.concatenate(keys))
    xy, z = np.divmod(keys, dims[2])
    x, y = np.divmod(xy, dims[1])
    return ((np.stack([x, y, z], axis=1) + base) * q).astype(np.float32)


def process(src):
    Stage.num = 0
    Stage.total = 8 if a.wall > 0 else 7
    print(f"{src.name}: reading file...", flush=True)
    mesh = trimesh.load(src, force="mesh")
    h = max(a.voxel, 0.05)
    while True:
        n = max(1, int(np.ceil(a.gap / 2 / h)))
        pad = n + 2
        shape = tuple(int(x) for x in np.ceil(mesh.extents / h) + 2 * pad + 1)
        if np.prod(shape, dtype=float) <= a.max_mvox * 1e6:
            break
        h *= 1.1
    print(f"{src.name}: {mesh.extents.round(1)} mm, grid {shape}, voxel {h:.2f} mm")
    origin = mesh.bounds[0] - pad * h

    grid = np.zeros(shape, dtype=bool)
    q = max(h / 2, 0.08)
    with Stage("rasterizing surface") as st:
        points = rasterize(mesh.triangles, grid, origin, h, q, st)

    with Stage("filling interior") as st:
        for i in range(n):
            st.progress(i, 2 * n + 1)
            grid = ndimage.binary_dilation(grid)
        st.progress(n, 2 * n + 1)
        grid = ndimage.binary_fill_holes(grid)
        for i in range(n):
            st.progress(n + 1 + i, 2 * n + 1)
            grid = ndimage.binary_erosion(grid)

    with Stage("refining surface") as st:
        t = max(a.thin / 2, 0.6 * h)
        core = ndimage.binary_erosion(grid)
        band = ndimage.binary_dilation(grid, iterations=int(np.ceil(t / h)) + 1) & ~core
        tree = cKDTree(points)
        phi = np.full(shape, h, dtype=np.float32)
        idx = np.argwhere(band)
        for i in range(0, len(idx), 100_000):
            st.progress(i, len(idx))
            j = idx[i:i + 100_000]
            d, _ = tree.query(origin + j * h, distance_upper_bound=t + h)
            phi[tuple(j.T)] = np.minimum(d - t, h)
        phi[core] = np.minimum(phi[core], -h / 2)
        # values very close to zero produce degenerate triangles and spikes after smoothing
        phi[np.abs(phi) < 0.01 * h] = 0.01 * h
        grid = phi < 0
        del core, band, idx, tree, points

    with Stage("finding separate bodies"):
        labels, count = ndimage.label(grid, structure=np.ones((3, 3, 3)))
        sizes = np.bincount(labels.ravel())
        keep = sizes * h ** 3 >= a.min_body
        keep[0] = False
    grid = keep[labels]
    phi[(phi < 0) & ~grid] = h
    del labels
    print(f"  separate bodies: {keep.sum()} (small ones removed: {count - keep.sum()})")
    if not grid.any():
        print("  nothing left, decrease --min-body")
        return

    if a.wall > 0:
        with Stage("hollowing"):
            depth = ndimage.distance_transform_edt(grid, sampling=h)
            limit = max(2 * h, a.wall) + h / 2
            hollow = depth > limit
            phi[hollow] = np.minimum(depth[hollow] - limit, h)
            del depth, hollow

    with Stage("building mesh"):
        v, f, _, _ = measure.marching_cubes(phi, 0.0, spacing=(h, h, h))
        out = trimesh.Trimesh(v + origin, f)
        if out.volume < 0:
            out.invert()
    with Stage("smoothing and simplifying"):
        if a.smooth:
            trimesh.smoothing.filter_taubin(out, iterations=a.smooth)
        tol = 0.2 * h if a.tol is None else a.tol
        if tol > 0:
            solid = manifold3d.Manifold(manifold3d.Mesh(
                vert_properties=out.vertices.astype(np.float32),
                tri_verts=out.faces.astype(np.uint32)))
            if solid.status() == manifold3d.Error.NoError:
                g = solid.simplify(tol).to_mesh()
                out = trimesh.Trimesh(g.vert_properties[:, :3], g.tri_verts, process=False)
        if len(out.faces) > a.faces:
            out = out.simplify_quadric_decimation(face_count=a.faces)
    dst = src.with_name(src.stem + "_shell.stl")
    with Stage("saving file"):
        out.export(dst)
    print(f"  done: {dst.name}, triangles {len(out.faces)}, watertight: {out.is_watertight}")


files = []
for name in a.src:
    src = Path(name)
    if src.is_file():
        files.append(src)
    elif name and src.is_dir():
        files += sorted(x for x in src.iterdir()
                        if x.suffix.lower() == ".stl" and not x.stem.endswith("_shell"))
if not files:
    print("No STL files found")
for x in files:
    try:
        process(x)
    except MemoryError:
        print(f"  {x.name}: out of memory, choose a larger voxel")
    except Exception as e:
        print(f"  {x.name}: error: {e}")
if interactive:
    input("Press Enter to exit...")
