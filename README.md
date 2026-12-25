# stl-shell

**English** | [Русский](README.ru.md)

Turns a messy STL assembly into a clean, printable outer shell: internal parts are removed,
narrow gaps are closed, and the result is rebuilt from a voxel grid.

## How it works

1. The surface is rasterized into voxels.
2. Narrow gaps are closed and everything unreachable from outside is filled.
3. The surface is refined using the distance to the original mesh; thin elements are thickened.
4. A new mesh is built with marching cubes, smoothed and simplified.

## Usage

Input units are millimetres, at print scale. The result is saved next to the source as `*_shell.stl`.

Double-click `stl_shell.exe`, or drag STL files onto it and pick a mode. From the command line:

```
python stl_shell.py part.stl
python stl_shell.py part.stl --voxel 0.1          # resin
python stl_shell.py D:\parts --voxel 0.4          # whole folder, fast draft
```

| Option | Default | Meaning |
|---|---|---|
| `--voxel` | 0.2 | voxel size, mm |
| `--gap` | 1.6 | close gaps up to this width, mm |
| `--thin` | 0.6 | minimum thickness of thin elements, mm |
| `--wall` | 0 | wall thickness of a hollow shell; 0 = solid |
| `--min-body` | 8 | drop pieces smaller than this, mm³ |
| `--smooth` | 3 | smoothing iterations |
| `--tol` | 0.2 × voxel | simplification tolerance, mm; 0 = off |
| `--faces` | 1500000 | maximum triangle count |
| `--max-mvox` | 400 | grid limit, millions of voxels (the voxel grows to fit) |

## Install / build

Python 3.13 is recommended (some packages had no ready builds for 3.15 at the time of writing).

```
pip install -r requirements.txt
```

To build a standalone Windows exe, run `build.bat`; the result is `dist\stl_shell.exe`.

## Limitations

- Details and gaps smaller than the voxel are distorted or lost.
- The surface grows outward by about half of `--thin`, so check fits and small holes.
- Sharp edges are slightly rounded.
- Memory use grows with the cube of resolution.

## License

MIT
