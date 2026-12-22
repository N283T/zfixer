# zfixer

Pure-Zig, zero-Python / zero-OpenMM / zero-RDKit **PDBFixer** powered by [`zhyd`](https://github.com/N283T/zhyd) (hydrogen placement, Asn/Gln/His flip & H-bond rotator optimization, pKa titration + optional PROPKA 3.5.1) and [`zchem`](https://github.com/N283T/zchem) (exact covalent/vdW radii & PoseBusters physical/chemical pose validation).

## Features

- **PDB, mmCIF, `.pdb.gz`, and `.cif.gz` I/O**: native streaming reader/writer with `SSBOND` / `_struct_conn` disulfide preservation and automatic `.cif`/`.pdb` output selection.
- **Alternate conformations & chain selection**: resolves `altloc` to highest occupancy (`A` tie-break), selects `--model N`, and filters `--keep-chains` / `--remove-chains`.
- **Nonstandard residue replacement (126+ OpenMM PDBFixer table + `MODRES` / `_pdbx_struct_mod_residue`)**: converts `MSE → MET` (`SE → SD`), `SEP → SER`, `TPO → THR`, `PTR → TYR`, `CSO/CYX/CYM → CYS`, `KCX → LYS`, `PCA → GLU`, `HYP → PRO`, D-amino acids, etc.
- **Heterogen & solvent control (`--keep-heterogens`)**: `all`, `water` (PDBFixer `keepWater=True`), `ligands` (keeps drug ligands & catalytic metals while stripping waters & crystallization buffers like `SO4/GOL/EDO/PEG`), or `none` (`keepWater=False`).
- **In-place point mutations (`--mutate A:42:VAL`)**: preserves backbone + `Cβ` and rebuilds the new sidechain.
- **Missing internal loop reconstruction**: parses PDB `SEQRES` and mmCIF `_entity_poly_seq`, aligns via Gotoh affine-gap DP (with nonstandard normalization), builds missing loops into unoccupied space, and locally relaxes newly added atoms with original experimental atoms frozen (`0.000 Å` drift).
- **Missing heavy atoms & C-terminal `OXT`**: exact 3×3 SVD Kabsch template superposition + clash-avoiding `χ1` rotamer sweep (12 angles × 30°) + local bond/angle/repulsion CG relaxation.
- **Disulfide detection (`SG–SG ≤ 2.5 Å`)**: automatically emits `SSBOND` / `_struct_conn` and registers covalent bonds with `zhyd` so disulfide cysteines stay unprotonated.
- **In-memory `zhyd` hydrogen placement & optimization**: adds hydrogens at target `--ph` using pKa-driven protonation states (`zhyd` empirical or `-Dpropka=true` PROPKA 3.5.1) plus full `reduce`-grade Asn/Gln/His flip and OH/SH/NH3+ H-bond rotator optimization.
- **Built-in PoseBusters validation (`--validate-poses`)**: zero-RDKit, `zchem`-powered 8-check physical/chemical validity check on all retained HETATM ligands (connectivity, bond lengths, 1,3 angles, internal clash, planar ring flatness, protein distance/clash, and 3D voxel `ShapeTversky` volume overlap).

## Real-World PDB Benchmarks (Apple M5 Ultra, ReleaseFast)

| PDB Structure | Size (Final) | Repairs Applied | `zhyd` Hydrogens & Opt (`pH 7.4`) | PoseBusters (`--validate-poses`) | Wall Time |
|---|---:|---|---|---|---:|
| **`1CRN`** (Crambin) | 46 aa, 648 atoms | 3 disulfides detected | `+321 H`, 20 movers | — | **`2.0 ms`** |
| **`1UBQ`** (Ubiquitin) | 76 aa, 1,232 atoms | `-58` waters | `+630 H`, 28 movers | — | **`2.9 ms`** |
| **`2F4J`** (Abl kinase + VX-680) | 288 aa, 4,666 atoms | `-211` waters/buffers | `+2,305 H`, 97 movers | **`VX6`: `PB-valid (8/8)`**, `min_d=2.63 Å`, `vol_ov=0.00%` | **`22.6 ms`** |
| **`4HHB`** (Hemoglobin tetramer) | 578 aa, 9,087 atoms | `-223` waters/buffers, 4× HEM kept | `+4,529 H`, 198 movers | 4× `HEM` checked (detects Fe–His `2.14 Å` coord bond) | **`41.0 ms`** |
| **`1STP`** (Streptavidin + Biotin) | 146 aa, 2,091 atoms | **2 missing loops (`+24` aa)**, `+1 OXT`, `-84` waters | `+1,012 H`, 58 movers | **`BTN`: `PB-valid (8/8)`**, `min_d=2.58 Å`, `vol_ov=0.00%` | **`63.2 ms`** |

## Build & Usage

Requires Zig `0.17.1` with `../zhyd` and `../zchem` checked out alongside `zfixer`.

```bash
zig build -Doptimize=ReleaseFast
zig build test --summary all

# Optional: enable PROPKA 3.5.1 (LGPL-2.1) via zhyd/zpropka
zig build -Dpropka=true -Doptimize=ReleaseFast

# Repair a PDB/mmCIF structure for docking or MD prep
./zig-out/bin/zfixer 2f4j.cif.gz -o 2f4j_fixed.cif --ph 7.4 --keep-heterogens ligands --validate-poses --json report.json

# Mutate a residue and export clean PDB
./zig-out/bin/zfixer 1crn.cif.gz -o 1crn_T1V.pdb --mutate A:1:VAL --ph 7.0 --keep-heterogens none
```

## License

MIT (see [LICENSE](LICENSE)). Building with `-Dpropka=true` links `zpropka` (LGPL-2.1).
