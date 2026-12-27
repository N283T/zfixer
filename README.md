# zfixer

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25595782.svg)](https://doi.org/10.5281/zenodo.25595782)

Pure-Zig, zero-Python / zero-OpenMM / zero-RDKit **PDBFixer** powered by [`zhyd`](https://github.com/N283T/zhyd) (hydrogen placement, Asn/Gln/His flip & H-bond rotator optimization, pKa titration + optional PROPKA 3.5.1) and [`zchem`](https://github.com/N283T/zchem) (exact covalent/vdW radii & PoseBusters physical/chemical pose validation).

## Features

- **PDB, mmCIF, GROMACS `.gro`, `.pdb.gz`, and `.cif.gz` I/O**: native streaming reader/writer with hybrid-36 PDB atom/residue numbering (>99,999 atoms / >9,999 residues), `SSBOND` / `_struct_conn` disulfide records, `CRYST1` / `_cell` periodic unit cells, automatic `.cif`/`.pdb`/`.gro` (nanometer coordinates + periodic box + `SOL` / `OW/HW1/HW2` waters) output selection.
- **Alternate conformations & chain selection**: resolves `altloc` to highest occupancy (`A` tie-break), selects `--model N`, and filters `--keep-chains` / `--remove-chains`.
- **Nonstandard residue replacement (126+ OpenMM PDBFixer table + `MODRES` / `_pdbx_struct_mod_residue`)**: converts `MSE → MET` (`SE → SD`), `SEP → SER`, `TPO → THR`, `PTR → TYR`, `CSO/CYX/CYM → CYS`, `KCX → LYS`, `PCA → GLU`, `HYP → PRO`, D-amino acids, etc.
- **Heterogen & solvent control (`--keep-heterogens`)**: `all`, `water` (PDBFixer `keepWater=True`), `ligands` (keeps drug ligands & catalytic metals while stripping waters & crystallization buffers like `SO4/GOL/EDO/PEG`), or `none` (`keepWater=False`).
- **In-place point mutations (`--mutate A:42:VAL`)**: preserves backbone + `Cβ` and rebuilds the new sidechain.
- **Missing loop reconstruction (`--loop-engine geometric | zfold`)**: parses PDB `SEQRES` and mmCIF `_entity_poly_seq`, aligns via semi-global 3-state Gotoh affine-gap DP (free N/C-terminal tails, nonstandard normalization), and supports **both protein and DNA/RNA chains** across two engines:
  - `geometric` (default, pure CPU, milliseconds): unoccupied-arc loop builder (peptide `C–N` + phosphodiester `O3'–P` restraints) + $O(N)$ Verlet spatial neighbor-list CG relaxation with original experimental atoms frozen (`0.000 Å` drift).
  - `zfold` (Holo neural diffusion bridge, Metal GPU, **NVIDIA CUDA GPU**, & Pure-Zig CPU): automatically invokes [`zfold --inpaint`](https://github.com/N283T/zfold) (PATCHR++ TCD + LRD + junction relaxer across `boltz2`, `155m/410m/850m/3b`, `chai1`, `protenix2`, `esmfold2`, `bioemu2`, configurable via `--zfold-device auto|metal|cuda|cpu` & `--zfold-threads N` so full neural loop repair runs natively on Apple Metal, NVIDIA CUDA, or 100% CPU!) and, for ligand-capable models, exports retained HETATM ligands as self-contained CCD `.cif` files pinned in the binding pocket for **Holo ligand-aware loop completion**.
- **Missing heavy atoms & C-terminal `OXT`**: exact 3×3 SVD Kabsch template superposition + clash-avoiding `χ1` rotamer sweep (12 angles × 30°) + local bond/angle/repulsion CG relaxation.
- **Disulfide detection (`SG–SG ≤ 2.5 Å`)**: automatically emits `SSBOND` / `_struct_conn` and registers covalent bonds with `zhyd` so disulfide cysteines stay unprotonated.
- **In-memory `zhyd` hydrogen placement & optimization**: adds hydrogens at target `--ph` using pKa-driven protonation states (`zhyd` empirical or `-Dpropka=true` PROPKA 3.5.1), supports CCD-backed small-molecule ligand protonation via `--ccd <path>` (`.zccd` binary cache from `zhyd compile-dict`, `.cif`, or `.cif.gz`, loaded once and shared read-only across threads in `--batch` mode), runs `reduce`-grade Asn/Gln/His flip and OH/SH/NH3+ H-bond rotator optimization, and prunes inactive tautomeric H sentinels cleanly.
- **Explicit periodic solvent box & physiological ion placement (`--add-solvent`)**: builds an orthorhombic periodic TIP3P water box (`0.997 g/cm³`, `--box-padding`, default `10.0 Å`) with O(N) 3D spatial-hash overlap pruning, computes exact net solute formal charge from `zhyd`'s protonation states, places neutralizing counter-ions + physiological salt (`--ionic-strength`, default `0.15 M`, `--pos-ion`/`--neg-ion`), and writes standard `CRYST1` (PDB) / `_cell` + `_symmetry` (mmCIF) records.
- **Built-in PoseBusters validation (`--validate-poses`)**: zero-RDKit, `zchem`-powered 8-check physical/chemical validity check synced with upstream PoseBusters `dock.yml` thresholds (connectivity, bond lengths, 1,3 angles, internal clash, planar/double-bond flatness, protein distance/clash, and 3D voxel `ShapeTversky` volume overlap) on all retained HETATM ligands, exported cleanly in both CLI logs and `--json` (`pose_reports`).
- **Multithreaded Batch Processing (`--batch`)**: lock-free work-stealing thread pool with Longest-Processing-Time-First (LPT) file-size scheduling across directories (`-r`/`--recursive`), file manifests (`.txt/.csv/.tsv`), or multi-file lists; supports `--out-dir`, `--out-format cif|pdb|gro`, `--no-write`/`--validate-only` audit mode, `--skip-existing`/`--resume`, `--limit N`, `--fail-fast`, and automatic per-structure CSV + aggregate JSON summaries.

## Real-World PDB Benchmarks (Apple M5 Ultra, ReleaseFast)

| PDB Structure | Mode / Options | Size (Final) | Repairs, Hydrogens & Solvent | Validation (`--validate-poses` / Geometry) | Wall Time |
|---|---|---:|---|---|---:|
| **`1CRN`** (Crambin) | Dry repair (`pH 7.4`) | 46 aa, 648 atoms | 3 disulfides, `+321 H`, 20 movers | — | **`2.0 ms`** |
| **`1UBQ`** (Ubiquitin) | `--add-solvent` (`10 Å`, `0.15 M`) | 4,320 res, **13,907 atoms** | `+629 H`, `+4,216 HOH`, `+14 Na⁺ / +14 Cl⁻` (`net_q=0`) | `CRYST1 51.48×52.37×56.62 Å` | **`42.7 ms`** |
| **`2F4J`** (Abl kinase + VX-680) | `--keep-heterogens ligands --add-solvent` → `.cif` / **`.gro`** | 13,723 res, **44,772 atoms** | `-211` het, `+2,300 H`, `+13,338 HOH`/`SOL`, `+54 Na⁺ / +43 Cl⁻` (`solute_q=-11, net_q=0`) | **`VX6`: `PB-valid (8/8)`**, `min_d=2.63 Å`, `vol_ov=0.00%` | **`26.3 ms`** (`.cif`) / **`34.7 ms`** (`.gro`) |
| **`4HHB`** (Hemoglobin tetramer) | Dry repair (`pH 7.4`) | 578 aa, 9,087 atoms | `-223` het, 4× `HEM` kept, `+4,529 H`, 198 movers | 4× `HEM` checked | **`41.0 ms`** |
| **`1M17`** (EGFR kinase + Erlotinib) | **`--loop-engine zfold`** (`boltz2 bf16`, **Holo `AQ4`** / `155m`) + `--add-solvent` | 21,037 res, **67,126 atoms** | `-14` altlocs, **12-aa internal loop via PATCHR++**, `+1 OXT`, `+2,637 H`, `+20,577 HOH`, `+71 Na⁺ / +64 Cl⁻` (`net_q=0`) | **`AQ4`: `PB-valid (8/8)`** (`min_d=2.70 Å`, `0` clashes) + **323/323 `C–N` bonds (`max=1.350–1.417 Å`, 0 outliers)** | **`18.0 s`** (`boltz2` Holo) / **`5.1 s`** (`155m`) |
| **470 real PDBs** (`ub/` + `st/` `.cif.gz`) | **`--batch`** (30 threads, LPT, full `.cif` + CSV + JSON write) | **7,862,522 atoms** (470/470 ok, 0 err) | **`887` loops (`+7,440` res)**, **`+3,814,403 H`** (pKa + flip/rotator opt) | **`2,154` ligands** PoseBusters-checked (`1,262` PB-valid) | **`5.60 s`** (**`83.9 struct/s`**, **1.40M atoms/s**) |

## Build & Usage

Requires Zig `0.17.1` (`build.zig.zon` fetches the pinned public [`N283T/zhyd`](https://github.com/N283T/zhyd) and [`N283T/zchem`](https://github.com/N283T/zchem) dependencies automatically; `--loop-engine zfold` optionally invokes `zfold` in `PATH`).

```bash
zig build -Doptimize=ReleaseFast
zig build test --summary all

# Optional: enable PROPKA 3.5.1 (LGPL-2.1) via zhyd/zpropka
zig build -Dpropka=true -Doptimize=ReleaseFast

# Fast CPU repair + CCD-backed ligand hydrogens + PoseBusters validation + periodic TIP3P/NaCl MD box
./zig-out/bin/zfixer 2f4j.cif.gz -o 2f4j_md.cif --ccd components.zccd --ph 7.4 --keep-heterogens ligands \
  --add-solvent --box-padding 10 --ionic-strength 0.15 --validate-poses --json report.json

# Full end-to-end neural loop completion (Boltz-2 PATCHR++) + pKa H + MD box + PoseBusters
./zig-out/bin/zfixer 1m17.cif.gz -o 1m17_md.cif --loop-engine zfold --zfold-model boltz2 --zfold-quant bf16 \
  --ph 7.4 --keep-heterogens ligands --add-solvent --validate-poses

# 100% CPU neural loop completion (works on Linux x86_64/aarch64 & macOS with zero GPU: 14.2 s on 1UBQ!)
./zig-out/bin/zfixer gapped.pdb -o fixed.cif --loop-engine zfold --zfold-model 155m --zfold-quant q8 --zfold-device cpu --zfold-steps 50

# Mutate a residue and export clean PDB
./zig-out/bin/zfixer 1crn.cif.gz -o 1crn_T1V.pdb --mutate A:1:VAL --ph 7.0 --keep-heterogens none

# Multithreaded batch repair + PoseBusters audit over a directory (or manifest .txt/.csv)
./zig-out/bin/zfixer --batch ./pdb_dir --recursive --out-dir ./fixed_out \
  --ph 7.4 --keep-heterogens ligands --validate-poses --skip-existing --json summary.json

# Ultra-fast validate-only PoseBusters + repair audit (no output structure files written)
./zig-out/bin/zfixer --batch ./docked_poses --no-write --validate-poses --summary-csv audit.csv
```

## License

MIT (see [LICENSE](LICENSE)). Building with `-Dpropka=true` links `zpropka` (LGPL-2.1).
