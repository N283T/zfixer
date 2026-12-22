# Notice

zpropka is a Zig port of **PROPKA 3.5.1** and is a derivative work of PROPKA.
It is distributed under the **GNU Lesser General Public License v2.1**, the
same license as PROPKA (see `LICENSE`).

- Upstream: https://github.com/jensengroup/propka (tag `v3.5.1`, commit `94142ff`)
- PROPKA authors: Jan H. Jensen group and PROPKA contributors.
- The parameter file `src/data/propka.cfg` is copied from PROPKA.
- `tests/data/` holds PROPKA's regression PDB files and reference results.
- Intentional differences from PROPKA are listed in `DEVIATIONS.md`.

Please cite PROPKA when using zpropka:

- Olsson, M. H. M.; Søndergaard, C. R.; Rostkowski, M.; Jensen, J. H.
  PROPKA3: Consistent Treatment of Internal and Surface Residues in Empirical
  pKa Predictions. *J. Chem. Theory Comput.* 2011, 7, 525–537.
  doi:10.1021/ct100578z
- Søndergaard, C. R.; Olsson, M. H. M.; Rostkowski, M.; Jensen, J. H.
  Improved Treatment of Ligands and Coupling Effects in Empirical Calculation
  and Rationalization of pKa Values. *J. Chem. Theory Comput.* 2011, 7,
  2284–2295. doi:10.1021/ct200133y
