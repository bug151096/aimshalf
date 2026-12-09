# Changelog

## Unreleased

### Documentation
- Installation and User Guides are now Markdown (`docs/INSTALL.md`, `docs/USER_GUIDE.md`);
  the PDFs are built from them with `python docs/build_guides.py` (`pip install -e ".[docs]"`).
- Guides updated to 0.4.0: GitHub URL, folder name `aimshalf`, `git checkout v0.4.0`,
  27 tests; new User Guide section on shell DFT-1/2 (7.2, example 9.6, configuration keys).
- README: system requirements and `git clone` in the installation section; shell DFT-1/2
  removed from "Not implemented".
- `examples/aimshalf.yaml`: shell DFT-1/2 keys.

## 0.4.0 — 2026-11-24

Shell DFT-1/2 (Xue et al., Comput. Mater. Sci. 153, 493 (2018)); first step towards
occupation-dependent DFT-1/2.

### Added
- Shell trimming: `trimming_theta(..., r_in=)`. For r_in > 0,
  Theta = A{1 - [2(r - r_in)/(r_out - r_in) - 1]^p}^3 on [r_in, r_out], 0 outside.
  r_in = 0 is the standard function, bit for bit.
- `shell: true` in aimshalf.yaml: for each channel, (r_in, r_out) maximize the gap by
  coordinate ascent (`maximize_shell`): standard r_out first, then r_in at fixed r_out
  and r_out at fixed r_in, up to `shell_rounds` rounds. New keys `shell` (false),
  `shell_rounds` (3), `rin_min` (0), `shell_min_width` (0.3 bohr).
- Shell runs go to `rin<r_in>_rout<r_out>/`; runs with r_in = 0 keep the
  `cut_X.XXX/` names, so finished standard runs are reused. SEP files:
  `sep_<species>_cut<r_in>-<r_out>.dat`.

### Changed
- `aimshalf_status.txt` "best so far" names the swept variable (r_cut, r_in or r_out)
  and its run folder. The `step` column of `aimshalf_results.dat` says what a row
  varies (`r_in @ r_out=...`); the first two columns are unchanged.
- With `shell: false` (default), execute behaves as in 0.3.0.

### Validation
- GaAs (PBE, tight, no SOC, As-p 1/2, fundamental gap): standard r_cut = 3.81 bohr,
  1.590 eV; shell r_in = 1.34, r_out = 3.37 bohr, 2.087 eV at Gamma (41 aims runs).
  As-p 1/2 alone overcorrects with a shell; Xue 2018 split the GaAs hole 1/4 Ga + 1/4 As.



## 0.3.0 — 2026-10-30

Parity with minushalf: band edges, shared holes, conduction corrections.

### Changed
- The control.in keyword of the FHI-aims hook is now `aimshalf_potential` (the old
  name `external_atomic_potential` is still accepted). **Rebuild FHI-aims** with the
  current hooks; `execute` stops with a clear message if the aims binary does not know
  the new keyword.
- FHI-aims is no longer patched with `.patch` files, which contained lines of FHI-aims
  source: `fhiaims/install_hooks.py` adds the aimshalf lines to the user's own FHI-aims
  tree (`--check`, `--remove`). On pristine 260331.1 and 261002 the result is
  byte-identical to the former patches. aimshalf now distributes no FHI-aims code.
- `indirect: false` is now the default, as in minushalf: the smallest **direct** gap is
  maximized and the VBM/CBM character is taken at that k-point. Set `indirect: true` for
  the 0.2 behaviour (fundamental gap).
- `vf` splits the half electron in whole percent, `round(100 p / sum p)`, as minushalf.
- `band-gap` prints k-point and state numbers (used by `band-character` and `overwrite_*`).

### Added
- Conduction corrections, as in minushalf: correction codes `c`, `cf`, `vc`, `vfc`,
  `vcf`, `vfcf`. Conduction channels come from the CBM character (`cf`: above
  `conduction_threshold`, default 9 %), use amplitude -|A| (repulsive) and are optimized
  after the valence channels, which stay fixed. `cbm_characters`; explicit mode with
  `conduction_corrections: {Al: {s: 0.5}}`.
- `divide_character`: an atom with n nearest neighbours of its own species gets
  1/(1+n) of its share of the half electron (Si: 1/4 e); n from geometry.in or forced
  with `divide_character: [[species, l, n], ...]`, as in minushalf.
- `indirect` option; `-i` in `band-gap`, `vbm-character`, `cbm-character`.
- `band-character K BAND` command.
- `overwrite_vbm`, `overwrite_cbm`, `vbm_characters` options.


## 0.2.0 — 2026-10-28

### Fixed
- Finished runs (`cut_X.XXX/`, `pbe_ref/`) are reused only if they were made from the
  same inputs. Each run folder stores `aimshalf_fingerprint.json` (hashes of control.in,
  geometry.in, SEP files, and the aims binary). A folder that does not match is renamed
  `stale_<name>_<time>/` (never deleted) and the run is repeated. Before, any finished
  `aims.out` was reused, even after changing the aims version or the correction.
- `vbm-character` / `cbm-character` sum the character over degenerate states (e.g. the
  4-fold Γ8 VBM with SOC); a single state of a degenerate set has an arbitrary composition.
- `aimshalf.yaml` is read from the `--dir` folder, not only from the current folder.
- `pyyaml` declared as a dependency.
- A non-editable install (`pip install .`) now fails with a clear message; the source
  folder can also be given with `AIMSHALF_ROOT`.

### Changed
- `gen-sep` with several `-c` options builds one SEP per channel (own atomic run) and sums
  them, the same scheme `execute` uses (and minushalf). Before, all charge was removed in
  a single atomic calculation.
- `vbm-character` / `cbm-character` read all `bandmlk*.out` of `--dir` by default;
  `--k-index` removed (the edge is located automatically).
- `minushalf.yaml` is no longer read (its keys are not aimshalf's).
- Help text for every command; `aimshalf --version`.
- Validation L2 is now a pass/fail check: aimshalf's multi-channel SEP file vs the sum
  of minushalf's per-channel SEPs (was an informational comparison of the old scheme).
  22/22 checks pass.

### Added
- Pre-flight checks in `execute` (missing inputs, aims binary, atomic solver, band
  lines, species and orbitals, xc mismatch) before anything starts.
- Warning when the optimal r_cut is at the edge of the search range.
- `reuse_unverified` option (reuse pre-0.2 runs without fingerprint).
- Automated tests (`pytest`): run reuse/invalidation, multi-channel SEP, parsers.
- Optional dependencies: `pip install -e ".[dev]"` (pytest, matplotlib).
- `examples/aimshalf.yaml`, rewritten README, CHANGELOG, GPL-3.0 LICENSE.

### Repository
- FHI-aims 261002 patch (`fhiaims/aimshalf-fhiaims-261002.patch`); the 260331.1 patch
  does not apply to 261002. The module is now built only in library `aims4` (it was
  listed twice in CMakeLists.txt). Install tests pass on 261002.
- `fortran/` and `cluster_install/` merged into `fhiaims/`; the reference copy of the
  module now matches the one in the patches.
- `atom/fixtures/` keeps only the per-element `INP` files aimshalf uses (minushalf's VASP
  test data, POTCARs and VTOTALs removed); `demo/` removed.

## 0.1.0 — 2026-10-02
First working version: SEP generation with minushalf's atomic solver, FHI-aims patch
(`external_atomic_potential`), `execute` with coarse scan + golden-section r_cut
optimization, automatic channel selection (`v`, `vf`) from a PBE Mulliken run, one r_cut
per channel, status/log/results files, background execution and restart.
