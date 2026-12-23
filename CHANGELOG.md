# Changelog

All notable changes to this project are documented here. The project follows
[Semantic Versioning](https://semver.org): the version is in `VERSION`, and each release is
a git tag `vX.Y.Z`.

## [Unreleased]

Revised analysis of the BH–star campaign (same simulation data):

- Encounters labelled IONIZATION with negative initial total energy (5,994, from the PN energy offset at large
  $M_\bullet$) are removed everywhere (`pkg/scales.impossible_ionization`).
- The f_μ fit (`fmu_fit.json`) uses only binaries outside the Roche limit, $a(1-e) > 0.0225$ AU; the f_μ maps mask and
  hatch the excluded region.
- Loss-cone rate (`mutde_losscone.ipynb`): flux per binary $(a,e)$ cell before the $p(a,e)$ average; double-flare
  probability $P_{\rm 2F}$; competition with destructive outcomes (new `pkg/reduce_competition.py`); hard pairs
  renormalised; rate densities and the `horizon_inset` figure from the direct Monte Carlo; new figure `dgamma_dloga`
  and a systematics section.
- Branching figure: curves continue to zero-count neighbours.
- `THEORY.md` §19–20 updated.

## [1.0.0] — unreleased

First public release, accompanying Kritos & Perna (2026), *Tidally Induced Coda: Double Transients from Black Hole–Star Binary Encounters with Massive Black Holes*.

- Three-body code `simulation/smbh_binary.cpp` (SpaceHub, 1PN + 2PN + 2.5PN), built against
  SpaceHub commit `190777d6`.
- BH–star and star–star campaign generators and SLURM scripts (site settings in `env.local.sh`).
- Analysis notebooks for the μTDE cross sections, loss-cone rate, fallback delay, branching
  ratios and debris figure; the Yu & Lai (2024) comparison; the single-encounter debris lab.
- `scripts/get_data.py` to fetch the simulation data from Zenodo; `scripts/zenodo/` to publish it.
- Test suite (`tests/`) and continuous integration (build + tests on every push).
- `THEORY.md`: a self-contained tutorial on the physics (orbits, black holes, PN gravity, stars, binaries,
  three-body encounters, tidal disruption, debris) and numerical methods (SpaceHub's AR-chain integrator,
  Monte Carlo cross sections, loss-cone rates) behind the project.

Earlier history: the tag `starstar-yulai-code` marks the older version of `smbh_binary.cpp`
that produced the star–star collision data.
