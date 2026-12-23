# Changelog

All notable changes to CommunityEcology.jl are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the package uses
[semantic versioning](https://semver.org/).

## [0.1.2] - 2026-12-23

### Changed

- `read_newick` no longer relies on closures that share its variables, so the package also runs in
  [Tuar](https://github.com/EvoArt/Tuar). Results are unchanged.

## [0.1.1] - 2026-12-07

### Added

- `Ordination(points, metadata; method, distance, axislabels)`: an `Ordination` from saved
  coordinates and their metadata, e.g. to plot an ordination written to disk.
- `plot_ordination` / `plot_ordination!`: `markerby` (metadata column for the marker),
  `palette` and `markers` (vectors matched to the sorted levels, or Dicts from level to style),
  `alpha` for the sample points, and `centroids=true` (with `centroidmarker`, `centroidsize`):
  a centroid per `colorby` group, joined by dashed lines to the centroid of each `markerby`
  subgroup or to each point.
- `plot_composition` / `plot_composition!`: `features` and `colors` to choose and colour the
  plotted features, `sortby` to order samples by metadata columns (`column` or
  `column => level order`), `above` / `below` for labelled brackets over runs of samples
  (`grouplabels`, `groupcolors`), and `barwidth`, `bracketwidth`, `fontsize`.
- Docstrings with signatures for the accessors, alpha-diversity indices and plot functions.
- CI coverage (Codecov) and README badges; TagBot for tagging registered versions.

### Changed

- Tests skip the Microbiome.jl round trip when Microbiome cannot be loaded.

## [0.1.0] - 2026-11-25

First registered release.

[0.1.2]: https://github.com/EvoArt/CommunityEcology.jl/compare/v0.1.1...v0.1.2
[0.1.1]: https://github.com/EvoArt/CommunityEcology.jl/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/EvoArt/CommunityEcology.jl/releases/tag/v0.1.0
