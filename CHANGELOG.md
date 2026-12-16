# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- A fingerprint residue is mobile when its backbone (N, Cα, C) has more than one
  complete-linkage state at 2 Å.
- Loop blocks are joined by chain contiguity within the binding site: non-candidate
  site residues are transparent bridges, and at most one non-site residue may lie
  between successive block candidates. A second non-site gap, a chain break, or a
  fingerprint residue that is not itself a candidate clears the path so distant
  site segments are not merged.
- `--reference` / library `frame` are the alignment reference.

## [1.0.0] - 2026-10-16

Initial public release.
