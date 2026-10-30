# rnadegradome: Changelog

## v0.1.0dev - unreleased

### Added

- Repository skeleton: `main.nf`, `workflows/rnadegradome.nf`, `nextflow.config`, `conf/{base,modules,test,cambridge}.config`.
- Local modules `END_COUNTS`, `SRNA_SHUFFLE`, `CLEAVAGE_STATS` calling the degrseq subcommands
  of the same names (not yet connected to the workflow; their inputs come from Phase 4).
  Flags come from params of the same name: `nanopare_compat`, `min_aligned`,
  `multimapper_mode`, `write_coverage`, `n_shuffles`, `seed`, `fc_min`, `padj_max`, `rpm_min`,
  `collapse_nt`. degrseq is installed by pip from a pinned commit until it is on bioconda;
  no container yet.
