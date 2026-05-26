# 02_reference

Reference resources and generated PBMC reference files live here.

This folder is kept in the repository for project structure only. Downloaded cache files and generated reference tables are not committed.

The default workflow reference is `pbmc_5cell_reference_from_GSE35069.rds`, built by
`R/04_build_pbmc_reference.R`. The script compares candidate references and
currently selects `autosome_only_top50` as the project default.
