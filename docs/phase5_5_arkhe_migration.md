# Phase 5.5: ARKHE migration policy

## Name and entry point

The public application name after Phase 5 is **ARKHE**.

> ARKHE  
> Reproducible phylogenetic inference from accession to trees.

中文名称为“ARKHE 系统发育分析平台”，推荐命令为 `python3 arkhe_cli.py`。

The runtime implementation now lives entirely under the native `arkhe/`
Python package. The command router and workflow application import only
`arkhe.*` modules; no former-name Python package is required.

## Project compatibility

New projects use `.arkhe_project` and record `application_name`, `project_format_version`, `created_with`, and `legacy_compatible`. Existing `.treeweaver_project`, schema-1 configuration, `project_id`, run directories, artifact IDs, hashes, paths, and historical provenance remain readable and unchanged.

Opening a legacy project is read-only with respect to its identity and results. Optional registration as an ARKHE project only adds `.arkhe_project` and migration metadata while preserving the original marker and `project_id`; this does not invalidate artifacts.

Historical Phase 4.75 and Phase 5 documents and acceptance projects retain the old name because rewriting them would falsify provenance. New reports, new workflows, CLI help, errors, version output, and project templates display ARKHE.

## Scientific effect

The rename changes no alignment, trimming, partition, model, MCMC, rooting, support-matching, saturation, or prepared-data logic. It is an application-format and presentation migration only.
