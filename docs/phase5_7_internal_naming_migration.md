# Phase 5.7: ARKHE internal naming migration

## Scope

ARKHE is the sole public default name for new commands, projects, reports, configuration fields, artifacts, and documentation. Legacy readers and launchers remain available so existing projects and provenance can be inspected without rewriting identifiers or hashes.

This phase changes naming and compatibility plumbing only. Alignment, trimming, model selection, MCMC parameters, accession handling, saturation, rooting, support matching, and all other scientific behavior remain unchanged.

## Machine-readable naming

New workflow planner inputs use `arkhe_version`, and new manifests write the top-level `arkhe` record. Readers accept the previous names as fallbacks. The schema-1 fingerprint payload retains its original version key solely to keep existing fingerprints stable. New artifacts use `source: arkhe`; an existing explicit source value is preserved when read. Legacy schema migration records are written only when a user explicitly registers an older project format.

New machine-local project history uses `ARKHE_CONFIG_HOME` or the platform `arkhe` configuration directory. The previous environment setting and registry location remain read fallbacks.

## Package boundary

`arkhe.py` is the public Python namespace facade for new code. The repository root already contains the executable `arkhe` command, so creating a same-level package directory would collide with and break that command. The facade supports package-style imports such as `from arkhe.project import ProjectStore` and re-exports the stable implementation without duplicating scientific classes or loading a second copy of core modules. A physical package directory is deferred until a future standard `src/` packaging layout; the legacy namespace remains importable for existing integrations and tests.

## Historical preservation

Historical validation directories, archived reports, prior stage documentation, project IDs, run IDs, artifact IDs, and file hashes are read-only. Search results containing the former namespace are classified instead of being globally replaced.

## Search classification

The former name remains only where it carries compatibility or historical meaning:

- the legacy launcher, import facade, reader fallbacks, old environment setting, and old marker;
- compatibility and golden-regression tests;
- frozen schema-1 fingerprint keys and completion markers whose replacement would change established fingerprints or log hashes;
- backups, historical phase documents, and historical acceptance provenance;
- the compatibility notice shown only when the legacy launcher is invoked.

New defaults, templates, reports, manifest identity, artifact source, configuration paths, README content, tutorial content, and ARKHE command output use ARKHE without public rename history. No residual former-name match in these areas requires cleanup in Phase 5.7.
