# Security Audit

Generated: 2026-08-14 (final pre-publication QA)

## Scope

Recursive scan of every public text file in the repository (including the
`audit/` layer) for credentials, private keys, API keys, tokens, emails,
machine-specific absolute paths, large retained files, environment files,
and caches.

## Credentials / keys / emails

None found.

## Machine-specific paths

None found. Provenance paths use neutral identifiers such as
`<GENERAL_DEPMAP_SOURCE>`, `<ARID1A_CASE_STUDY_SOURCE>`, and
`<INDEPENDENT_VALIDATION_SOURCE>`.

## Large / raw / environment / cache files

Large files (>1 MB): none

Full DepMap matrices: none retained.

Environment files (.env): none

Cache directories: none

## Restricted data

None. All referenced data are public DepMap data under the DepMap
terms of use; no ownership of DepMap matrices is claimed.

## Conclusion

PASS: zero credentials, zero machine paths, no large/raw/env/cache files.
