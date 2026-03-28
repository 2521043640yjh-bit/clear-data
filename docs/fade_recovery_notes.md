# FADE Recovery Notes

Updated on 2026-03-28.

## Current conclusion

Native `FADE` has not yet been recovered into this workspace.

This is not because the project code lacks a hook for it. The blocker is that the historical Mitchell Lab download chain is no longer live, and the actual downloadable archive does not appear to have been captured by the Wayback Machine.

## What was confirmed

- The historical official page for `FADE` and `PADRE` was:
  - `http://mitchell-lab.org/FADE.php`
- Wayback still has snapshots of that page, for example:
  - 2015-02-14:
    - `https://web.archive.org/web/20150214114113/http://mitchell-lab.org/FADE.php`
  - 2013-10-21:
    - `https://web.archive.org/web/20131021112214/http://mitchell-lab.org/FADE.php`
- Those archived pages confirm:
  - `FADE` directly evaluates shape complementarity for docked protein-protein complexes.
  - downloads were free for non-commercial use only.
  - the public download flow posted a form to `FADE_download.php`.

## What was recovered from the old download flow

- Wayback has archived the old download response page:
  - `https://web.archive.org/web/20070520083632/http://www.mitchell-lab.org/FADE_download.php`
- That page exposes the historical archive filename:
  - `download/fadepadre.tar.gz`

So the original release artifact name is known.

## What is still missing

- The actual archive URL is not available from Wayback:
  - `https://web.archive.org/web/20070520083632/http://www.mitchell-lab.org/download/fadepadre.tar.gz`
- Wayback currently reports:
  - "The Wayback Machine has not archived that URL."
- CDX lookups for these paths returned no archived tarball:
  - `http://www.mitchell-lab.org/download/fadepadre.tar.gz`
  - `http://mitchell-lab.org/mitchell-lab/download/fadepadre.tar.gz`
  - `http://rotations.mitchell-lab.org/...fadepadre...`

## Additional notes

- The live `mitchell-lab.org` domain now resolves to an "Under Construction" placeholder page rather than the historical software site.
- Public GitHub and general web searches did not turn up a reliable mirrored source tarball or maintained repository for the original `FADE` code.
- A `rotations.mitchell-lab.org/FADE.php` snapshot exists, but it points to the same form-based download flow and did not reveal a separately archived tarball.

## Practical implication for this project

- Native `FADE` should still be treated as `tool_missing`.
- Current `feature_shape_complementarity` coverage comes from `MSMS` surface geometry in best-effort mode, not from native `FADE`.
- If native `FADE` is still required, the most realistic next path is:
  - contact the original authors/lab for a historical source bundle, or
  - find a private mirror from an older academic code collection.
